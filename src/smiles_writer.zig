//! SMILES writer.
//!
//! Each connected fragment is written by a depth-first walk that starts at
//! its lowest-ranked atom and visits neighbours in rank order. With canonical
//! ranks (`canon.rankAtoms`) the output does not depend on the input atom
//! order; fragments are sorted by their text.
//!
//! Stereo is regenerated from the molecule rather than copied from the input:
//! `@`/`@@` from each chiral tag and the order in which neighbours are
//! written, `/` and `\` by solving for bond directions that satisfy every
//! cis/trans double bond.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const canon = @import("canon.zig");

const Mol = mol_mod.Mol;
const Atom = mol_mod.Atom;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;

pub const Options = struct {
    /// Order atoms canonically. When false, atoms are written in index order.
    canonical: bool = true,
    /// Include isotopes, chirality and double-bond geometry.
    isomeric: bool = true,
    /// Write the atoms in a pseudo-random order derived from this seed
    /// instead. Meant for testing that reading does not depend on how a
    /// molecule is written.
    shuffle_seed: ?u64 = null,
};

const none = std.math.maxInt(u32);

fn inOrganicSubset(atomic_num: u8) bool {
    return switch (atomic_num) {
        0, 5, 6, 7, 8, 9, 15, 16, 17, 35, 53 => true,
        else => false,
    };
}

fn writesLowercase(atomic_num: u8) bool {
    return switch (atomic_num) {
        5, 6, 7, 8, 14, 15, 16, 33, 34, 52 => true,
        else => false,
    };
}

/// Written direction of a single bond next to a stereo double bond.
const Dir = enum(u2) { unset, up, down };

const Writer = struct {
    /// Scratch allocator, freed in one go.
    arena: Allocator,
    mol: *const Mol,
    options: Options,
    rank: []const u32,
    out: std.ArrayList(u8) = .empty,

    // Spanning forest, filled per fragment by `walk`.
    visited: []bool,
    preorder: []u32,
    parent_bond: []u32,
    /// Atom a bond is written from: the parent for tree bonds, the ring
    /// opening atom for ring closures.
    bond_from: []u32,
    is_closure: []bool,
    children: []std.ArrayList(BondIdx),
    closings: []std.ArrayList(BondIdx),
    openings: []std.ArrayList(BondIdx),
    /// Neighbour bonds of every atom, sorted by neighbour rank.
    sorted_start: []u32,
    sorted: []BondIdx,

    dir: []Dir,
    digit_of: []u32,
    digit_used: std.ArrayList(bool) = .empty,

    fn init(arena: Allocator, mol: *const Mol, rank: []const u32, options: Options) Allocator.Error!Writer {
        const n = mol.numAtoms();
        const nb = mol.numBonds();
        var self: Writer = .{
            .arena = arena,
            .mol = mol,
            .options = options,
            .rank = rank,
            .visited = try arena.alloc(bool, n),
            .preorder = try arena.alloc(u32, n),
            .parent_bond = try arena.alloc(u32, n),
            .bond_from = try arena.alloc(u32, nb),
            .is_closure = try arena.alloc(bool, nb),
            .children = try arena.alloc(std.ArrayList(BondIdx), n),
            .closings = try arena.alloc(std.ArrayList(BondIdx), n),
            .openings = try arena.alloc(std.ArrayList(BondIdx), n),
            .sorted_start = try arena.alloc(u32, n + 1),
            .sorted = try arena.alloc(BondIdx, nb * 2),
            .dir = try arena.alloc(Dir, nb),
            .digit_of = try arena.alloc(u32, nb),
        };
        @memset(self.visited, false);
        @memset(self.preorder, none);
        @memset(self.parent_bond, none);
        @memset(self.bond_from, none);
        @memset(self.is_closure, false);
        @memset(self.dir, .unset);
        @memset(self.digit_of, none);
        for (self.children) |*l| l.* = .empty;
        for (self.closings) |*l| l.* = .empty;
        for (self.openings) |*l| l.* = .empty;

        self.sorted_start[0] = 0;
        for (0..n) |i| {
            const bonds = mol.bondsOf(@intCast(i));
            const start = self.sorted_start[i];
            self.sorted_start[i + 1] = start + @as(u32, @intCast(bonds.len));
            const dst = self.sorted[start..][0..bonds.len];
            @memcpy(dst, bonds);
            const Ctx = struct {
                w: *const Writer,
                atom: AtomIdx,
                fn lessThan(c: @This(), a: BondIdx, b: BondIdx) bool {
                    return c.w.rank[c.w.mol.neighbor(c.atom, a)] < c.w.rank[c.w.mol.neighbor(c.atom, b)];
                }
            };
            std.mem.sort(BondIdx, dst, Ctx{ .w = &self, .atom = @intCast(i) }, Ctx.lessThan);
        }
        return self;
    }

    /// Depth-first walk from `root`, recording tree bonds and ring closures.
    /// Returns the atoms of the fragment in visiting order.
    fn walk(self: *Writer, root: AtomIdx, counter: *u32) Allocator.Error![]AtomIdx {
        const Frame = struct { atom: AtomIdx, next: u32 };
        var stack: std.ArrayList(Frame) = .empty;
        var atoms: std.ArrayList(AtomIdx) = .empty;

        self.visited[root] = true;
        self.preorder[root] = counter.*;
        counter.* += 1;
        try atoms.append(self.arena, root);
        try stack.append(self.arena, .{ .atom = root, .next = 0 });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const v = top.atom;
            const nbrs = self.sorted[self.sorted_start[v]..self.sorted_start[v + 1]];
            if (top.next >= nbrs.len) {
                _ = stack.pop();
                continue;
            }
            const bi = nbrs[top.next];
            top.next += 1;
            if (bi == self.parent_bond[v] or self.bond_from[bi] != none) continue;
            const u = self.mol.neighbor(v, bi);
            if (self.visited[u]) {
                // Back edge: the ring opens at the ancestor `u`, closes here.
                self.is_closure[bi] = true;
                self.bond_from[bi] = u;
                try self.openings[u].append(self.arena, bi);
                try self.closings[v].append(self.arena, bi);
            } else {
                self.visited[u] = true;
                self.preorder[u] = counter.*;
                counter.* += 1;
                self.parent_bond[u] = bi;
                self.bond_from[bi] = v;
                try self.children[v].append(self.arena, bi);
                try atoms.append(self.arena, u);
                try stack.append(self.arena, .{ .atom = u, .next = 0 });
            }
        }
        return atoms.toOwnedSlice(self.arena);
    }

    /// Position of a bond in the output, for deterministic choices.
    fn bondKey(self: *const Writer, bi: BondIdx) u64 {
        const from = self.bond_from[bi];
        const to = self.mol.bonds.items[bi].other(from);
        const closure: u64 = @intFromBool(self.is_closure[bi]);
        return (@as(u64, self.preorder[from]) << 33) | (closure << 32) | self.preorder[to];
    }

    fn isDirectionCandidate(self: *const Writer, bi: BondIdx) bool {
        const o = self.mol.bonds.items[bi].order;
        return o == .single or o == .aromatic;
    }

    fn hasMultipleBond(self: *const Writer, atom: AtomIdx) bool {
        for (self.mol.bondsOf(atom)) |bi| {
            switch (self.mol.bonds.items[bi].order) {
                .double, .triple, .quadruple => return true,
                else => {},
            }
        }
        return false;
    }

    /// Chooses `/` and `\` marks realising every stereo double bond among
    /// `atoms`. Each chosen single bond is a boolean unknown (its written
    /// direction) and each double bond relates two of them, so this is a
    /// system of parity constraints solved by propagation.
    fn assignDirections(self: *Writer, atoms: []const AtomIdx) Allocator.Error!void {
        const bonds = self.mol.bonds.items;
        var stereo_bonds: std.ArrayList(BondIdx) = .empty;
        for (atoms) |a| {
            for (self.mol.bondsOf(a)) |bi| {
                if (bonds[bi].stereo != .none and bonds[bi].begin == a) try stereo_bonds.append(self.arena, bi);
            }
        }
        if (stereo_bonds.items.len == 0) return;
        const KeyCtx = struct {
            w: *const Writer,
            fn lessThan(c: @This(), a: BondIdx, b: BondIdx) bool {
                return c.w.bondKey(a) < c.w.bondKey(b);
            }
        };
        std.mem.sort(BondIdx, stereo_bonds.items, KeyCtx{ .w = self }, KeyCtx.lessThan);

        const Constraint = struct { a: BondIdx, b: BondIdx, differ: bool, source: BondIdx };
        var constraints: std.ArrayList(Constraint) = .empty;
        var is_var = std.AutoArrayHashMapUnmanaged(BondIdx, void).empty;

        // One marked substituent per double-bond end. Prefer a bond already
        // marked for a neighbouring double bond (it has to be shared), then
        // one that does not lead to another multiple bond, so that unrelated
        // double bonds are not given a geometry by accident.
        var chosen = std.AutoHashMapUnmanaged(u64, BondIdx).empty;
        for (stereo_bonds.items) |db| {
            const ends = [2]AtomIdx{ bonds[db].begin, bonds[db].end };
            for (ends) |end| {
                var best: ?BondIdx = null;
                var best_score: u8 = 0;
                for (self.mol.bondsOf(end)) |bi| {
                    if (bi == db or !self.isDirectionCandidate(bi)) continue;
                    var score: u8 = 1;
                    if (is_var.contains(bi)) {
                        score = 3;
                    } else if (!self.hasMultipleBond(self.mol.neighbor(end, bi))) {
                        score = 2;
                    }
                    if (best == null or score > best_score or
                        (score == best_score and self.bondKey(bi) < self.bondKey(best.?)))
                    {
                        best = bi;
                        best_score = score;
                    }
                }
                const pick = best orelse continue;
                try is_var.put(self.arena, pick, {});
                try chosen.put(self.arena, (@as(u64, db) << 32) | end, pick);
            }
        }

        for (stereo_bonds.items) |db| {
            const b = bonds[db];
            const bx = chosen.get((@as(u64, db) << 32) | b.begin) orelse continue;
            const by = chosen.get((@as(u64, db) << 32) | b.end) orelse continue;
            // Stereo relative to the chosen substituents.
            var cis = b.stereo == .cis;
            if (self.mol.neighbor(b.begin, bx) != b.stereo_atoms[0]) cis = !cis;
            if (self.mol.neighbor(b.end, by) != b.stereo_atoms[1]) cis = !cis;
            // Directions are written from `bond_from`; seen from the double
            // bond atom the sense flips when the bond is written towards it.
            const fx = self.bond_from[bx] != b.begin;
            const fy = self.bond_from[by] != b.end;
            try constraints.append(self.arena, .{ .a = bx, .b = by, .differ = (!cis) != (fx != fy), .source = db });
        }
        // Two marked substituents on the same atom point to opposite sides.
        for (stereo_bonds.items) |db| {
            const ends = [2]AtomIdx{ bonds[db].begin, bonds[db].end };
            for (ends) |end| {
                var first: ?BondIdx = null;
                for (self.mol.bondsOf(end)) |bi| {
                    if (bi == db or !is_var.contains(bi)) continue;
                    if (first) |f| {
                        const ff = self.bond_from[f] != end;
                        const fb = self.bond_from[bi] != end;
                        try constraints.append(self.arena, .{ .a = f, .b = bi, .differ = !(ff != fb), .source = db });
                    } else first = bi;
                }
            }
        }

        // Propagate, starting each component from its first written bond.
        const vars = try self.arena.dupe(BondIdx, is_var.keys());
        std.mem.sort(BondIdx, vars, KeyCtx{ .w = self }, KeyCtx.lessThan);
        var queue: std.ArrayList(BondIdx) = .empty;
        for (vars) |seed| {
            if (self.dir[seed] != .unset) continue;
            self.dir[seed] = .up;
            queue.clearRetainingCapacity();
            try queue.append(self.arena, seed);
            var head: usize = 0;
            while (head < queue.items.len) : (head += 1) {
                const cur = queue.items[head];
                for (constraints.items) |c| {
                    const other = if (c.a == cur) c.b else if (c.b == cur) c.a else continue;
                    const want: Dir = if (c.differ == (self.dir[cur] == .up)) .down else .up;
                    if (self.dir[other] == .unset) {
                        self.dir[other] = want;
                        try queue.append(self.arena, other);
                    }
                    // A conflicting requirement would need marks on other
                    // substituents; the first assignment wins.
                }
            }
        }
    }

    fn bondSymbol(self: *const Writer, bi: BondIdx) []const u8 {
        const b = self.mol.bonds.items[bi];
        const atoms = self.mol.atoms.items;
        const both_aromatic = atoms[b.begin].is_aromatic and atoms[b.end].is_aromatic and
            (atoms[b.begin].atomic_num != 0 or atoms[b.end].atomic_num != 0);
        switch (self.dir[bi]) {
            .up => return "/",
            .down => return "\\",
            .unset => {},
        }
        return switch (b.order) {
            .single => if (both_aromatic) "-" else "",
            .double => "=",
            .triple => "#",
            .quadruple => "$",
            .aromatic => if (both_aromatic) "" else ":",
            .dative => if (self.bond_from[bi] == b.begin) "->" else "<-",
            .zero => "~",
        };
    }

    fn needsBracket(self: *const Writer, idx: AtomIdx, chiral: bool) bool {
        const a = self.mol.atoms.items[idx];
        if (!inOrganicSubset(a.atomic_num)) return true;
        if (a.formal_charge != 0) return true;
        if (self.options.isomeric and (a.isotope != 0 or chiral)) return true;
        if (a.atom_map != 0) return true;
        if (a.radical_electrons != 0) return true;
        if ((a.atomic_num == 7 or a.atomic_num == 15) and a.is_aromatic and a.explicit_hs != 0) return true;
        const implicit: i32 = if (a.implicit_hs > 0) a.implicit_hs else 0;
        const total_valence = @as(i32, a.explicit_valence) + implicit;
        if (total_valence != element.defaultValence(a.atomic_num) and a.totalHs() != 0) return true;
        for (self.mol.bondsOf(idx)) |bi| {
            if (element.isMetal(self.mol.atoms.items[self.mol.neighbor(idx, bi)].atomic_num)) return true;
        }
        return false;
    }

    /// Chirality mark for the neighbour order actually written, or `.none`.
    fn writtenChirality(self: *const Writer, idx: AtomIdx) mol_mod.ChiralTag {
        const a = self.mol.atoms.items[idx];
        if (!self.options.isomeric or a.chiral_tag == .none) return .none;
        const bonds = self.mol.bondsOf(idx);
        const hs = a.totalHs();
        if (hs > 1 or bonds.len + hs < 3 or bonds.len + hs > 4) return .none;

        // Reference positions in the order neighbours appear in the output:
        // preceding atom, implicit hydrogen, ring closures, branches.
        var ref: [5]usize = undefined;
        var n: usize = 0;
        if (self.parent_bond[idx] != none) {
            ref[n] = std.mem.indexOfScalar(BondIdx, bonds, self.parent_bond[idx]).?;
            n += 1;
        }
        // A written hydrogen follows the preceding atom; a lone pair counts
        // as the last neighbour and so needs no entry (see the parser).
        if (hs == 1) {
            ref[n] = bonds.len;
            n += 1;
        }
        const lists = [_][]const BondIdx{ self.closings[idx].items, self.openings[idx].items, self.children[idx].items };
        for (lists) |list| {
            for (list) |bi| {
                ref[n] = std.mem.indexOfScalar(BondIdx, bonds, bi).?;
                n += 1;
            }
        }
        var inversions: usize = 0;
        for (0..n) |i| {
            for (i + 1..n) |j| {
                if (ref[i] > ref[j]) inversions += 1;
            }
        }
        return if (inversions % 2 == 1) a.chiral_tag.flipped() else a.chiral_tag;
    }

    fn writeAtom(self: *Writer, idx: AtomIdx) Allocator.Error!void {
        const a = self.mol.atoms.items[idx];
        const chirality = self.writtenChirality(idx);
        const bracket = self.needsBracket(idx, chirality != .none);
        const gpa = self.arena;

        if (bracket) try self.out.append(gpa, '[');
        if (a.isotope != 0 and self.options.isomeric) try self.out.print(gpa, "{d}", .{a.isotope});
        const sym = element.symbol(a.atomic_num);
        if (a.is_aromatic and writesLowercase(a.atomic_num)) {
            try self.out.append(gpa, std.ascii.toLower(sym[0]));
            try self.out.appendSlice(gpa, sym[1..]);
        } else {
            try self.out.appendSlice(gpa, sym);
        }
        switch (chirality) {
            .none => {},
            .ccw => try self.out.append(gpa, '@'),
            .cw => try self.out.appendSlice(gpa, "@@"),
        }
        if (bracket) {
            const hs = a.totalHs();
            if (hs > 0) {
                try self.out.append(gpa, 'H');
                if (hs > 1) try self.out.print(gpa, "{d}", .{hs});
            }
            if (a.formal_charge > 0) {
                try self.out.append(gpa, '+');
                if (a.formal_charge > 1) try self.out.print(gpa, "{d}", .{a.formal_charge});
            } else if (a.formal_charge < 0) {
                try self.out.append(gpa, '-');
                if (a.formal_charge < -1) try self.out.print(gpa, "{d}", .{-@as(i32, a.formal_charge)});
            }
            if (a.atom_map != 0) try self.out.print(gpa, ":{d}", .{a.atom_map});
            try self.out.append(gpa, ']');
        }
    }

    fn writeDigit(self: *Writer, digit: u32) Allocator.Error!void {
        if (digit < 10) {
            try self.out.append(self.arena, '0' + @as(u8, @intCast(digit)));
        } else if (digit < 100) {
            try self.out.print(self.arena, "%{d}", .{digit});
        } else {
            try self.out.print(self.arena, "%({d})", .{digit});
        }
    }

    fn allocDigit(self: *Writer) Allocator.Error!u32 {
        for (self.digit_used.items, 0..) |used, i| {
            if (!used) {
                self.digit_used.items[i] = true;
                return @intCast(i + 1);
            }
        }
        try self.digit_used.append(self.arena, true);
        return @intCast(self.digit_used.items.len);
    }

    /// Writes an atom followed by its ring closure digits.
    fn writeAtomAndRings(self: *Writer, idx: AtomIdx) Allocator.Error!void {
        try self.writeAtom(idx);
        for (self.closings[idx].items) |bi| try self.writeDigit(self.digit_of[bi]);
        for (self.openings[idx].items) |bi| {
            const digit = try self.allocDigit();
            self.digit_of[bi] = digit;
            try self.out.appendSlice(self.arena, self.bondSymbol(bi));
            try self.writeDigit(digit);
        }
        // Digits closed here become free only after this atom, so the same
        // digit is never closed and reopened on one atom.
        for (self.closings[idx].items) |bi| self.digit_used.items[self.digit_of[bi] - 1] = false;
    }

    fn writeFragment(self: *Writer, root: AtomIdx) Allocator.Error!void {
        const Frame = struct { atom: AtomIdx, next: u32, close_paren: bool };
        var stack: std.ArrayList(Frame) = .empty;
        try self.writeAtomAndRings(root);
        try stack.append(self.arena, .{ .atom = root, .next = 0, .close_paren = false });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const kids = self.children[top.atom].items;
            if (top.next >= kids.len) {
                if (top.close_paren) try self.out.append(self.arena, ')');
                _ = stack.pop();
                continue;
            }
            const bi = kids[top.next];
            const last = top.next == kids.len - 1;
            top.next += 1;
            const child = self.mol.neighbor(top.atom, bi);
            if (!last) try self.out.append(self.arena, '(');
            try self.out.appendSlice(self.arena, self.bondSymbol(bi));
            try self.writeAtomAndRings(child);
            try stack.append(self.arena, .{ .atom = child, .next = 0, .close_paren = !last });
        }
    }
};

/// Writes `mol` as SMILES. The caller owns the returned string.
pub fn write(allocator: Allocator, mol: *Mol, options: Options) Allocator.Error![]u8 {
    const n = mol.numAtoms();
    if (n == 0) return allocator.dupe(u8, "");

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var rank: []u32 = undefined;
    if (options.shuffle_seed) |seed| {
        rank = try arena.alloc(u32, n);
        for (rank, 0..) |*r, i| r.* = @intCast(i);
        var prng = std.Random.DefaultPrng.init(seed);
        prng.random().shuffle(u32, rank);
    } else if (options.canonical) {
        const info = try mol.ringInfo();
        rank = try canon.rankAtoms(arena, mol, info, .{ .stereo = options.isomeric });
    } else {
        rank = try arena.alloc(u32, n);
        for (rank, 0..) |*r, i| r.* = @intCast(i);
    }

    var writer = try Writer.init(arena, mol, rank, options);

    // Roots in rank order: each unvisited atom starts a new fragment.
    const by_rank = try arena.alloc(AtomIdx, n);
    for (rank, 0..) |r, i| by_rank[r] = @intCast(i);

    var fragments: std.ArrayList([]const u8) = .empty;
    var counter: u32 = 0;
    for (by_rank) |root| {
        if (writer.visited[root]) continue;
        const atoms = try writer.walk(root, &counter);
        if (options.isomeric) try writer.assignDirections(atoms);
        writer.out = .empty;
        try writer.writeFragment(root);
        try fragments.append(arena, writer.out.items);
    }
    if (options.canonical and options.shuffle_seed == null) {
        std.mem.sort([]const u8, fragments.items, {}, struct {
            fn f(_: void, a: []const u8, b: []const u8) bool {
                return std.mem.order(u8, a, b) == .lt;
            }
        }.f);
    }
    return std.mem.join(allocator, ".", fragments.items);
}
