//! Query molecules from Mol blocks: what RDKit's `MolFromMolBlock` builds
//! when the block has query features, as a `query.Query`.
//!
//! The block is read by `reaction_mdl.parseQueryMolBlock`, the reader of
//! RXN templates, so a Mol block means the same in both places: generic
//! atoms (`A`, `AH`, `Q`, `QH`, `X`, `XH`, `M`, `MH`, `*`), `R#` with
//! `M  RGP`, atom lists (`M  ALS`, V3000 `[...]` and `NOT [...]`), query
//! bond types 5 to 8 and ring/chain topology, SMARTSQ data S-groups; the
//! query properties ring bond count (`M  RBC`, `RBCNT`), substitution count
//! (`M  SUB`, `SUBST`), unsaturation (`M  UNS`, `UNSAT`) and hydrogen count
//! (`HCOUNT`) are added here, as RDKit's `MolFileParser.cpp` adds them.
//!
//! RDKit sanitizes the query molecule, so a Kekulé benzene ring of plain
//! atoms becomes aromatic and its bonds then match only aromatic bonds; the
//! same is done here. Plain atoms match as RDKit's `Atom::Match`: element,
//! and charge, isotope and unpaired electrons when not zero; plain bonds
//! by bond type, an unspecified one (type 0) matching any bond.
//!
//! `write` goes the other way: a `Query` as a Mol block, with the MDL form
//! of the features that have one and a SMARTSQ data S-group for the rest
//! (RDKit's `MolToMolBlock` of a query).

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const query_mod = @import("query.zig");
const smarts = @import("smarts.zig");
const sanitize_mod = @import("sanitize.zig");
const valence = @import("valence.zig");
const reaction_mdl = @import("reaction_mdl.zig");
const rio = @import("reaction_io.zig");
const smarts_writer = @import("smarts_writer.zig");
const element = @import("element.zig");
const depict = @import("depict.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Query = query_mod.Query;
const AtomExpr = query_mod.AtomExpr;
const BondExpr = query_mod.BondExpr;
const ExprIdx = query_mod.ExprIdx;
const Builder = query_mod.Builder;
const GraphBuilder = query_mod.GraphBuilder;
const Template = rio.Template;
const AtomInfo = rio.AtomInfo;

pub const ParseError = error{
    /// Not a valid Mol block, or a query the reader cannot represent; see
    /// `Diagnostic`.
    InvalidMolfile,
} || Allocator.Error;

pub const Diagnostic = reaction_mdl.Diagnostic;

pub const ParseOptions = struct {
    diagnostic: ?*Diagnostic = null,
    /// Sanitize the query molecule as RDKit does (aromaticity of plain
    /// rings). Without it, bonds match with the type the file gives.
    sanitize: bool = true,
};

/// A query molecule with what matching needs besides the query graph.
pub const QueryMol = struct {
    query: Query,
    /// Generic-group label of each query atom (`ARY`, `ALK`, ...), null for
    /// none; owned by the query's arena. See `generic_groups.zig`.
    labels: []const ?[]const u8,
    /// The coordinates the Mol block was read with, one per query atom;
    /// null when it had none (every coordinate zero). Owned by the query's
    /// arena; `write` takes them as `WriteOptions.coords`.
    coords: ?[]const mol_mod.Coord = null,

    pub fn deinit(self: *QueryMol) void {
        self.query.deinit();
        self.* = undefined;
    }

    pub fn hasLabels(self: *const QueryMol) bool {
        for (self.labels) |l| {
            if (l != null) return true;
        }
        return false;
    }
};

/// Reads a Mol block (V2000 or V3000) as a query.
pub fn parseQuery(allocator: Allocator, text: []const u8, options: ParseOptions) ParseError!Query {
    const qm = try parseQueryMol(allocator, text, options);
    return qm.query;
}

/// `parseQuery` that also returns the generic-group labels of the atoms.
pub fn parseQueryMol(allocator: Allocator, text: []const u8, options: ParseOptions) ParseError!QueryMol {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();
    const tmpl = reaction_mdl.parseQueryMolBlock(arena, text, options.diagnostic) catch |err| return switch (err) {
        error.InvalidRxn => error.InvalidMolfile,
        error.OutOfMemory => error.OutOfMemory,
    };
    return fromTemplate(allocator, &tmpl, options);
}

fn fail(options: ParseOptions, message: []const u8) ParseError {
    if (options.diagnostic) |d| d.* = .{ .message = message };
    return error.InvalidMolfile;
}

/// The query of a template read from a Mol block.
pub fn fromTemplate(allocator: Allocator, tmpl: *const Template, options: ParseOptions) ParseError!QueryMol {
    var scratch_state = std.heap.ArenaAllocator.init(allocator);
    defer scratch_state.deinit();
    const scratch = scratch_state.allocator();

    // The molecule as RDKit sees it after sanitization; atom order is kept.
    var mol = try tmpl.mol.clone(scratch);
    if (options.sanitize and mol.numAtoms() > 0) {
        var copy = try mol.clone(scratch);
        if (sanitize_mod.sanitizeWith(scratch, &copy, .{ .check_valence = false }, null)) {
            mol = copy;
        } else |_| {
            valence.update(&mol, false, null) catch {};
        }
    } else {
        valence.update(&mol, false, null) catch {};
    }
    const ring_info = try mol.ringInfo();

    var b = try Builder.init(allocator);
    errdefer b.deinit();
    var g: GraphBuilder = .{};
    const labels = try b.allocator.alloc(?[]const u8, mol.numAtoms());

    for (mol.atoms.items, tmpl.atoms, 0..) |atom, info, i| {
        labels[i] = if (info.label) |l| try b.allocator.dupe(u8, l) else null;
        var expr: ExprIdx = undefined;
        if (info.query) |q| {
            const text = try std.fmt.allocPrint(scratch, "[{s}]", .{q});
            expr = mergeAtomQuery(&b, scratch, text) catch return fail(options, "atom query that cannot be read");
        } else {
            expr = try plainAtom(&b, atom);
        }
        // Query properties, in the order RDKit adds them.
        const a: AtomIdx = @intCast(i);
        if (info.mdl_h0 and !(info.query != null and std.mem.indexOfScalar(u8, info.query.?, 'h') != null)) {
            expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = .exactly(.implicit_h, 0) }));
        }
        if (info.mdl_rbc != 0) {
            var count: i32 = info.mdl_rbc;
            var at_least = false;
            if (count == -1) {
                count = 0;
            } else if (count == -2) {
                count = 0;
                for (mol.bondsOf(a)) |bi| count += @intFromBool(ring_info.isBondInRing(bi));
            } else if (info.mdl_v3000) {
                count = @min(count, 4);
            } else if (count >= 4) {
                at_least = true;
                count = 4;
            }
            if (count < 0) return fail(options, "invalid ring bond count");
            const r: AtomExpr.Range = if (at_least) .atLeast(.ring_bond_count, count) else .exactly(.ring_bond_count, count);
            expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = r }));
        }
        if (info.mdl_subst != 0) {
            var count: i32 = info.mdl_subst;
            var at_least = false;
            if (count == -1) {
                count = 0;
            } else if (count == -2) {
                count = @intCast(tmpl.mol.degree(a));
            } else if (info.mdl_v3000 and count >= 6) {
                at_least = true;
            }
            if (count < 0) return fail(options, "invalid substitution count");
            const r: AtomExpr.Range = if (at_least) .atLeast(.degree, count) else .exactly(.degree, count);
            expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = r }));
        }
        if (info.mdl_unsat) {
            expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = .exactly(.unsaturated, 1) }));
        }
        _ = try g.addAtom(&b, .{ .expr = expr, .atom_map = atom.atom_map });
    }
    for (mol.bonds.items, tmpl.bonds) |bond, info| {
        var expr: ExprIdx = undefined;
        if (info.query) |q| {
            const text = try std.fmt.allocPrint(scratch, "*{s}*", .{q});
            expr = mergeBondQuery(&b, scratch, text) catch return fail(options, "bond query that cannot be read");
        } else if (bond.order == .zero) {
            expr = try b.bondExpr(.any);
        } else {
            expr = try b.bondExpr(.{ .order = if (bond.is_aromatic) .aromatic else bond.order });
        }
        _ = try g.addBond(&b, .{ .begin = bond.begin, .end = bond.end, .expr = expr });
    }
    var coords: ?[]const mol_mod.Coord = null;
    if (tmpl.mol.coords) |c| {
        const any = for (c) |p| {
            if (p[0] != 0 or p[1] != 0 or p[2] != 0) break true;
        } else false;
        if (any and c.len == mol.numAtoms()) coords = try b.allocator.dupe(mol_mod.Coord, c);
    }
    const pattern = try g.finish(&b, false);
    var q = b.finish(pattern);
    q.uses_hybridization = usesHybridization(q.atom_exprs);
    return .{ .query = q, .labels = labels, .coords = coords };
}

fn usesHybridization(exprs: []const AtomExpr) bool {
    for (exprs) |e| {
        if (e == .range and e.range.prop == .hybridization) return true;
    }
    return false;
}

/// RDKit's `Atom::Match` for a plain atom of the query molecule (the same
/// test as `query.fromMol`, except that a plain dummy atom carries no
/// isotope label here: R-group atoms are null queries).
fn plainAtom(b: *Builder, atom: mol_mod.Atom) Allocator.Error!ExprIdx {
    var expr = try b.atomExpr(.{ .element = atom.atomic_num });
    if (atom.atomic_num == 0) {
        if (atom.isotope != 0) expr = try b.atomBoth(expr, try b.atomExpr(.{ .dummy_isotope = atom.isotope }));
        return expr;
    }
    if (atom.formal_charge != 0) expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = .exactly(.charge, atom.formal_charge) }));
    if (atom.isotope != 0) expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = .exactly(.isotope, atom.isotope) }));
    if (atom.radical_electrons != 0) expr = try b.atomBoth(expr, try b.atomExpr(.{ .range = .exactly(.radical_electrons, atom.radical_electrons) }));
    return expr;
}

/// Copies every expression and recursive environment of `src` into `b`;
/// returns the offsets the copies were placed at.
const Offsets = struct { atom: ExprIdx, bond: ExprIdx, recursive: u32 };

fn mergeQuery(b: *Builder, src: *const Query) Allocator.Error!Offsets {
    const off: Offsets = .{
        .atom = @intCast(b.atom_exprs.items.len),
        .bond = @intCast(b.bond_exprs.items.len),
        .recursive = @intCast(b.recursive.items.len),
    };
    for (src.atom_exprs) |e| {
        _ = try b.atomExpr(switch (e) {
            .not => |x| .{ .not = x + off.atom },
            .both => |c| .{ .both = .{ c[0] + off.atom, c[1] + off.atom } },
            .either => |c| .{ .either = .{ c[0] + off.atom, c[1] + off.atom } },
            .recursive => |r| .{ .recursive = r + off.recursive },
            else => e,
        });
    }
    for (src.bond_exprs) |e| {
        _ = try b.bondExpr(switch (e) {
            .not => |x| .{ .not = x + off.bond },
            .both => |c| .{ .both = .{ c[0] + off.bond, c[1] + off.bond } },
            .either => |c| .{ .either = .{ c[0] + off.bond, c[1] + off.bond } },
            else => e,
        });
    }
    const a = b.allocator;
    for (src.recursive) |p| {
        const atoms = try a.dupe(query_mod.QueryAtom, p.atoms);
        for (atoms) |*x| x.expr += off.atom;
        const bonds = try a.dupe(query_mod.QueryBond, p.bonds);
        for (bonds) |*x| x.expr += off.bond;
        var copy = p;
        copy.atoms = atoms;
        copy.bonds = bonds;
        copy.offsets = try a.dupe(u32, p.offsets);
        copy.adjacency = try a.dupe(mol_mod.BondIdx, p.adjacency);
        const plan = try a.dupe(query_mod.Step, p.plan);
        for (plan) |*s| s.closures = try a.dupe(query_mod.Step.Link, s.closures);
        copy.plan = plan;
        _ = try b.addRecursive(copy);
    }
    return off;
}

// ---------------------------------------------------------------------------
// Writing

pub const WriteOptions = struct {
    v3000: bool = false,
    /// Generic-group labels of the atoms (`QueryMol.labels`). Not written
    /// yet; accepted so that callers can pass them through.
    labels: ?[]const ?[]const u8 = null,
    /// Coordinates of the atoms (`QueryMol.coords`); null: a 2D layout.
    coords: ?[]const mol_mod.Coord = null,
};

pub const WriteError = error{
    /// A bond query with no Molfile form (atoms always have one: a
    /// SMARTSQ data S-group).
    UnsupportedQuery,
} || Allocator.Error;

const max_z = 118;

/// The expression only tests the element.
fn elementOnly(q: *const Query, e: ExprIdx) bool {
    return switch (q.atom_exprs[e]) {
        .any, .element => true,
        .not => |x| elementOnly(q, x),
        .both, .either => |c| elementOnly(q, c[0]) and elementOnly(q, c[1]),
        else => false,
    };
}

fn acceptsElement(q: *const Query, e: ExprIdx, z: u8) bool {
    return switch (q.atom_exprs[e]) {
        .any => true,
        .element => |w| w == z,
        .not => |x| !acceptsElement(q, x, z),
        .both => |c| acceptsElement(q, c[0], z) and acceptsElement(q, c[1], z),
        .either => |c| acceptsElement(q, c[0], z) or acceptsElement(q, c[1], z),
        else => unreachable,
    };
}

const ElementSet = std.StaticBitSet(max_z + 1);

fn setOf(zs: []const u8, negate: bool) ElementSet {
    var s = ElementSet.initEmpty();
    for (zs) |z| s.set(z);
    if (negate) s.toggleAll();
    return s;
}

/// RDKit's generic atom queries (`QueryOps.cpp`) as element sets.
fn genericSymbol(s: ElementSet) ?[]const u8 {
    const non_metals = [_]u8{ 0, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54, 85, 86 };
    const halogens = [_]u8{ 9, 17, 35, 53, 85 };
    const halogens_h = [_]u8{ 1, 9, 17, 35, 53, 85 };
    const non_metals_h = non_metals ++ [_]u8{1};
    const table = [_]struct { sym: []const u8, set: ElementSet }{
        .{ .sym = "*", .set = setOf(&.{}, true) },
        .{ .sym = "A", .set = setOf(&.{1}, true) },
        .{ .sym = "Q", .set = setOf(&.{ 1, 6 }, true) },
        .{ .sym = "QH", .set = setOf(&.{6}, true) },
        .{ .sym = "X", .set = setOf(&halogens, false) },
        .{ .sym = "XH", .set = setOf(&halogens_h, false) },
        .{ .sym = "M", .set = setOf(&non_metals_h, true) },
        .{ .sym = "MH", .set = setOf(&non_metals, true) },
    };
    for (table) |t| {
        if (s.eql(t.set)) return t.sym;
    }
    return null;
}

const smarts_of_generic = std.StaticStringMap([]const u8).initComptime(.{
    .{ "*", "*" },
    .{ "A", "!#1" },
    .{ "Q", "!#6&!#1" },
    .{ "QH", "!#6" },
    .{ "X", "#9,#17,#35,#53,#85" },
    .{ "XH", "#1,#9,#17,#35,#53,#85" },
    .{ "M", "!#0&!#1&!#2&!#5&!#6&!#7&!#8&!#9&!#10&!#14&!#15&!#16&!#17&!#18&!#33&!#34&!#35&!#36&!#52&!#53&!#54&!#85&!#86" },
    .{ "MH", "!#0&!#2&!#5&!#6&!#7&!#8&!#9&!#10&!#14&!#15&!#16&!#17&!#18&!#33&!#34&!#35&!#36&!#52&!#53&!#54&!#85&!#86" },
});

fn collectConjuncts(q: *const Query, e: ExprIdx, out: *std.ArrayList(ExprIdx), a: Allocator) Allocator.Error!void {
    switch (q.atom_exprs[e]) {
        .both => |c| {
            try collectConjuncts(q, c[0], out, a);
            try collectConjuncts(q, c[1], out, a);
        },
        else => try out.append(a, e),
    }
}

/// The SMARTS of one atom expression, without brackets.
fn atomSmarts(a: Allocator, q: *const Query, e: ExprIdx) Allocator.Error![]const u8 {
    var b = try Builder.init(a);
    errdefer b.deinit();
    const off = try mergeQuery(&b, q);
    var g: GraphBuilder = .{};
    _ = try g.addAtom(&b, .{ .expr = e + off.atom });
    const pattern = try g.finish(&b, false);
    var one = b.finish(pattern);
    defer one.deinit();
    const text = try smarts_writer.write(a, &one);
    if (text.len >= 2 and text[0] == '[' and text[text.len - 1] == ']') return text[1 .. text.len - 1];
    return text;
}

/// Fills in the template atom for a query atom: an MDL form when there is
/// one, else a SMARTSQ query.
fn describeAtom(a: Allocator, q: *const Query, e: ExprIdx, atom: *mol_mod.Atom, info: *AtomInfo, v3000: bool) Allocator.Error!void {
    var conj: std.ArrayList(ExprIdx) = .empty;
    try collectConjuncts(q, e, &conj, a);
    var set = ElementSet.initFull();
    var charge: ?i32 = null;
    var isotope: ?i32 = null;
    var radicals: ?i32 = null;
    var dummy_label: ?u16 = null;
    var h_min: ?i32 = null;
    var mdl: AtomInfo = .{};
    var ok = true;
    for (conj.items) |c| {
        if (elementOnly(q, c)) {
            var s = ElementSet.initEmpty();
            for (0..max_z + 1) |z| {
                if (acceptsElement(q, c, @intCast(z))) s.set(z);
            }
            set.setIntersection(s);
            continue;
        }
        switch (q.atom_exprs[c]) {
            .dummy_isotope => |iso| dummy_label = iso,
            .range => |r| {
                const exact = r.min == r.max;
                const unbounded = r.max == AtomExpr.Range.unbounded;
                switch (r.prop) {
                    .charge => if (exact) {
                        charge = r.min;
                    } else {
                        ok = false;
                    },
                    .isotope => if (exact) {
                        isotope = r.min;
                    } else {
                        ok = false;
                    },
                    .radical_electrons => if (exact) {
                        radicals = r.min;
                    } else {
                        ok = false;
                    },
                    .implicit_h => if (exact and r.min == 0) {
                        mdl.mdl_h0 = true;
                    } else if (unbounded and r.min >= 1) {
                        h_min = r.min;
                    } else {
                        ok = false;
                    },
                    .degree => if (exact and r.min >= 0 and r.min <= 6 and !(v3000 and r.min == 6)) {
                        mdl.mdl_subst = if (r.min == 0) -1 else @intCast(r.min);
                    } else if (v3000 and unbounded and r.min == 6) {
                        mdl.mdl_subst = 6;
                    } else {
                        ok = false;
                    },
                    .ring_bond_count => if (exact and r.min >= 0 and r.min <= 3) {
                        mdl.mdl_rbc = if (r.min == 0) -1 else @intCast(r.min);
                    } else if ((v3000 and exact and r.min == 4) or (!v3000 and unbounded and r.min == 4)) {
                        mdl.mdl_rbc = 4;
                    } else {
                        ok = false;
                    },
                    .unsaturated => if (exact and r.min == 1) {
                        mdl.mdl_unsat = true;
                    } else {
                        ok = false;
                    },
                    else => ok = false,
                }
            },
            else => ok = false,
        }
    }
    const count = set.count();
    const single: ?u8 = if (count == 1) @intCast(set.findFirstSet().?) else null;
    // Charge, isotope and radicals only belong to a plain element.
    if ((charge != null or isotope != null or radicals != null) and (single == null or single.? == 0)) ok = false;
    if (dummy_label != null and (single == null or single.? != 0)) ok = false;
    // A plain dummy atom has no symbol of its own in V2000 (`*` and `R`
    // match any atom there).
    if (single != null and single.? == 0) ok = false;
    if (count == 0) ok = false;
    if (ok) {
        info.* = mdl;
        if (single) |z| {
            atom.atomic_num = z;
            if (charge) |v| atom.formal_charge = @intCast(v);
            if (isotope) |v| atom.isotope = @intCast(v);
            if (radicals) |v| atom.radical_electrons = @intCast(v);
        } else if (genericSymbol(set)) |sym| {
            atom.atomic_num = 0;
            info.mdl_symbol = sym;
            info.query = smarts_of_generic.get(sym).?;
            info.kind = .other;
        } else {
            var members: std.ArrayList(u8) = .empty;
            var negated = false;
            if (count <= 10 and !set.isSet(0)) {
                var it = set.iterator(.{});
                while (it.next()) |z| try members.append(a, @intCast(z));
            } else if (max_z + 1 - count <= 10 and set.isSet(0)) {
                negated = true;
                var inv = set;
                inv.toggleAll();
                var it = inv.iterator(.{});
                while (it.next()) |z| try members.append(a, @intCast(z));
            } else ok = false;
            if (ok) {
                atom.atomic_num = 0;
                info.is_list = true;
                info.list = members.items;
                info.list_negated = negated;
                info.query = "list";
                info.kind = .other;
            }
        }
        if (ok and h_min != null) {
            // Read back by `setHCount`'s parser in `hcountField`.
            info.query = try std.fmt.allocPrint(a, "{s}h{{{d}-}}", .{ if (info.query) |t| t else "", h_min.? });
            if (info.mdl_symbol == null and !info.is_list) info.mdl_symbol = element.symbol(atom.atomic_num);
        }
        if (ok) return;
    }
    // A SMARTSQ data S-group with the whole expression.
    atom.* = .{ .atomic_num = 0, .atom_map = atom.atom_map, .no_implicit = true };
    info.* = .{ .query = try atomSmarts(a, q, e), .kind = .other, .smartsq = true, .mdl_symbol = "*" };
}

fn bondAccepts(q: *const Query, e: ExprIdx, order: mol_mod.BondOrder) ?bool {
    return switch (q.bond_exprs[e]) {
        .any => true,
        .order => |o| o == order,
        .single_or_aromatic => order == .single or order == .aromatic,
        .not => |x| if (bondAccepts(q, x, order)) |v| !v else null,
        .both => |c| blk: {
            const l = bondAccepts(q, c[0], order) orelse break :blk null;
            const r = bondAccepts(q, c[1], order) orelse break :blk null;
            break :blk l and r;
        },
        .either => |c| blk: {
            const l = bondAccepts(q, c[0], order) orelse break :blk null;
            const r = bondAccepts(q, c[1], order) orelse break :blk null;
            break :blk l or r;
        },
        .in_ring, .ring_count => null,
    };
}

fn collectBondConjuncts(q: *const Query, e: ExprIdx, out: *std.ArrayList(ExprIdx), a: Allocator) Allocator.Error!void {
    switch (q.bond_exprs[e]) {
        .both => |c| {
            try collectBondConjuncts(q, c[0], out, a);
            try collectBondConjuncts(q, c[1], out, a);
        },
        else => try out.append(a, e),
    }
}

fn describeBond(a: Allocator, q: *const Query, e: ExprIdx, bond: *mol_mod.Bond, info: *rio.BondInfo) WriteError!void {
    var conj: std.ArrayList(ExprIdx) = .empty;
    try collectBondConjuncts(q, e, &conj, a);
    const orders = [_]mol_mod.BondOrder{ .single, .double, .triple, .aromatic, .dative, .zero };
    var accepted = [_]bool{true} ** orders.len;
    var topology: u8 = 0;
    for (conj.items) |c| {
        switch (q.bond_exprs[c]) {
            .in_ring => topology = 1,
            .not => |x| if (q.bond_exprs[x] == .in_ring) {
                topology = 2;
                continue;
            } else {
                for (orders, 0..) |o, k| accepted[k] = accepted[k] and (bondAccepts(q, c, o) orelse return error.UnsupportedQuery);
            },
            else => for (orders, 0..) |o, k| {
                accepted[k] = accepted[k] and (bondAccepts(q, c, o) orelse return error.UnsupportedQuery);
            },
        }
    }
    const Form = struct { set: [6]bool, mdl: u8, order: mol_mod.BondOrder };
    const forms = [_]Form{
        .{ .set = .{ true, false, false, false, false, false }, .mdl = 1, .order = .single },
        .{ .set = .{ false, true, false, false, false, false }, .mdl = 2, .order = .double },
        .{ .set = .{ false, false, true, false, false, false }, .mdl = 3, .order = .triple },
        .{ .set = .{ false, false, false, true, false, false }, .mdl = 4, .order = .aromatic },
        .{ .set = .{ true, true, false, false, false, false }, .mdl = 5, .order = .zero },
        .{ .set = .{ true, false, false, true, false, false }, .mdl = 6, .order = .zero },
        .{ .set = .{ false, true, false, true, false, false }, .mdl = 7, .order = .zero },
        .{ .set = .{ true, true, true, true, true, true }, .mdl = 8, .order = .zero },
        .{ .set = .{ false, false, false, false, true, false }, .mdl = 9, .order = .dative },
    };
    for (forms) |f| {
        if (!std.mem.eql(bool, &f.set, &accepted)) continue;
        bond.order = f.order;
        bond.is_aromatic = f.order == .aromatic;
        info.* = .{ .topology = topology };
        if (f.mdl >= 5 and f.mdl <= 8) {
            info.query = "q";
            info.mdl_type = f.mdl;
        } else if (topology != 0) {
            info.query = "q";
        }
        return;
    }
    return error.UnsupportedQuery;
}

/// The query as a Mol block (RDKit's `MolToMolBlock` of a query
/// molecule). Atoms whose test has no MDL form get a SMARTSQ data S-group;
/// a bond test without one (ring counts, unusual combinations) is an error.
/// Chirality is not written.
pub fn write(allocator: Allocator, q: *const Query, options: WriteOptions) WriteError![]u8 {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const a = arena_state.allocator();
    var mol = Mol.init(a);
    const atoms = try a.alloc(AtomInfo, q.numAtoms());
    const bonds = try a.alloc(rio.BondInfo, q.numBonds());
    for (q.pattern.atoms, atoms, 0..) |qa, *info, i| {
        var atom: mol_mod.Atom = .{ .atom_map = qa.atom_map, .no_implicit = true };
        try describeAtom(a, q, qa.expr, &atom, info, options.v3000);
        if (options.labels) |labels| {
            if (i < labels.len) info.label = labels[i];
        }
        _ = try mol.addAtom(atom);
    }
    for (q.pattern.bonds, bonds) |qb, *info| {
        const bi = try mol.addBond(qb.begin, qb.end, .single);
        try describeBond(a, q, qb.expr, &mol.bonds.items[bi], info);
    }
    valence.update(&mol, false, null) catch {};
    // The input coordinates when there are any, otherwise a 2D layout, so
    // that V2000 and V3000 agree.
    if (options.coords) |c| {
        if (c.len == mol.numAtoms()) try mol.setCoords(c, false);
    }
    if (mol.coords == null and mol.numAtoms() > 0) _ = try depict.compute2DCoords(a, &mol, .{});
    const tmpl: Template = .{ .mol = mol, .atoms = atoms, .bonds = bonds };
    return reaction_mdl.writeQueryMolBlock(allocator, &tmpl, options.v3000);
}

fn mergeAtomQuery(b: *Builder, scratch: Allocator, text: []const u8) !ExprIdx {
    var q = try smarts.parse(scratch, text, null);
    defer q.deinit();
    if (q.numAtoms() != 1) return error.InvalidMolfile;
    const off = try mergeQuery(b, &q);
    return q.pattern.atoms[0].expr + off.atom;
}

fn mergeBondQuery(b: *Builder, scratch: Allocator, text: []const u8) !ExprIdx {
    var q = try smarts.parse(scratch, text, null);
    defer q.deinit();
    if (q.numBonds() != 1) return error.InvalidMolfile;
    const off = try mergeQuery(b, &q);
    return q.pattern.bonds[0].expr + off.bond;
}

const testing = std.testing;
const substructure = @import("substructure.zig");
const smiles_parser = @import("smiles_parser.zig");

fn countMatches(q: *const Query, smi: []const u8) !usize {
    const root = @import("root.zig");
    var m = try root.parseSmiles(testing.allocator, smi, .{});
    defer m.deinit();
    return substructure.countMatches(testing.allocator, &m, q, .{});
}

test "generic atoms, lists and query bonds" {
    const block =
        \\
        \\  test
        \\
        \\  4  3  0  0  0  0  0  0  0  0999 V2000
        \\    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    1.0000    0.0000    0.0000 Q   0  0  0  0  0  0  0  0  0  0  0  0
        \\    2.0000    0.0000    0.0000 L   0  0  0  0  0  0  0  0  0  0  0  0
        \\    3.0000    0.0000    0.0000 A   0  0  0  0  0  0  0  0  0  0  0  0
        \\  1  2  1  0
        \\  2  3  5  0
        \\  3  4  8  0
        \\M  ALS   3  2 F C   N
        \\M  END
        \\
    ;
    var q = try parseQuery(testing.allocator, block, .{});
    defer q.deinit();
    try testing.expectEqual(@as(u32, 4), q.numAtoms());
    try testing.expect(try countMatches(&q, "COC=NCl") > 0);
    try testing.expectEqual(@as(usize, 0), try countMatches(&q, "CCC=NCl"));
}

test "written query keeps the input coordinates, or gets a layout" {
    const block =
        \\
        \\  test
        \\
        \\  2  1  0  0  0  0  0  0  0  0999 V2000
        \\    3.0000    4.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    4.5000    4.0000    0.0000 L   0  0  0  0  0  0  0  0  0  0  0  0
        \\  1  2  1  0
        \\M  ALS   2  2 F N   O
        \\M  END
        \\
    ;
    var qm = try parseQueryMol(testing.allocator, block, .{});
    defer qm.deinit();
    try testing.expect(qm.coords != null);
    const v2 = try write(testing.allocator, &qm.query, .{ .coords = qm.coords });
    defer testing.allocator.free(v2);
    try testing.expect(std.mem.indexOf(u8, v2, "    4.5000    4.0000    0.0000 L") != null);
    const v3 = try write(testing.allocator, &qm.query, .{ .v3000 = true, .coords = qm.coords });
    defer testing.allocator.free(v3);
    try testing.expect(std.mem.indexOf(u8, v3, "M  V30 2 [N,O] 4.500000 4.000000 0.000000") != null);

    // Without coordinates: a 2D layout in both versions, not zeros.
    const flat = try std.mem.replaceOwned(u8, testing.allocator, block, "3.0000    4.0000", "0.0000    0.0000");
    defer testing.allocator.free(flat);
    const flat2 = try std.mem.replaceOwned(u8, testing.allocator, flat, "4.5000    4.0000", "0.0000    0.0000");
    defer testing.allocator.free(flat2);
    var none = try parseQueryMol(testing.allocator, flat2, .{});
    defer none.deinit();
    try testing.expect(none.coords == null);
    const w2 = try write(testing.allocator, &none.query, .{ .coords = none.coords });
    defer testing.allocator.free(w2);
    const w3 = try write(testing.allocator, &none.query, .{ .v3000 = true, .coords = none.coords });
    defer testing.allocator.free(w3);
    try testing.expect(std.mem.indexOf(u8, w2, "    1.5000    0.0000    0.0000 C") != null);
    try testing.expect(std.mem.indexOf(u8, w3, "M  V30 1 C 1.500000 0.000000 0.000000") != null);
}

test "ring bond count, substitution and unsaturation" {
    const block =
        \\
        \\  test
        \\
        \\  2  1  0  0  0  0  0  0  0  0999 V2000
        \\    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
        \\  1  2  1  0
        \\M  RBC  1   1   2
        \\M  UNS  1   1   1
        \\M  END
        \\
    ;
    var q = try parseQuery(testing.allocator, block, .{});
    defer q.deinit();
    try testing.expectEqual(@as(usize, 1), try countMatches(&q, "Oc1ccccc1"));
    try testing.expectEqual(@as(usize, 0), try countMatches(&q, "OC1CCCCC1"));
    try testing.expectEqual(@as(usize, 0), try countMatches(&q, "OC(=O)C"));
}
