//! RECAP fragmentation (Lewell et al., J. Chem. Inf. Comput. Sci. 1998, 38,
//! 511-522), as RDKit implements it in `rdkit/Chem/Recap.py`.
//!
//! Twelve reactions cut the bonds chemists make (amide, ester, amine,
//! urea, ether, olefin, sulfonamide, bonds of aromatic rings and of ring
//! nitrogens to the rest), leaving an unlabelled dummy atom `*` on each
//! side. `Recap.decompose` applies every reaction at every place it fits,
//! to the molecule and then to each fragment it produced, and records the
//! hierarchy: each node is a fragment (by canonical SMILES) and its
//! children the fragments one cut makes. A cut is not done when one of its
//! fragments would be nothing but up to three carbons and dummies, written
//! as RDKit writes them (`*C`, `*CC`, `*CCC`, but not isopropyl `*C(C)C`).
//!
//! The usual RECAP result is `Hierarchy.leaves`: the fragments that cannot
//! be cut further. `Hierarchy.allChildren` lists every fragment below the
//! molecule.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const reaction = @import("reaction.zig");
const smiles_writer = @import("smiles_writer.zig");
const brics = @import("brics.zig");
const fragment = @import("fragment.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;

/// `reactionDefs` of `Recap.py`, in order.
pub const reaction_smarts = [_][]const u8{
    // urea
    "[#7;+0;D2,D3:1]!@C(!@=O)!@[#7;+0;D2,D3:2]>>*[#7:1].[#7:2]*",
    // amide
    "[C;!$(C([#7])[#7]):1](=!@[O:2])!@[#7;+0;!D1:3]>>*[C:1]=[O:2].*[#7:3]",
    // ester
    "[C:1](=!@[O:2])!@[O;+0:3]>>*[C:1]=[O:2].[O:3]*",
    // amines
    "[N;!D1;+0;!$(N-C=[#7,#8,#15,#16])](-!@[*:1])-!@[*:2]>>*[*:1].[*:2]*",
    // cyclic amines
    "[#7;R;D3;+0:1]-!@[*:2]>>*[#7:1].[*:2]*",
    // ether
    "[#6:1]-!@[O;+0]-!@[#6:2]>>[#6:1]*.*[#6:2]",
    // olefin
    "[C:1]=!@[C:2]>>[C:1]*.*[C:2]",
    // aromatic nitrogen - aliphatic carbon
    "[n;+0:1]-!@[C:2]>>[n:1]*.[C:2]*",
    // lactam nitrogen - aliphatic carbon
    "[O:3]=[C:4]-@[N;+0:1]-!@[C:2]>>[O:3]=[C:4]-[N:1]*.[C:2]*",
    // aromatic carbon - aromatic carbon
    "[c:1]-!@[c:2]>>[c:1]*.*[c:2]",
    // aromatic nitrogen - aromatic carbon (not part of the original set)
    "[n;+0:1]-!@[c:2]>>[n:1]*.*[c:2]",
    // sulphonamide
    "[#7;+0;D2,D3:1]-!@[S:2](=[O:3])=[O:4]>>[#7:1]*.*[S:2](=[O:3])=[O:4]",
};

pub const InitError = reaction.ParseError;
pub const Error = reaction.RunError;

pub const Options = struct {
    /// When positive, a cut is not done if one of its fragments has fewer
    /// atoms than this, not counting dummies; the rule about small carbon
    /// fragments then does not apply (`minFragmentSize`).
    min_fragment_size: u32 = 0,
};

/// The RECAP hierarchy of a molecule. Node 0 is the molecule itself.
pub const Hierarchy = struct {
    arena: std.heap.ArenaAllocator,
    nodes: []Node,

    pub const Node = struct {
        /// Canonical SMILES.
        smiles: []const u8,
        /// Indices of the fragments one cut of this node makes, in the
        /// order they were found.
        children: []const u32,
    };

    pub fn deinit(self: *Hierarchy) void {
        self.arena.deinit();
        self.* = undefined;
    }

    /// SMILES of the fragments that cannot be cut further, sorted
    /// (`GetLeaves`). Empty when the molecule itself cannot be cut. The
    /// caller owns the result; free it with `brics.freeSmiles`.
    pub fn leaves(self: *const Hierarchy, allocator: Allocator) Allocator.Error![][]u8 {
        return self.collect(allocator, true);
    }

    /// SMILES of every fragment below the molecule, sorted
    /// (`GetAllChildren`).
    pub fn allChildren(self: *const Hierarchy, allocator: Allocator) Allocator.Error![][]u8 {
        return self.collect(allocator, false);
    }

    fn collect(self: *const Hierarchy, allocator: Allocator, terminal_only: bool) Allocator.Error![][]u8 {
        // Every node was reached from the molecule, and no fragment has a
        // descendant equal to itself (each cut removes atoms).
        var names: std.ArrayList([]const u8) = .empty;
        defer names.deinit(allocator);
        for (self.nodes[1..]) |n| {
            if (terminal_only and n.children.len != 0) continue;
            try names.append(allocator, n.smiles);
        }
        return brics.sortedCopy(allocator, names.items);
    }
};

/// The compiled RECAP reactions. Build once, use for many molecules;
/// read-only after `init`.
pub const Recap = struct {
    reactions: [reaction_smarts.len]reaction.Reaction,

    pub fn init(allocator: Allocator) InitError!Recap {
        var self: Recap = .{ .reactions = undefined };
        var n: usize = 0;
        errdefer for (self.reactions[0..n]) |*r| r.deinit();
        for (&self.reactions, reaction_smarts) |*r, text| {
            r.* = try reaction.Reaction.parse(allocator, text, null);
            n += 1;
        }
        return self;
    }

    pub fn deinit(self: *Recap) void {
        for (&self.reactions) |*r| r.deinit();
        self.* = undefined;
    }

    /// The RECAP hierarchy of a sanitized molecule (`RecapDecompose`).
    pub fn decompose(self: *const Recap, allocator: Allocator, mol: *const Mol, options: Options) Error!Hierarchy {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const a = arena.allocator();
        // `a` holds the nodes; `scratch` what one reaction on one node
        // makes, dropped before the next. Products that become nodes are
        // copied to `a`.
        var scratch_arena = std.heap.ArenaAllocator.init(allocator);
        defer scratch_arena.deinit();
        const scratch = scratch_arena.allocator();

        const Work = struct {
            smiles: []const u8,
            mol: Mol,
            children: std.ArrayList(u32) = .empty,
        };
        var nodes: std.ArrayList(Work) = .empty;
        var index: std.StringHashMapUnmanaged(u32) = .empty;

        var start = try mol.clone(a);
        const start_smiles = try smiles_writer.write(a, &start, .{});
        try nodes.append(a, .{ .smiles = start_smiles, .mol = start });
        try index.put(a, start_smiles, 0);

        // Nodes are processed in the order they are found; each once.
        var next: usize = 0;
        while (next < nodes.items.len) : (next += 1) {
            for (&self.reactions) |*rxn| {
                _ = scratch_arena.reset(.retain_capacity);
                var sets = try rxn.runReactant(scratch, &nodes.items[next].mol, 0, .{});
                for (0..sets.len()) |si| {
                    const products = sets.get(si);
                    var names: [2][]const u8 = undefined;
                    var seq_ok = true;
                    for (products, 0..) |*p, k| {
                        // RDKit skips a product it cannot sanitize (and then
                        // fails on it); zchem drops the whole cut.
                        fragment.sanitizeKeepingStereo(scratch, p) catch |err| switch (err) {
                            error.OutOfMemory => return error.OutOfMemory,
                            else => {
                                seq_ok = false;
                                break;
                            },
                        };
                        // The fragment as written: marks that say nothing
                        // here are gone (`p` keeps them for later cuts).
                        var clean = try fragment.cleanedCopy(scratch, p);
                        if (options.min_fragment_size > 0) {
                            if (realAtoms(&clean) < options.min_fragment_size) {
                                seq_ok = false;
                                break;
                            }
                        } else if (isSmallCarbonFragment(&clean)) {
                            seq_ok = false;
                            break;
                        }
                        names[k] = try smiles_writer.write(scratch, &clean, .{});
                    }
                    if (!seq_ok) continue;
                    for (products, names) |*p, name| {
                        const gop = try index.getOrPut(a, name);
                        if (!gop.found_existing) {
                            gop.key_ptr.* = try a.dupe(u8, name);
                            gop.value_ptr.* = @intCast(nodes.items.len);
                            try nodes.append(a, .{ .smiles = gop.key_ptr.*, .mol = try p.clone(a) });
                        }
                        const child = gop.value_ptr.*;
                        const list = &nodes.items[next].children;
                        if (std.mem.indexOfScalar(u32, list.items, child) == null) try list.append(a, child);
                    }
                }
            }
        }

        const out = try a.alloc(Hierarchy.Node, nodes.items.len);
        for (out, nodes.items) |*o, w| o.* = .{ .smiles = w.smiles, .children = w.children.items };
        return .{ .arena = arena, .nodes = out };
    }
};

/// Atoms other than dummies.
fn realAtoms(m: *const Mol) u32 {
    var n: u32 = 0;
    for (m.atoms.items) |atom| {
        if (atom.atomic_num != 0) n += 1;
    }
    return n;
}

/// RDKit's test on the fragment's canonical SMILES: with the dummies and
/// then empty branches removed, the text is "", "C", "CC" or "CCC". That is
/// a chain of at most three plain carbons (no charge, isotope, radical,
/// ring or multiple bond) and dummies, except that a three-carbon chain
/// whose SMILES starts at the middle carbon reads "C(C)C". Which carbon
/// RDKit starts from depends on where the dummies sit; the table was taken
/// from RDKit 2026.09.2 for every placement.
fn isSmallCarbonFragment(m: *const Mol) bool {
    var carbons: [3]AtomIdx = undefined;
    var n_carbons: usize = 0;
    for (m.atoms.items, 0..) |a, i| {
        if (a.atomic_num == 0) {
            if (a.isotope != 0 or a.formal_charge != 0 or a.atom_map != 0 or a.radical_electrons != 0) return false;
            continue;
        }
        if (a.atomic_num != 6 or a.is_aromatic or a.formal_charge != 0 or a.isotope != 0 or
            a.radical_electrons != 0 or a.atom_map != 0 or a.chiral_tag != .none) return false;
        // Written without brackets (the SMILES writer's rule): the
        // hydrogens the valence model gives.
        const implicit: i32 = if (a.implicit_hs > 0) a.implicit_hs else 0;
        if (a.explicit_valence + implicit != 4 and a.totalHs() != 0) return false;
        if (n_carbons == 3) return false;
        carbons[n_carbons] = @intCast(i);
        n_carbons += 1;
    }
    for (m.bonds.items) |b| {
        if (b.order != .single) return false;
    }
    if (n_carbons == 0) return true;
    // Connected and acyclic: a tree on its atoms.
    if (m.numBonds() + 1 != m.numAtoms()) return false;
    if (n_carbons < 3) return true;

    // The middle carbon is the one bonded to both others.
    var dummies: [3]u32 = .{ 0, 0, 0 };
    var middle: ?usize = null;
    for (carbons[0..3], 0..) |c, k| {
        var carbon_nbrs: u32 = 0;
        for (m.bondsOf(c)) |bi| {
            if (m.atoms.items[m.neighbor(c, bi)].atomic_num == 0) dummies[k] += 1 else carbon_nbrs += 1;
        }
        if (carbon_nbrs == 2) middle = k;
    }
    const mid = middle orelse return false;
    const ends = switch (mid) {
        0 => [2]u32{ dummies[1], dummies[2] },
        1 => [2]u32{ dummies[0], dummies[2] },
        else => [2]u32{ dummies[0], dummies[1] },
    };
    const lo = @min(ends[0], ends[1]);
    const hi = @max(ends[0], ends[1]);
    const k2 = dummies[mid];
    // The placements RDKit writes as "*C(C)C...": (terminal, middle,
    // terminal) = (0,1,0), (0,2,0), (0,1,3), (3,1,3).
    const branched = (lo == 0 and hi == 0 and k2 > 0) or (k2 == 1 and hi == 3 and (lo == 0 or lo == 3));
    return !branched;
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const root = @import("root.zig");

fn expectRecap(recap: *const Recap, smiles: []const u8, want_leaves: []const []const u8, want_all: []const []const u8) !void {
    errdefer std.debug.print("smiles: {s}\n", .{smiles});
    var m = try root.parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    var h = try recap.decompose(testing.allocator, &m, .{});
    defer h.deinit();
    const leaves = try h.leaves(testing.allocator);
    defer brics.freeSmiles(testing.allocator, leaves);
    try expectSet(leaves, want_leaves);
    const all = try h.allChildren(testing.allocator);
    defer brics.freeSmiles(testing.allocator, all);
    try expectSet(all, want_all);
}

fn expectSet(got: []const []const u8, want: []const []const u8) !void {
    var canon_want: std.ArrayList([]const u8) = .empty;
    defer {
        for (canon_want.items) |s| testing.allocator.free(s);
        canon_want.deinit(testing.allocator);
    }
    for (want) |w| {
        var m = try root.parseSmiles(testing.allocator, w, .{});
        defer m.deinit();
        try canon_want.append(testing.allocator, try root.writeSmiles(testing.allocator, &m, .{}));
    }
    const sorted = try brics.sortedCopy(testing.allocator, canon_want.items);
    defer brics.freeSmiles(testing.allocator, sorted);
    try testing.expectEqual(sorted.len, got.len);
    for (sorted, got) |w, g| try testing.expectEqualStrings(w, g);
}

// Expected values: RDKit 2026.09.2 (`Recap.py` doctests and runs).
test "recap decompose" {
    var recap = try Recap.init(testing.allocator);
    defer recap.deinit();
    try expectRecap(&recap, "C1CC1Oc1ccccc1-c1ncc(OC)cc1", &.{ "*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*" }, &.{ "*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*", "*c1ccccc1-c1ccc(OC)cn1", "*c1ccccc1OC1CC1" });
    try expectRecap(&recap, "CCCOCCC", &.{}, &.{});
    try expectRecap(&recap, "c1ccccc1-c1ncccc1", &.{ "*c1ccccc1", "*c1ccccn1" }, &.{ "*c1ccccc1", "*c1ccccn1" });
    try expectRecap(&recap, "CC(=O)NCCN(C)CC", &.{ "*C(C)=O", "*NCCN(C)CC" }, &.{ "*C(C)=O", "*NCCN(C)CC" });
    try expectRecap(&recap, "O=C(Nc1ccccc1)NCCC(C)C", &.{ "*NCCC(C)C", "*Nc1ccccc1" }, &.{ "*NCCC(C)C", "*Nc1ccccc1" });
    try expectRecap(&recap, "CCOC(=O)c1ccccc1", &.{ "*C(=O)c1ccccc1", "*OCC" }, &.{ "*C(=O)c1ccccc1", "*OCC" });
    try expectRecap(&recap, "C[C@H](N)C(=O)OCc1ccccc1", &.{ "*C(=O)[C@H](C)N", "*Cc1ccccc1", "*OCc1ccccc1" }, &.{ "*C(=O)[C@H](C)N", "*Cc1ccccc1", "*OCc1ccccc1" });
    try expectRecap(&recap, "CNC(=O)C1=NC=CC(OC2=CC=C(NC(=O)NC3=CC(=C(Cl)C=C3)C(F)(F)F)C=C2)=C1", &.{ "*C(=O)c1cc(*)ccn1", "*NC", "*Nc1ccc(*)cc1", "*Nc1ccc(Cl)c(C(F)(F)F)c1" }, &.{ "*C(=O)c1cc(*)ccn1", "*C(=O)c1cc(Oc2ccc(NC(=O)Nc3ccc(Cl)c(C(F)(F)F)c3)cc2)ccn1", "*NC", "*Nc1ccc(*)cc1", "*Nc1ccc(Cl)c(C(F)(F)F)c1", "*Nc1ccc(Oc2ccnc(C(*)=O)c2)cc1", "*Nc1ccc(Oc2ccnc(C(=O)NC)c2)cc1", "*c1ccc(NC(=O)Nc2ccc(Cl)c(C(F)(F)F)c2)cc1", "*c1ccnc(C(=O)NC)c1" });
}

test "recap keeps the configuration of centres that a cut makes symmetric" {
    // Cutting both esters gives the glycerol carbon two equal arms; RDKit
    // keeps its mark on the fragment, and the ether cut that follows makes
    // it a centre again. The small-fragment rule looks at the fragment as
    // written, without the mark (`*OCC(*)*` stays, as "OCC" is no carbon
    // chain).
    var recap = try Recap.init(testing.allocator);
    defer recap.deinit();
    try expectRecap(&recap, "CCCC(=O)OC[C@H](OC[C@H](C[N+](C)(C)C)C(=O)O)OC(=O)CCC", &.{ "*C(=O)CCC", "*C[C@@H](*)OC[C@H](C[N+](C)(C)C)C(*)=O", "*C[C@H](*)O*", "*C[C@H](C[N+](C)(C)C)C(*)=O", "*O", "*OCC(*)*", "*OC[C@H](*)O*" }, &.{ "*C(*)COC(=O)CCC", "*C(=O)CCC", "*C(=O)[C@H](CO[C@@H](COC(=O)CCC)OC(=O)CCC)C[N+](C)(C)C", "*C(=O)[C@H](CO[C@H](*)COC(=O)CCC)C[N+](C)(C)C", "*C[C@@H](*)OC[C@H](C[N+](C)(C)C)C(*)=O", "*C[C@@H](*)OC[C@H](C[N+](C)(C)C)C(=O)O", "*C[C@@H](O*)OC[C@H](C[N+](C)(C)C)C(*)=O", "*C[C@@H](O*)OC[C@H](C[N+](C)(C)C)C(=O)O", "*C[C@H](*)O*", "*C[C@H](*)OC(=O)CCC", "*C[C@H](C[N+](C)(C)C)C(*)=O", "*C[C@H](C[N+](C)(C)C)C(=O)O", "*C[C@H](OC[C@H](C[N+](C)(C)C)C(*)=O)OC(=O)CCC", "*C[C@H](OC[C@H](C[N+](C)(C)C)C(=O)O)OC(=O)CCC", "*O", "*OCC(*)*", "*OC[C@@H](*)OC[C@H](C[N+](C)(C)C)C(*)=O", "*OC[C@@H](*)OC[C@H](C[N+](C)(C)C)C(=O)O", "*OC[C@@H](O*)OC[C@H](C[N+](C)(C)C)C(*)=O", "*OC[C@@H](O*)OC[C@H](C[N+](C)(C)C)C(=O)O", "*OC[C@H](*)O*", "*OC[C@H](*)OC(=O)CCC", "*OC[C@H](OC[C@H](C[N+](C)(C)C)C(*)=O)OC(=O)CCC", "*OC[C@H](OC[C@H](C[N+](C)(C)C)C(=O)O)OC(=O)CCC", "*O[C@@H](*)COC(=O)CCC", "*O[C@H](COC(=O)CCC)OC[C@H](C[N+](C)(C)C)C(*)=O", "*O[C@H](COC(=O)CCC)OC[C@H](C[N+](C)(C)C)C(=O)O", "*[C@@H](COC(=O)CCC)OC(=O)CCC", "*[C@H](COC(=O)CCC)OC[C@H](C[N+](C)(C)C)C(=O)O" });
}

test "small carbon fragments" {
    const cases = [_]struct { []const u8, bool }{
        .{ "*C", true },
        .{ "*CC", true },
        .{ "*C(*)(*)C", true },
        .{ "*CCC", true },
        .{ "*CC(*)C", true },
        .{ "*C(C)C", false },
        .{ "*C(*)(C)C", false },
        .{ "*C(C)C(*)(*)*", false },
        .{ "*C(*)(*)C(*)(*)*", true },
        .{ "*C(C(*)(*)*)C(*)(*)*", false },
        .{ "*CC(*)(*)C", true },
        .{ "*CCCC", false },
        .{ "*C=C", false },
        .{ "*C1CC1", false },
        .{ "*[13CH3]", false },
        .{ "*OC", false },
    };
    for (cases) |c| {
        var m = try root.parseSmiles(testing.allocator, c[0], .{});
        defer m.deinit();
        testing.expectEqual(c[1], isSmallCarbonFragment(&m)) catch |err| {
            std.debug.print("smiles: {s}\n", .{c[0]});
            return err;
        };
    }
}

test "recap carries allene marks across a cut at a terminal" {
    // The ether cut puts a dummy where the oxygen was: O, CH3, H, CH3 in
    // order of appearance becomes *, CH3, H, CH3 (zchem only: RDKit has no
    // allene stereo).
    var recap = try Recap.init(testing.allocator);
    defer recap.deinit();
    for ([_][2][]const u8{
        .{ "c1ccccc1OC(C)=[C@]=CC", "*C(C)=[C@]=CC" },
        .{ "c1ccccc1OC(C)=[C@@]=CC", "*C(C)=[C@@]=CC" },
    }) |case| {
        var m = try root.parseSmiles(testing.allocator, case[0], .{});
        defer m.deinit();
        var h = try recap.decompose(testing.allocator, &m, .{});
        defer h.deinit();
        const all = try h.allChildren(testing.allocator);
        defer brics.freeSmiles(testing.allocator, all);
        var w = try root.parseSmiles(testing.allocator, case[1], .{});
        defer w.deinit();
        const want = try root.writeSmiles(testing.allocator, &w, .{});
        defer testing.allocator.free(want);
        var found = false;
        for (all) |t| found = found or std.mem.eql(u8, t, want);
        errdefer for (all) |t| std.debug.print("{s}\n", .{t});
        try testing.expect(found);
    }
}
