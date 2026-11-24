//! Enumerating the molecules a V3000 Molfile describes
//! (`Code/GraphMol/MolEnumerator`: `PositionVariation.cpp`, `LinkNode.cpp`,
//! `RepeatUnit.cpp`, `MolEnumerator.cpp`).
//!
//! `enumerate` takes a parsed Molfile (`molfile.Raw`, whose `features` hold
//! what the file says; `rawFromCxsmiles` makes one from CXSMILES) and
//! applies, in RDKit's order, to each molecule of the previous round:
//!
//! 1. position variation: a bond with `ENDPTS=(...) ATTACH=ANY` attaches its
//!    substituent atom to each of the listed atoms in turn; the bond's other
//!    atom (the dummy that stood for the attachment point) goes;
//! 2. repeat units: each SRU S-group (`CONNECT=HT` or `HH`) is repeated as
//!    often as its label says (`n`: 0 to n times, `m-n`: m to n, anything
//!    else 0 to 3), head to tail, or head to head and tail to tail
//!    alternating;
//! 3. link nodes: the atom of a `LINKNODE` is repeated between its two
//!    neighbours `min` to `max` times. Only nodes with two bonds, and only
//!    molecules in one piece.
//!
//! Each operation gives the Cartesian product of its choices (the first
//! choice varies slowest), cut off after `max_per_operation` molecules for
//! each molecule it is applied to. Nothing enumerated, no molecule: the
//! result is empty, as RDKit's empty bundle.
//!
//! The molecules are the graphs of the file after the changes, run through
//! the reader's perception (hydrogen removal, sanitization). Coordinates,
//! wedges and stereo marks are not carried over: RDKit keeps the chiral
//! tags of the parent, whose meaning changes with the bonds an atom gains
//! or loses. Bonds made by the operations are single; the bonds of a link
//! node's atom to its neighbours become single in every copy (RDKit builds
//! them from a reaction template). Every copy of a link node's atom carries
//! a copy of the atoms hanging on it (not through its two neighbours).
//!
//! Molecules zchem cannot sanitize are counted in `Result.failed` and left
//! out (RDKit does not sanitize them).

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const molfile = @import("molfile.zig");
const builder = @import("builder.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const Atom = mol_mod.Atom;
const BondOrder = mol_mod.BondOrder;

pub const Error = error{
    /// The features cannot be enumerated (RDKit raises): see `Diagnostic`.
    CannotEnumerate,
} || Allocator.Error;

pub const Diagnostic = struct {
    message: []const u8 = "",
};

pub const Options = struct {
    /// Most molecules made by one operation from one molecule
    /// (`maxPerOperation`); 0 for RDKit's default, 1000.
    max_per_operation: usize = 1000,
};

pub const CxOptions = struct {
    smiles_dialect: @import("smiles_parser.zig").Dialect = .opensmiles,
    diagnostic: ?*@import("root.zig").Diagnostic = null,
};

/// The input of `enumerate` from a SMILES line with a CXSMILES block, as
/// RDKit's `MolFromSmiles` prepares it for `MolEnumerator.Enumerate`:
///
/// - `LN:a:min.max[.n1.n2],...` link nodes (atom `a` repeated between
///   `n1` and `n2`; without them, its two neighbours);
/// - `m:d:a1.a2...,...` position variation (the bond of the dummy `d`,
///   which must have one, attaches to any of the atoms listed);
/// - `Sg:n:atoms:label:connect[:head bonds:tail bonds]` repeat units
///   (`ht`, `hh` or `eu`, `,f` for flipped); without crossing bonds, the
///   bonds leaving the first and the last atom of the list, as RDKit's
///   `setupUnmarkedPolymerSGroup`. Other S-group types are skipped.
///
/// Atoms and bonds are numbered as written. The molecule is the SMILES
/// read with its explicit hydrogens (the products lose them in
/// perception); the rest of the block is read as `parseSmiles` reads it
/// without `strict_cx`, so the first of these fields ends it. Text after
/// the block (a name) becomes `Raw.name`.
pub fn rawFromCxsmiles(allocator: Allocator, text: []const u8, options: CxOptions) (Allocator.Error || error{InvalidSmiles})!molfile.Raw {
    const cxsmiles = @import("cxsmiles.zig");
    const parts = cxsmiles.split(text);
    const smiles = if (parts.block) |b| try std.fmt.allocPrint(allocator, "{s} {s}", .{ parts.smiles, b }) else try allocator.dupe(u8, parts.smiles);
    defer allocator.free(smiles);
    var mol = root.parseSmiles(allocator, smiles, .{
        .remove_hs = false,
        .strict_cx = false,
        .smiles_dialect = options.smiles_dialect,
        .diagnostic = options.diagnostic,
    }) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return error.InvalidSmiles,
    };
    errdefer mol.deinit();
    mol.clearCoords();
    var features: molfile.Features = .{};
    errdefer features.deinit(allocator);
    if (parts.block) |b| features = cxFeatures(allocator, &mol, b) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.Invalid => {
            if (options.diagnostic) |d| d.* = .{ .message = "malformed LN:, m: or Sg: field" };
            return error.InvalidSmiles;
        },
    };
    const wedges = try allocator.alloc(@import("coord_stereo.zig").Wedge, mol.numBonds());
    @memset(wedges, .none);
    return .{
        .allocator = allocator,
        .mol = mol,
        .wedges = wedges,
        .name = parts.rest,
        .chiral_flag = false,
        .end = text.len,
        .features = features,
    };
}

const CxReader = struct {
    text: []const u8,
    pos: usize = 0,

    fn peek(self: *const CxReader) ?u8 {
        return if (self.pos < self.text.len) self.text[self.pos] else null;
    }

    fn eat(self: *CxReader, c: u8) bool {
        if (self.peek() == c) {
            self.pos += 1;
            return true;
        }
        return false;
    }

    fn startsDigit(self: *const CxReader) bool {
        const c = self.peek() orelse return false;
        return std.ascii.isDigit(c);
    }

    fn int(self: *CxReader) error{Invalid}!u32 {
        const start = self.pos;
        while (self.startsDigit()) self.pos += 1;
        if (self.pos == start) return error.Invalid;
        return std.fmt.parseInt(u32, self.text[start..self.pos], 10) catch error.Invalid;
    }

    /// Integers separated by commas (RDKit's `read_int_list`); a comma
    /// not followed by a digit is consumed and ends the list.
    fn intList(self: *CxReader, a: Allocator) (error{Invalid} || Allocator.Error)![]u32 {
        var out: std.ArrayList(u32) = .empty;
        while (self.startsDigit()) {
            try out.append(a, try self.int());
            if (!self.eat(',')) break;
        }
        return out.toOwnedSlice(a);
    }

    /// Text up to one of `stops`.
    fn textTo(self: *CxReader, stops: []const u8) []const u8 {
        const start = self.pos;
        while (self.peek()) |c| {
            if (std.mem.indexOfScalar(u8, stops, c) != null) break;
            self.pos += 1;
        }
        return self.text[start..self.pos];
    }

    /// Skips a field this reader does not use: up to a comma outside
    /// parentheses and `$...$` that is not followed by a digit.
    fn skipField(self: *CxReader) void {
        var depth: usize = 0;
        var in_label = false;
        while (self.peek()) |c| : (self.pos += 1) {
            switch (c) {
                '(' => if (!in_label) {
                    depth += 1;
                },
                ')' => if (!in_label and depth > 0) {
                    depth -= 1;
                },
                '$' => in_label = !in_label,
                ',' => if (depth == 0 and !in_label) {
                    const next = if (self.pos + 1 < self.text.len) self.text[self.pos + 1] else 0;
                    if (!std.ascii.isDigit(next)) {
                        self.pos += 1;
                        return;
                    }
                },
                else => {},
            }
        }
    }
};

/// Reads the `LN:`, `m:` and `Sg:` fields of a CXSMILES block onto `mol`'s
/// numbering.
fn cxFeatures(allocator: Allocator, mol: *const Mol, block: []const u8) (error{Invalid} || Allocator.Error)!molfile.Features {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const a = arena_state.allocator();
    const n_atoms = mol.numAtoms();
    var vars: std.ArrayList(molfile.VariableBond) = .empty;
    var links: std.ArrayList(molfile.LinkNode) = .empty;
    var srus: std.ArrayList(molfile.Sru) = .empty;
    var n_sgroups: i32 = 0;

    var r: CxReader = .{ .text = std.mem.trim(u8, block, "|") };
    while (r.pos < r.text.len) {
        const rest = r.text[r.pos..];
        if (std.mem.startsWith(u8, rest, "LN:")) {
            r.pos += 3;
            while (r.startsDigit()) {
                const atom = try r.int();
                if (!r.eat(':')) return error.Invalid;
                const min = try r.int();
                if (!r.eat('.')) return error.Invalid;
                const max = try r.int();
                var nbrs: [2]u32 = undefined;
                if (r.eat('.')) {
                    nbrs[0] = try r.int();
                    if (!r.eat('.')) return error.Invalid;
                    nbrs[1] = try r.int();
                } else {
                    if (atom >= n_atoms or mol.degree(atom) != 2) return error.Invalid;
                    for (mol.bondsOf(atom), 0..) |b, k| nbrs[k] = mol.bonds.items[b].other(atom);
                }
                _ = r.eat(',');
                if (atom >= n_atoms or nbrs[0] >= n_atoms or nbrs[1] >= n_atoms) continue;
                const bonds = try a.alloc([2]AtomIdx, 2);
                bonds[0] = .{ atom, nbrs[0] };
                bonds[1] = .{ atom, nbrs[1] };
                try links.append(a, .{ .min = min, .max = max, .bonds = bonds });
            }
        } else if (std.mem.startsWith(u8, rest, "m:")) {
            r.pos += 2;
            while (r.startsDigit()) {
                const atom = try r.int();
                if (atom < n_atoms and mol.degree(atom) != 1) return error.Invalid;
                if (!r.eat(':')) return error.Invalid;
                var others: std.ArrayList(AtomIdx) = .empty;
                while (r.startsDigit()) {
                    const o = try r.int();
                    if (o < n_atoms) try others.append(a, o);
                    _ = r.eat('.');
                }
                _ = r.eat(',');
                if (atom >= n_atoms) continue;
                try vars.append(a, .{ .bond = mol.bondsOf(atom)[0], .endpoints = others.items });
            }
        } else if (std.mem.startsWith(u8, rest, "Sg:")) {
            r.pos += 3;
            n_sgroups += 1;
            const type_code = r.textTo(":");
            if (!r.eat(':')) return error.Invalid;
            const atoms_in = try r.intList(a);
            var label: []const u8 = "";
            var connect_text: []const u8 = "";
            var head: []u32 = &.{};
            var tail: []u32 = &.{};
            if (r.eat(':')) {
                label = r.textTo(":|,");
                if (r.eat(':')) {
                    connect_text = r.textTo(":|,");
                    if (r.eat(':')) {
                        head = try r.intList(a);
                        if (r.eat(':')) tail = try r.intList(a);
                    }
                }
            }
            if (r.peek() == ',') r.pos += 1;
            if (!std.mem.eql(u8, type_code, "n")) continue;
            var atoms: std.ArrayList(AtomIdx) = .empty;
            for (atoms_in) |x| if (x < n_atoms) try atoms.append(a, x);
            if (atoms.items.len == 0) continue;
            for (head) |x| if (x >= mol.numBonds()) return error.Invalid;
            for (tail) |x| if (x >= mol.numBonds()) return error.Invalid;
            const flipped = std.mem.indexOf(u8, connect_text, "&#44;f") != null or std.mem.indexOf(u8, connect_text, ",f") != null;
            const connect: molfile.SruConnect = if (std.mem.startsWith(u8, connect_text, "hh"))
                .head_to_head
            else if (std.mem.startsWith(u8, connect_text, "ht"))
                .head_to_tail
            else
                .other;
            if (head.len == 0 and tail.len == 0) {
                // RDKit's setupUnmarkedPolymerSGroup.
                var hl: std.ArrayList(u32) = .empty;
                var tl: std.ArrayList(u32) = .empty;
                const first = atoms.items[0];
                for (mol.bondsOf(first)) |b| {
                    const nbr = mol.bonds.items[b].other(first);
                    if (std.mem.indexOfScalar(AtomIdx, atoms.items, nbr) != null) continue;
                    if (atoms.items.len > 1 or hl.items.len == 0) {
                        try hl.append(a, b);
                    } else if (tl.items.len == 0) {
                        try tl.append(a, b);
                    }
                }
                if (atoms.items.len > 1) {
                    const last = atoms.items[atoms.items.len - 1];
                    for (mol.bondsOf(last)) |b| {
                        const nbr = mol.bonds.items[b].other(last);
                        if (std.mem.indexOfScalar(AtomIdx, atoms.items, nbr) == null) try tl.append(a, b);
                    }
                }
                head = hl.items;
                tail = tl.items;
            }
            if (head.len == 0 and tail.len == 0) continue;
            const bonds = try a.alloc(BondIdx, head.len + tail.len);
            @memcpy(bonds[0..head.len], head);
            @memcpy(bonds[head.len..], tail);
            const n_pairs = @min(head.len, tail.len);
            const xbcorr = try a.alloc(BondIdx, 2 * n_pairs);
            for (0..n_pairs) |i| {
                xbcorr[2 * i] = head[i];
                xbcorr[2 * i + 1] = if (flipped) tail[tail.len - i - 1] else tail[i];
            }
            try srus.append(a, .{ .number = n_sgroups, .atoms = atoms.items, .bonds = bonds, .xbcorr = xbcorr, .connect = connect, .label = @constCast(label) });
        } else {
            r.skipField();
        }
    }

    // Copy out of the arena into what `Features.deinit` frees.
    var out: molfile.Features = .{};
    errdefer out.deinit(allocator);
    out.variable_bonds = try allocator.alloc(molfile.VariableBond, vars.items.len);
    for (out.variable_bonds) |*v| v.* = .{ .bond = 0, .endpoints = &.{} };
    for (vars.items, out.variable_bonds) |v, *o| o.* = .{ .bond = v.bond, .endpoints = try allocator.dupe(AtomIdx, v.endpoints) };
    out.link_nodes = try allocator.alloc(molfile.LinkNode, links.items.len);
    for (out.link_nodes) |*l| l.* = .{ .min = 0, .max = 0, .bonds = &.{} };
    for (links.items, out.link_nodes) |l, *o| o.* = .{ .min = l.min, .max = l.max, .bonds = try allocator.dupe([2]AtomIdx, l.bonds) };
    out.sru = try allocator.alloc(molfile.Sru, srus.items.len);
    for (out.sru) |*s| s.* = .{ .number = 0, .atoms = &.{}, .bonds = &.{}, .xbcorr = &.{}, .connect = .other, .label = &.{} };
    for (srus.items, out.sru) |s, *o| o.* = .{
        .number = s.number,
        .atoms = try allocator.dupe(AtomIdx, s.atoms),
        .bonds = try allocator.dupe(BondIdx, s.bonds),
        .xbcorr = try allocator.dupe(BondIdx, s.xbcorr),
        .connect = s.connect,
        .label = try allocator.dupe(u8, s.label),
    };
    return out;
}

pub const Result = struct {
    allocator: Allocator,
    mols: []Mol,
    /// Molecules that could not be sanitized.
    failed: usize,

    pub fn deinit(self: *Result) void {
        for (self.mols) |*m| m.deinit();
        self.allocator.free(self.mols);
        self.* = undefined;
    }
};

// ---------------------------------------------------------------------------
// A small mutable graph: the enumeration works on these, in an arena.

const none: u32 = std.math.maxInt(u32);

const WAtom = struct {
    atom: Atom,
    /// The atom's index in the file; copies carry their original's.
    orig: u32,
    // Markers of the repeat unit operation (RDKit's atom properties).
    head: u32 = none,
    tail: u32 = none,
    head_head: bool = false,
    head_frame: []const u32 = &.{},
    tail_frame: []const u32 = &.{},
    poly: bool = false,
    /// Link node tag: the original index plus one.
    tag: u32 = 0,
};

const WBond = struct {
    a: u32,
    b: u32,
    order: BondOrder,
    /// Dropped by `compact`.
    gone: bool = false,
};

const WMol = struct {
    atoms: std.ArrayList(WAtom) = .empty,
    bonds: std.ArrayList(WBond) = .empty,

    fn clone(self: *const WMol, a: Allocator) Allocator.Error!WMol {
        return .{
            .atoms = try self.atoms.clone(a),
            .bonds = try self.bonds.clone(a),
        };
    }

    fn bondBetween(self: *const WMol, x: u32, y: u32) ?usize {
        for (self.bonds.items, 0..) |b, i| {
            if (b.gone) continue;
            if ((b.a == x and b.b == y) or (b.a == y and b.b == x)) return i;
        }
        return null;
    }

    fn addBond(self: *WMol, a: Allocator, x: u32, y: u32, order: BondOrder) Allocator.Error!void {
        try self.bonds.append(a, .{ .a = x, .b = y, .order = order });
    }

    /// The other atoms of the bonds of `x`, in bond order.
    fn neighbors(self: *const WMol, a: Allocator, x: u32) Allocator.Error![]u32 {
        var out: std.ArrayList(u32) = .empty;
        for (self.bonds.items) |b| {
            if (b.gone) continue;
            if (b.a == x) try out.append(a, b.b) else if (b.b == x) try out.append(a, b.a);
        }
        return out.items;
    }

    /// `insertMol`: appends a copy of `other`.
    fn insert(self: *WMol, a: Allocator, other: *const WMol) Allocator.Error!void {
        const off: u32 = @intCast(self.atoms.items.len);
        try self.atoms.appendSlice(a, other.atoms.items);
        for (other.bonds.items) |b| {
            if (b.gone) continue;
            try self.bonds.append(a, .{ .a = b.a + off, .b = b.b + off, .order = b.order });
        }
    }

    /// The molecule without the atoms flagged in `doomed`; also the atoms'
    /// new indices.
    fn without(self: *const WMol, a: Allocator, doomed: []const bool) Allocator.Error!WMol {
        var out: WMol = .{};
        const map = try a.alloc(u32, self.atoms.items.len);
        for (self.atoms.items, 0..) |atom, i| {
            if (doomed[i]) {
                map[i] = none;
                continue;
            }
            map[i] = @intCast(out.atoms.items.len);
            try out.atoms.append(a, atom);
        }
        for (self.bonds.items) |b| {
            if (b.gone or map[b.a] == none or map[b.b] == none) continue;
            try out.bonds.append(a, .{ .a = map[b.a], .b = map[b.b], .order = b.order });
        }
        return out;
    }

    fn indexOfOrig(self: *const WMol, orig: u32) ?u32 {
        for (self.atoms.items, 0..) |atom, i| {
            if (atom.orig == orig) return @intCast(i);
        }
        return null;
    }
};

const LinkSpec = struct {
    min: u32,
    max: u32,
    /// (atom, neighbour) pairs, original indices.
    bonds: []const [2]u32,
};

const SruSpec = struct {
    atoms: []const u32,
    /// Crossing bonds as atom pairs (original indices).
    bonds: []const [2]u32,
    xbcorr: []const [2]u32,
    connect: molfile.SruConnect,
    label: []const u8,
};

/// A bond that can attach to several atoms: `atom` is the substituent that
/// moves, `dummy` the atom that stood for the attachment point (both
/// original indices).
const VariationPoint = struct { atom: u32, dummy: u32, endpoints: []const u32 };

/// A molecule on its way through the operations.
const Model = struct {
    g: WMol,
    vars: []const VariationPoint,
    links: []const LinkSpec,
    srus: []const SruSpec,
};

/// Enumerates the molecules of `raw`; see the module documentation.
pub fn enumerate(allocator: Allocator, raw: *const molfile.Raw, options: Options, diag: ?*Diagnostic) Error!Result {
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const a = arena.allocator();
    var ctx: Context = .{ .a = a, .max = if (options.max_per_operation == 0) 1000 else options.max_per_operation, .diag = diag };

    const model = try ctx.fromRaw(raw);
    var round: std.ArrayList(Model) = .empty;
    try round.append(a, model);
    var found = false;
    const ops = [_]*const fn (*Context, Model, *std.ArrayList(Model)) Error!bool{ &positionVariation, &repeatUnits, &linkNodes };
    for (ops) |op| {
        var next: std.ArrayList(Model) = .empty;
        for (round.items) |m| {
            if (try op(&ctx, m, &next)) found = true;
        }
        round = next;
    }
    var mols: std.ArrayList(Mol) = .empty;
    errdefer {
        for (mols.items) |*m| m.deinit();
        mols.deinit(allocator);
    }
    var failed: usize = 0;
    if (found) {
        for (round.items) |m| {
            var mol = try toMol(allocator, m.g);
            builder.perceive(allocator, &mol, .{}) catch |err| switch (err) {
                error.OutOfMemory => {
                    mol.deinit();
                    return error.OutOfMemory;
                },
                else => {
                    mol.deinit();
                    failed += 1;
                    continue;
                },
            };
            errdefer mol.deinit();
            try mols.append(allocator, mol);
        }
    }
    return .{ .allocator = allocator, .mols = try mols.toOwnedSlice(allocator), .failed = failed };
}

const Context = struct {
    a: Allocator,
    max: usize,
    diag: ?*Diagnostic,

    fn fail(self: *Context, message: []const u8) Error {
        if (self.diag) |d| d.message = message;
        return error.CannotEnumerate;
    }

    fn fromRaw(self: *Context, raw: *const molfile.Raw) Error!Model {
        const a = self.a;
        var g: WMol = .{};
        for (raw.mol.atoms.items, 0..) |atom, i| try g.atoms.append(a, .{ .atom = atom, .orig = @intCast(i) });
        for (raw.mol.bonds.items) |b| try g.bonds.append(a, .{ .a = b.begin, .b = b.end, .order = b.order });

        const links = try a.alloc(LinkSpec, raw.features.link_nodes.len);
        for (raw.features.link_nodes, links) |l, *out| out.* = .{ .min = l.min, .max = l.max, .bonds = try a.dupe([2]u32, l.bonds) };
        const srus = try a.alloc(SruSpec, raw.features.sru.len);
        for (raw.features.sru, srus) |s, *out| {
            const bonds = try a.alloc([2]u32, s.bonds.len);
            for (s.bonds, bonds) |bi, *p| p.* = .{ raw.mol.bonds.items[bi].begin, raw.mol.bonds.items[bi].end };
            const xb = try a.alloc([2]u32, s.xbcorr.len);
            for (s.xbcorr, xb) |bi, *p| p.* = .{ raw.mol.bonds.items[bi].begin, raw.mol.bonds.items[bi].end };
            out.* = .{ .atoms = try a.dupe(u32, s.atoms), .bonds = bonds, .xbcorr = xb, .connect = s.connect, .label = try a.dupe(u8, s.label) };
        }
        const vars = try a.alloc(VariationPoint, raw.features.variable_bonds.len);
        for (raw.features.variable_bonds, vars) |vb, *p| {
            const b = raw.mol.bonds.items[vb.bond];
            // RDKit moves the begin atom unless it is a dummy; then the end
            // atom (even if that is a dummy too).
            const begin_dummy = raw.mol.atoms.items[b.begin].atomic_num == 0;
            p.* = .{
                .atom = if (begin_dummy) b.end else b.begin,
                .dummy = if (begin_dummy) b.begin else b.end,
                .endpoints = try a.dupe(u32, vb.endpoints),
            };
        }
        return .{ .g = g, .vars = vars, .links = links, .srus = srus };
    }
};

/// Choices of one operation: the index of each point, the first slowest,
/// cut off at `max` combinations (`getVariations`).
fn variations(a: Allocator, counts: []const usize, max: usize) Allocator.Error![][]usize {
    var out: std.ArrayList([]usize) = .empty;
    if (counts.len == 0) return out.items;
    for (counts) |c| if (c == 0) return out.items;
    const which = try a.alloc(usize, counts.len);
    @memset(which, 0);
    while (out.items.len < max) {
        try out.append(a, try a.dupe(usize, which));
        var level = counts.len;
        while (level > 0) {
            level -= 1;
            which[level] += 1;
            if (which[level] < counts[level]) break;
            which[level] = 0;
        } else break;
    }
    return out.items;
}

// ---------------------------------------------------------------------------
// Position variation

fn positionVariation(ctx: *Context, model: Model, out: *std.ArrayList(Model)) Error!bool {
    const a = ctx.a;
    const points = model.vars;
    if (points.len == 0) {
        try out.append(a, model);
        return false;
    }
    const counts = try a.alloc(usize, points.len);
    for (points, counts) |p, *c| c.* = p.endpoints.len;
    const choices = try variations(a, counts, ctx.max);
    for (choices) |which| {
        var g = try model.g.clone(a);
        for (points, which) |p, k| {
            const x = model.g.indexOfOrig(p.atom) orelse return ctx.fail("variation point atom not found");
            const y = model.g.indexOfOrig(p.endpoints[k]) orelse return ctx.fail("bad variation point index");
            if (g.bondBetween(x, y) != null) continue;
            try g.addBond(a, x, y, .single);
        }
        const doomed = try a.alloc(bool, g.atoms.items.len);
        @memset(doomed, false);
        for (points) |p| {
            if (model.g.indexOfOrig(p.dummy)) |d| doomed[d] = true;
        }
        try out.append(a, .{ .g = try g.without(a, doomed), .vars = &.{}, .links = model.links, .srus = model.srus });
    }
    return choices.len > 0;
}

// ---------------------------------------------------------------------------
// Repeat units

const Marks = struct {
    // Per original atom of the repeat group tags, kept on the working graph.
};

fn tagAtoms(g: *WMol, a: Allocator, bond: [2]u32, sg: []const bool, index: u32, head: bool, connect: molfile.SruConnect) Error!void {
    // `head`: this bond tags the head (`headmarker`, frame `tailmarker_frame`),
    // else the tail.
    var inner: u32 = undefined;
    var frame: u32 = undefined;
    if (sg[bond[0]]) {
        inner = bond[0];
        frame = bond[1];
    } else if (sg[bond[1]]) {
        inner = bond[1];
        frame = bond[0];
    } else return error.CannotEnumerate;
    const atom = &g.atoms.items[inner];
    if (head) atom.head = index else atom.tail = index;
    if (connect == .head_to_head) atom.head_head = true;
    const fa = &g.atoms.items[frame];
    const old = if (head) fa.tail_frame else fa.head_frame;
    const grown = try a.alloc(u32, old.len + 1);
    @memcpy(grown[0..old.len], old);
    grown[old.len] = index;
    if (head) fa.tail_frame = grown else fa.head_frame = grown;
}

/// `parse_repeat_counts`: the first count and one more than the last.
fn repeatCounts(label: []const u8) [2]usize {
    const default: [2]usize = .{ 0, 4 };
    if (label.len == 0) return default;
    var i: usize = 0;
    while (i < label.len and std.ascii.isDigit(label[i])) i += 1;
    if (i == 0) return default;
    const first = std.fmt.parseInt(usize, label[0..i], 10) catch return default;
    if (i == label.len) return .{ 0, first + 1 };
    if (label[i] != '-') return default;
    const rest = label[i + 1 ..];
    if (rest.len == 0) return default;
    for (rest) |c| if (!std.ascii.isDigit(c)) return default;
    const last = std.fmt.parseInt(usize, rest, 10) catch return default;
    if (last < first) return default;
    return .{ first, last + 1 };
}

fn repeatUnits(ctx: *Context, model: Model, out: *std.ArrayList(Model)) Error!bool {
    const a = ctx.a;
    var specs: std.ArrayList(SruSpec) = .empty;
    for (model.srus) |s| {
        if (s.connect == .other) continue;
        try specs.append(a, s);
    }
    if (specs.items.len == 0) {
        try out.append(a, model);
        return false;
    }
    if (model.links.len > 0) return ctx.fail("cannot enumerate molecules which include both SRUs and LINKNODEs");

    const n = model.g.atoms.items.len;
    var g = try model.g.clone(a);
    const in_sru = try a.alloc(bool, n);
    @memset(in_sru, false);
    var sg_sets: std.ArrayList([]bool) = .empty;
    const mins = try a.alloc(usize, specs.items.len);
    const counts = try a.alloc(usize, specs.items.len);

    for (specs.items, 0..) |s, si| {
        const range = repeatCounts(s.label);
        mins[si] = range[0];
        counts[si] = range[1] - range[0];
        const set = try a.alloc(bool, n);
        @memset(set, false);
        for (s.atoms) |oa| {
            const idx = model.g.indexOfOrig(oa) orelse return ctx.fail("S-group atom not found");
            if (in_sru[idx]) return ctx.fail("cannot enumerate overlapping SRU groups");
            set[idx] = true;
            in_sru[idx] = true;
        }
        try sg_sets.append(a, set);
        const index: u32 = @intCast(si + 1);
        const bonds = try a.alloc([2]u32, s.bonds.len);
        for (s.bonds, bonds) |b, *p| {
            p.* = .{ model.g.indexOfOrig(b[0]) orelse return ctx.fail("S-group bond not found"), model.g.indexOfOrig(b[1]) orelse return ctx.fail("S-group bond not found") };
        }
        if (bonds.len == 2) {
            try tagAtoms(&g, a, bonds[0], set, index, true, s.connect);
            try tagAtoms(&g, a, bonds[1], set, index, false, s.connect);
        } else if (bonds.len == 4) {
            // The correspondence of the crossing bonds, or their order.
            var xb: [4][2]u32 = undefined;
            if (s.xbcorr.len == 4) {
                for (s.xbcorr, 0..) |b, k| xb[k] = .{ model.g.indexOfOrig(b[0]) orelse return ctx.fail("S-group bond not found"), model.g.indexOfOrig(b[1]) orelse return ctx.fail("S-group bond not found") };
            } else {
                xb = .{ bonds[0], bonds[2], bonds[1], bonds[3] };
            }
            const ladder: u32 = 100000;
            try tagAtoms(&g, a, xb[0], set, index, true, s.connect);
            try tagAtoms(&g, a, xb[2], set, index + ladder, true, s.connect);
            try tagAtoms(&g, a, xb[1], set, index, false, s.connect);
            try tagAtoms(&g, a, xb[3], set, index + ladder, false, s.connect);
        } else return ctx.fail("can only handle SRUs with two or four bonds");
    }

    // The frame: everything outside the repeat units; the repeats: each
    // unit on its own, its atoms marked as polymer.
    const frame = try g.without(a, in_sru);
    const repeats = try a.alloc(WMol, specs.items.len);
    for (sg_sets.items, repeats) |set, *r| {
        const not_in = try a.alloc(bool, n);
        for (set, not_in) |s, *x| x.* = !s;
        r.* = try g.without(a, not_in);
        for (r.atoms.items) |*at| at.poly = true;
    }

    const choices = try variations(a, counts, ctx.max);
    for (choices) |which| {
        var res: WMol = .{};
        try res.insert(a, &frame);
        var head_map: std.AutoArrayHashMapUnmanaged(u32, u32) = .empty;
        var tail_map: std.AutoArrayHashMapUnmanaged(u32, u32) = .empty;
        try constructMaps(ctx, &res, &head_map, &tail_map);
        for (which, 0..) |w, si| {
            var filling: WMol = .{};
            var it: usize = 0;
            while (it < mins[si] + w) : (it += 1) {
                const orig_count: u32 = @intCast(filling.atoms.items.len);
                try filling.insert(a, &repeats[si]);
                if (it % 2 == 1) flipHeadHead(&filling, orig_count);
                if (it > 0) try connectRepeatAtoms(ctx, &filling, orig_count);
            }
            const n_orig: u32 = @intCast(res.atoms.items.len);
            try res.insert(a, &filling);
            try connectToFrame(a, &res, n_orig, &head_map, &tail_map);
        }
        // Dangling heads and tails that fit.
        var keys = head_map.iterator();
        while (keys.next()) |e| {
            if (tail_map.get(e.key_ptr.*)) |t| try res.addBond(a, e.value_ptr.*, t, .single);
        }
        try out.append(a, .{ .g = res, .vars = &.{}, .links = model.links, .srus = &.{} });
    }
    return choices.len > 0;
}

fn constructMaps(ctx: *Context, mol: *WMol, head_map: *std.AutoArrayHashMapUnmanaged(u32, u32), tail_map: *std.AutoArrayHashMapUnmanaged(u32, u32)) Error!void {
    for (mol.atoms.items, 0..) |atom, i| {
        for (atom.head_frame) |v| {
            const gop = try head_map.getOrPut(ctx.a, v);
            if (gop.found_existing) return ctx.fail("SRU group present with multiple head atoms with the same index");
            gop.value_ptr.* = @intCast(i);
        }
        for (atom.tail_frame) |v| {
            const gop = try tail_map.getOrPut(ctx.a, v);
            if (gop.found_existing) return ctx.fail("SRU group present with multiple tail atoms with the same index");
            gop.value_ptr.* = @intCast(i);
        }
    }
}

fn flipHeadHead(mol: *WMol, from: u32) void {
    for (mol.atoms.items[from..]) |*atom| {
        if (!atom.head_head) continue;
        if (atom.head != none) {
            atom.tail = atom.head;
            atom.head = none;
        } else if (atom.tail != none) {
            atom.head = atom.tail;
            atom.tail = none;
        }
        if (atom.head_frame.len > 0) {
            atom.tail_frame = atom.head_frame;
            atom.head_frame = &.{};
        } else if (atom.tail_frame.len > 0) {
            atom.head_frame = atom.tail_frame;
            atom.tail_frame = &.{};
        }
    }
}

/// `connectRepeatAtomsAndRemoveExtras`: the tails of the units before
/// `from` meet the heads of the unit just added.
fn connectRepeatAtoms(ctx: *Context, mol: *WMol, from: u32) Error!void {
    const a = ctx.a;
    const n = mol.atoms.items.len;
    const doomed = try a.alloc(bool, n);
    @memset(doomed, false);
    var i: u32 = 0;
    while (i < from) : (i += 1) {
        const tail = mol.atoms.items[i].tail;
        if (tail == none) continue;
        var connected = false;
        var j: u32 = from;
        while (j < n) : (j += 1) {
            if (mol.atoms.items[j].head != tail) continue;
            connected = true;
            mol.atoms.items[j].head = none;
            for (try mol.neighbors(a, j)) |nb| {
                if (!mol.atoms.items[nb].poly) doomed[nb] = true;
            }
            try mol.addBond(a, i, j, .single);
            break;
        }
        if (!connected) return ctx.fail("no head found for tail");
        mol.atoms.items[i].tail = none;
        for (try mol.neighbors(a, i)) |nb| {
            if (!mol.atoms.items[nb].poly) doomed[nb] = true;
        }
    }
    var any = false;
    for (doomed) |d| any = any or d;
    if (any) mol.* = try mol.without(a, doomed);
}

/// `connectRepeatToFrame`.
fn connectToFrame(a: Allocator, mol: *WMol, n_orig: u32, head_map: *std.AutoArrayHashMapUnmanaged(u32, u32), tail_map: *std.AutoArrayHashMapUnmanaged(u32, u32)) Allocator.Error!void {
    var i: u32 = n_orig;
    while (i < mol.atoms.items.len) : (i += 1) {
        var atom = &mol.atoms.items[i];
        if (atom.head != none) {
            if (tail_map.get(atom.head)) |t| {
                try mol.addBond(a, i, t, .single);
                atom = &mol.atoms.items[i];
                _ = tail_map.orderedRemove(atom.head);
                atom.head = none;
            }
        }
        if (atom.tail != none) {
            if (head_map.get(atom.tail)) |h| {
                try mol.addBond(a, i, h, .single);
                atom = &mol.atoms.items[i];
                _ = head_map.orderedRemove(atom.tail);
                atom.tail = none;
            }
        }
        for (atom.head_frame) |v| try head_map.put(a, v, i);
        atom.head_frame = &.{};
        for (atom.tail_frame) |v| try tail_map.put(a, v, i);
        atom.tail_frame = &.{};
    }
}

// ---------------------------------------------------------------------------
// Link nodes

fn linkNodes(ctx: *Context, model: Model, out: *std.ArrayList(Model)) Error!bool {
    const a = ctx.a;
    if (model.links.len == 0) {
        try out.append(a, model);
        return false;
    }
    const n = model.g.atoms.items.len;
    // One fragment only.
    {
        const seen = try a.alloc(bool, n);
        @memset(seen, false);
        var stack: std.ArrayList(u32) = .empty;
        if (n > 0) {
            try stack.append(a, 0);
            seen[0] = true;
        }
        var count: usize = 0;
        while (stack.pop()) |x| {
            count += 1;
            for (try model.g.neighbors(a, x)) |y| {
                if (!seen[y]) {
                    seen[y] = true;
                    try stack.append(a, y);
                }
            }
        }
        if (count != n) return ctx.fail("LINKNODE enumeration only supported for molecules with a single fragment");
    }
    const counts = try a.alloc(usize, model.links.len);
    for (model.links, counts) |l, *c| {
        if (l.bonds.len != 2) return ctx.fail("only link nodes with 2 bonds are currently supported");
        if (l.bonds[0][0] != l.bonds[1][0]) return ctx.fail("bonds don't start at the same atom for LINKNODE");
        c.* = l.max - l.min + 1;
    }
    var tagged = try model.g.clone(a);
    for (tagged.atoms.items) |*atom| atom.tag = atom.orig + 1;

    const choices = try variations(a, counts, ctx.max);
    for (choices) |which| {
        var g = try tagged.clone(a);
        for (model.links, which) |l, w| {
            const reps = l.min + @as(u32, @intCast(w));
            try applyLink(ctx, &g, l, reps);
        }
        try out.append(a, .{ .g = g, .vars = &.{}, .links = &.{}, .srus = &.{} });
    }
    return choices.len > 0;
}

/// RDKit's reaction `[x:101]-[v:100]-[y:102]>>[*:101]-[*:100]-...-[*:102]`,
/// the atoms found by their tags; the first match.
fn applyLink(ctx: *Context, g: *WMol, l: LinkSpec, reps: u32) Error!void {
    const a = ctx.a;
    const tag_v = l.bonds[0][0] + 1;
    const tag_x = l.bonds[0][1] + 1;
    const tag_y = l.bonds[1][1] + 1;
    var found: ?[3]u32 = null;
    search: for (g.atoms.items, 0..) |ax, xi| {
        if (ax.tag != tag_x) continue;
        const x: u32 = @intCast(xi);
        for (try g.neighbors(a, x)) |v| {
            if (g.atoms.items[v].tag != tag_v) continue;
            for (try g.neighbors(a, v)) |y| {
                if (y == x or g.atoms.items[y].tag != tag_y) continue;
                found = .{ x, v, y };
                break :search;
            }
        }
    }
    const m = found orelse return ctx.fail("no products from reaction");
    const x = m[0];
    const v = m[1];
    const y = m[2];
    // The unmatched atoms hanging on v (not through x or y): each copy of
    // v gets a copy of them, as RDKit's reaction gives every product atom
    // that stands for v the reactant's neighbours.
    const n0 = g.atoms.items.len;
    const region = try a.alloc(bool, n0);
    @memset(region, false);
    var stack: std.ArrayList(u32) = .empty;
    try stack.append(a, v);
    while (stack.pop()) |cur| {
        for (try g.neighbors(a, cur)) |nb| {
            if (nb == x or nb == y or nb == v or region[nb]) continue;
            region[nb] = true;
            try stack.append(a, nb);
        }
    }
    const old_bonds = g.bonds.items.len;

    // The bonds x-v and v-y go; the chain takes their place.
    g.bonds.items[g.bondBetween(x, v).?].gone = true;
    g.bonds.items[g.bondBetween(v, y).?].gone = true;
    var prev = x;
    var k: u32 = 0;
    while (k < reps) : (k += 1) {
        var cur = v;
        if (k > 0) {
            cur = @intCast(g.atoms.items.len);
            try g.atoms.append(a, g.atoms.items[v]);
            const map = try a.alloc(u32, n0);
            @memset(map, none);
            for (0..n0) |i| {
                if (!region[i]) continue;
                map[i] = @intCast(g.atoms.items.len);
                try g.atoms.append(a, g.atoms.items[i]);
            }
            for (0..old_bonds) |bi| {
                const b = g.bonds.items[bi];
                if (b.gone) continue;
                const ma = if (b.a == v) cur else map[b.a];
                const mb = if (b.b == v) cur else map[b.b];
                if (ma == none or mb == none) continue;
                if (b.a != v and !region[b.a]) continue;
                if (b.b != v and !region[b.b]) continue;
                try g.bonds.append(a, .{ .a = ma, .b = mb, .order = b.order });
            }
        }
        try g.addBond(a, prev, cur, .single);
        prev = cur;
    }
    try g.addBond(a, prev, y, .single);
}

// ---------------------------------------------------------------------------

/// The working graph as a molecule, before perception.
fn toMol(allocator: Allocator, g: WMol) Allocator.Error!Mol {
    var m = Mol.init(allocator);
    errdefer m.deinit();
    for (g.atoms.items) |wa| _ = try m.addAtom(wa.atom);
    for (g.bonds.items) |b| {
        if (b.gone) continue;
        _ = try m.addBond(b.a, b.b, b.order);
    }
    return m;
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const root = @import("root.zig");

fn enumerateText(text: []const u8, options: Options) ![][]u8 {
    var raw = try molfile.parseRaw(testing.allocator, text, null);
    defer raw.deinit();
    var result = try enumerate(testing.allocator, &raw, options, null);
    defer result.deinit();
    const list = try testing.allocator.alloc([]u8, result.mols.len);
    var n: usize = 0;
    errdefer {
        for (list[0..n]) |s| testing.allocator.free(s);
        testing.allocator.free(list);
    }
    for (result.mols) |*m| {
        list[n] = try root.writeSmiles(testing.allocator, m, .{});
        n += 1;
    }
    return list;
}

fn freeList(list: [][]u8) void {
    for (list) |s| testing.allocator.free(s);
    testing.allocator.free(list);
}

/// The canonical form of each SMILES, sorted.
fn expectSmiles(want: []const []const u8, got: []const []u8) !void {
    try testing.expectEqual(want.len, got.len);
    const canon = try testing.allocator.alloc([]u8, want.len);
    defer freeList(canon);
    var n: usize = 0;
    errdefer for (canon[0..n]) |s| testing.allocator.free(s);
    for (want, canon) |w, *c| {
        var m = try root.parseSmiles(testing.allocator, w, .{});
        defer m.deinit();
        c.* = try root.writeSmiles(testing.allocator, &m, .{});
        n += 1;
    }
    const sorted = try testing.allocator.dupe([]u8, got);
    defer testing.allocator.free(sorted);
    const lt = struct {
        fn f(_: void, x: []u8, y: []u8) bool {
            return std.mem.order(u8, x, y) == .lt;
        }
    }.f;
    std.mem.sort([]u8, canon, {}, lt);
    std.mem.sort([]u8, sorted, {}, lt);
    for (canon, sorted) |w, g| try testing.expectEqualStrings(w, g);
}

const position_variation =
    \\
    \\  Mrv2007 06232015292D
    \\
    \\  0  0  0     0  0            999 V3000
    \\M  V30 BEGIN CTAB
    \\M  V30 COUNTS 9 8 0 0 0
    \\M  V30 BEGIN ATOM
    \\M  V30 1 C -1.7083 2.415 0 0
    \\M  V30 2 C -3.042 1.645 0 0
    \\M  V30 3 C -3.042 0.105 0 0
    \\M  V30 4 N -1.7083 -0.665 0 0
    \\M  V30 5 C -0.3747 0.105 0 0
    \\M  V30 6 C -0.3747 1.645 0 0
    \\M  V30 7 * -0.8192 1.3883 0 0
    \\M  V30 8 O -0.8192 3.6983 0 0
    \\M  V30 9 C 0.5145 4.4683 0 0
    \\M  V30 END ATOM
    \\M  V30 BEGIN BOND
    \\M  V30 1 1 1 2
    \\M  V30 2 2 2 3
    \\M  V30 3 1 3 4
    \\M  V30 4 2 4 5
    \\M  V30 5 1 5 6
    \\M  V30 6 2 1 6
    \\M  V30 7 1 7 8 ENDPTS=(3 1 5 6) ATTACH=ANY
    \\M  V30 8 1 8 9
    \\M  V30 END BOND
    \\M  V30 END CTAB
    \\M  END
    \\
;

test "position variation" {
    const list = try enumerateText(position_variation, .{});
    defer freeList(list);
    try expectSmiles(&.{ "COc1ccncc1", "COc1ccccn1", "COc1cccnc1" }, list);

    // The limit cuts the product.
    const one = try enumerateText(position_variation, .{ .max_per_operation = 2 });
    defer freeList(one);
    try testing.expectEqual(@as(usize, 2), one.len);
}

test "link node" {
    const text =
        \\one linknode
        \\  Mrv2007 06222005102D
        \\
        \\  0  0  0     0  0            999 V3000
        \\M  V30 BEGIN CTAB
        \\M  V30 COUNTS 6 6 0 0 0
        \\M  V30 BEGIN ATOM
        \\M  V30 1 C 8.25 12.1847 0 0
        \\M  V30 2 C 6.9164 12.9547 0 0
        \\M  V30 3 C 6.9164 14.4947 0 0
        \\M  V30 4 C 9.5836 14.4947 0 0
        \\M  V30 5 C 9.5836 12.9547 0 0
        \\M  V30 6 O 8.25 10.6447 0 0
        \\M  V30 END ATOM
        \\M  V30 BEGIN BOND
        \\M  V30 1 1 1 2
        \\M  V30 2 1 2 3
        \\M  V30 3 1 4 5
        \\M  V30 4 1 1 5
        \\M  V30 5 1 3 4
        \\M  V30 6 1 1 6
        \\M  V30 END BOND
        \\M  V30 LINKNODE 1 4 2 1 2 1 5
        \\M  V30 END CTAB
        \\M  END
        \\
    ;
    const list = try enumerateText(text, .{});
    defer freeList(list);
    // Every copy of the carbon keeps its hydroxyl.
    try expectSmiles(&.{ "OC1CCCC1", "OC1CCCCC1O", "OC1CCCCC(O)C1O", "OC1CCCCC(O)C(O)C1O" }, list);
}

test "repeat unit" {
    const text =
        \\
        \\  Mrv2007 06232015292D
        \\
        \\  0  0  0     0  0            999 V3000
        \\M  V30 BEGIN CTAB
        \\M  V30 COUNTS 4 3 1 0 0
        \\M  V30 BEGIN ATOM
        \\M  V30 1 O 0 0 0 0
        \\M  V30 2 C 1 0 0 0
        \\M  V30 3 C 2 0 0 0
        \\M  V30 4 N 3 0 0 0
        \\M  V30 END ATOM
        \\M  V30 BEGIN BOND
        \\M  V30 1 1 1 2
        \\M  V30 2 1 2 3
        \\M  V30 3 1 3 4
        \\M  V30 END BOND
        \\M  V30 BEGIN SGROUP
        \\M  V30 1 SRU 0 ATOMS=(2 2 3) XBONDS=(2 1 3) CONNECT=HT LABEL="1-3"
        \\M  V30 END SGROUP
        \\M  V30 END CTAB
        \\M  END
        \\
    ;
    const list = try enumerateText(text, .{});
    defer freeList(list);
    try expectSmiles(&.{ "OCCN", "OCCCCN", "OCCCCCCN" }, list);

    // No features, no molecules.
    const plain = try enumerateText(
        \\
        \\  Mrv2007 06232015292D
        \\
        \\  0  0  0     0  0            999 V3000
        \\M  V30 BEGIN CTAB
        \\M  V30 COUNTS 1 0 0 0 0
        \\M  V30 BEGIN ATOM
        \\M  V30 1 C 0 0 0 0
        \\M  V30 END ATOM
        \\M  V30 END CTAB
        \\M  END
        \\
    , .{});
    defer freeList(plain);
    try testing.expectEqual(@as(usize, 0), plain.len);
}

fn enumerateCx(text: []const u8) ![][]u8 {
    var raw = try rawFromCxsmiles(testing.allocator, text, .{});
    defer raw.deinit();
    var result = try enumerate(testing.allocator, &raw, .{}, null);
    defer result.deinit();
    const list = try testing.allocator.alloc([]u8, result.mols.len);
    var n: usize = 0;
    errdefer {
        for (list[0..n]) |s| testing.allocator.free(s);
        testing.allocator.free(list);
    }
    for (result.mols) |*m| {
        list[n] = try root.writeSmiles(testing.allocator, m, .{});
        n += 1;
    }
    return list;
}

// Cases of RDKit's `enumerator_catch.cpp` and `cxsmiles_test.cpp`.
test "CXSMILES link nodes" {
    const list = try enumerateCx("COC1=NNC(*)=C1 |LN:1:1.3|");
    defer freeList(list);
    try expectSmiles(&.{ "COC1=NNC(*)=C1", "COOC1=NNC(*)=C1", "COOOC1=NNC(*)=C1" }, list);
    const outer = try enumerateCx("OC(F)C |LN:1:1.2.0.3|");
    defer freeList(outer);
    try expectSmiles(&.{ "OC(F)C", "OC(F)C(F)C" }, outer);
}

test "CXSMILES position variation" {
    const list = try enumerateCx("CO*.C1=CC=NC=C1 |m:2:3.5.4|");
    defer freeList(list);
    try expectSmiles(&.{ "COc1ccncc1", "COc1ccccn1", "COc1cccnc1" }, list);
}

test "CXSMILES repeat units" {
    const ht = try enumerateCx("*-CO-* |$star_e;;;star_e$,Sg:n:2,1::ht|");
    defer freeList(ht);
    try expectSmiles(&.{ "**", "*CO*", "*COCO*", "*COCOCO*" }, ht);
    const counted = try enumerateCx("FCN(CC)-* |Sg:n:2,5:2-3:ht|");
    defer freeList(counted);
    try testing.expectEqual(@as(usize, 2), counted.len);
    const marked = try enumerateCx("*-CC(-*)N(-*)C-* |$star_e;;;star_e;;star_e;;star_e$,Sg:n:6,1,2,4::ht:4,2:0,6|");
    defer freeList(marked);
    try testing.expect(marked.len > 0);
}
