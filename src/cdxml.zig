//! ChemDraw XML (CDXML), after RDKit's `CDXMLParser.cpp` (Brian Kelley).
//!
//! Each `fragment` of a page (also inside groups) is one molecule. Nodes
//! (`n`) give the atom (`Element`, default carbon; `Charge`, `Isotope`,
//! `NumHydrogens`, enhanced stereo groups, position `p`), bonds (`b`) the
//! order (`1` to `4`, `1.5` aromatic, `dative`, `hydrogen`), and the wedge,
//! hash and wavy marks of `Display`, from which tetrahedral stereo is read
//! with the 2D coordinates (y is inverted, and the drawing is scaled to a
//! bond length of 1.5). Double bond geometry comes from the coordinates.
//!
//! A node of type `Nickname` or `Fragment` that holds a `fragment` (the
//! abbreviation spelled out) is replaced by it: the fragment's
//! `ExternalConnectionPoint` atoms stand for the bonds of the node, in the
//! order of its `BondOrdering` (`replaceFragments`), or, where the node has
//! no ordering, one point is joined to one other as RDKit's `molzip` does.
//! A nickname without its fragment stays a dummy atom.
//!
//! As RDKit: a fragment with a bond to an atom that is not in it, a repeated
//! atom id or a valence that cannot be sanitized is left out; a document
//! needs a `BondLength`. Reactions (`scheme`) are not read, so atom maps
//! from reaction steps are not set. Not supported, and an error: query
//! atoms and bonds (`A`, `Q`, `X`, `M`, `MH` labels, element lists, `any`
//! and either-or bond orders, topology). R groups and `*` become dummy
//! atoms (an R group with its number as atom map).

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const json = @import("json.zig");
const xml = @import("xml.zig");
const builder = @import("builder.zig");
const coord_stereo = @import("coord_stereo.zig");
const element = @import("element.zig");
const sanitize_mod = @import("sanitize.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Coord = mol_mod.Coord;
const Wedge = coord_stereo.Wedge;
const Node = xml.Node;

pub const ReadOptions = json.ReadOptions;
pub const Document = json.Document;
pub const ParseError = error{
    /// The text is not XML.
    InvalidXml,
    /// XML, but not a CDXML document RDKit would read, or one with
    /// something zchem cannot represent (queries).
    BadFormat,
} || sanitize_mod.SanitizeError;

const target_bond_length = 1.5;

const StereoMark = struct { number: i32, kind: mol_mod.StereoGroupKind };

const RawAtom = struct {
    atomic_num: u8 = 6,
    charge: i32 = 0,
    isotope: u32 = 0,
    hydrogens: ?u32 = null,
    map: u32 = 0,
    /// RDKit's `CDXML_NODE_ID` property: the label molzip joins atoms by.
    fuse: u32 = 0,
    ordering: ?[]const i32 = null,
    pos: ?[2]f64 = null,
    id: u32 = 0,
    stereo: ?StereoMark = null,
    removed: bool = false,
};

const RawBond = struct {
    begin: u32,
    end: u32,
    order: mol_mod.BondOrder,
    cdx_id: i32,
    wedge: Wedge = .none,
    removed: bool = false,
};

const Fail = error{Skip};

/// What one top-level fragment builds up, nested fragments included.
const Fragment = struct {
    arena: Allocator,
    atoms: std.ArrayList(RawAtom) = .empty,
    bonds: std.ArrayList(RawBond) = .empty,
    needs_fuse: bool = false,
    /// Atom id -> index in `atoms`.
    ids: std.AutoHashMapUnmanaged(u32, u32) = .empty,
};

const Context = struct {
    arena: Allocator,
    options: ReadOptions,
    /// Atom ids of the whole document: a repeated id skips the fragment.
    seen: std.AutoHashMapUnmanaged(u32, void) = .empty,
    unsupported: ?[]const u8 = null,
};

fn fail(options: ReadOptions, message: []const u8) ParseError {
    if (options.diagnostic) |d| d.* = .{ .message = message };
    return error.BadFormat;
}

/// C++ `stoi`: leading blanks, a sign and digits; the rest is ignored.
fn stoi(text: []const u8) ?i32 {
    var i: usize = 0;
    while (i < text.len and std.ascii.isWhitespace(text[i])) i += 1;
    const start = i;
    if (i < text.len and (text[i] == '+' or text[i] == '-')) i += 1;
    const digits_start = i;
    while (i < text.len and std.ascii.isDigit(text[i])) i += 1;
    if (i == digits_start) return null;
    return std.fmt.parseInt(i32, text[start..i], 10) catch null;
}

fn parseDouble(text: []const u8) ?f64 {
    return std.fmt.parseFloat(f64, std.mem.trim(u8, text, " \t\r\n")) catch null;
}

fn intList(arena: Allocator, text: []const u8) Allocator.Error![]const i32 {
    var out: std.ArrayList(i32) = .empty;
    var it = std.mem.tokenizeAny(u8, text, " \t\r\n");
    while (it.next()) |t| {
        const n = std.fmt.parseInt(i32, t, 10) catch break;
        try out.append(arena, n);
    }
    return out.items;
}

fn isRLabel(label: []const u8) bool {
    return label.len > 0 and label[0] == 'R';
}

fn isQueryLabel(label: []const u8) bool {
    return std.mem.eql(u8, label, "A") or std.mem.eql(u8, label, "a") or std.mem.eql(u8, label, "Q") or
        std.mem.eql(u8, label, "X") or std.mem.eql(u8, label, "M") or std.mem.eql(u8, label, "MH");
}

/// The text of the first `s` of the first `t` child of a node.
fn labelText(node: *const Node) []const u8 {
    for (node.children) |t| {
        if (!std.mem.eql(u8, t.name, "t")) continue;
        for (t.children) |s| {
            if (std.mem.eql(u8, s.name, "s")) return std.mem.trim(u8, s.text, " \t\r\n");
        }
        return "";
    }
    return "";
}

fn parseAtomNode(ctx: *Context, frag: *Fragment, node: *const Node, external_attachment: i32) (Fail || Allocator.Error)!u32 {
    var atom: RawAtom = .{};
    var atom_id: i64 = -1;
    var elemno: i64 = 6;
    var rgroup: i64 = -1;
    var sgroup: i64 = -1;
    var group_kind: mol_mod.StereoGroupKind = .absolute;
    var nodetype: []const u8 = "";
    var generic_nickname: []const u8 = "";
    var query_label: []const u8 = "";
    var atommap: u32 = 0;
    var element_list = false;
    var listed: ?i32 = null;

    for (node.attributes) |attr| {
        const name = attr.name;
        const value = attr.value;
        if (std.mem.eql(u8, name, "id")) {
            const n = stoi(value) orelse return error.Skip;
            atom_id = n;
            if (n >= 0 and ctx.seen.contains(@intCast(n))) return error.Skip;
        } else if (std.mem.eql(u8, name, "Element")) {
            elemno = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "NumHydrogens")) {
            const n = stoi(value) orelse return error.Skip;
            atom.hydrogens = @intCast(@max(n, 0));
        } else if (std.mem.eql(u8, name, "Charge")) {
            atom.charge = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "Isotope")) {
            atom.isotope = @intCast(@max(stoi(value) orelse return error.Skip, 0));
        } else if (std.mem.eql(u8, name, "NodeType")) {
            nodetype = value;
            if (std.mem.eql(u8, value, "Nickname") or std.mem.eql(u8, value, "Fragment")) {
                elemno = 0;
                atommap = @intCast(@max(atom_id, 0));
            } else if (std.mem.eql(u8, value, "ExternalConnectionPoint")) {
                if (external_attachment <= 0) return error.Skip;
                elemno = 0;
                atommap = @intCast(external_attachment);
            } else if (std.mem.eql(u8, value, "GenericNickname")) {
                const s = labelText(node);
                if (s.len > 0) {
                    if (isRLabel(s)) {
                        if (s.len > 1) rgroup = stoi(s[1..]) orelse return error.Skip;
                        elemno = 0;
                        query_label = if (generic_nickname.len == 0) "R" else generic_nickname;
                    } else if (isQueryLabel(s)) {
                        query_label = s;
                        elemno = 0;
                    } else if (std.mem.eql(u8, s, "*")) {
                        query_label = s;
                        elemno = 0;
                    }
                }
            } else if (std.mem.eql(u8, value, "ElementList")) {
                element_list = true;
            }
        } else if (std.mem.eql(u8, name, "GenericNickname")) {
            generic_nickname = value;
        } else if (std.mem.eql(u8, name, "ElementList")) {
            const text = if (std.mem.startsWith(u8, value, "NOT ")) value[4..] else value;
            const list = try intList(ctx.arena, text);
            if (list.len > 0) listed = list[0];
        } else if (std.mem.eql(u8, name, "BondOrdering")) {
            atom.ordering = try intList(ctx.arena, value);
        } else if (std.mem.eql(u8, name, "p")) {
            var coords: [3]f64 = undefined;
            var n: usize = 0;
            var it = std.mem.tokenizeAny(u8, value, " \t\r\n");
            while (it.next()) |t| {
                coords[@min(n, 2)] = parseDouble(t) orelse break;
                n += 1;
            }
            if (n == 2) atom.pos = .{ coords[0], coords[1] };
        } else if (std.mem.eql(u8, name, "EnhancedStereoGroupNum")) {
            sgroup = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "EnhancedStereoType")) {
            if (std.mem.eql(u8, value, "And")) {
                group_kind = .@"and";
            } else if (std.mem.eql(u8, value, "Or")) {
                group_kind = .@"or";
            } else if (std.mem.eql(u8, value, "Absolute")) {
                group_kind = .absolute;
            }
        }
    }
    if (atom_id < 0) {
        ctx.unsupported = "an atom without an id";
        return error.Skip;
    }
    if (std.mem.eql(u8, nodetype, "GenericNickname") and query_label.len == 0 and generic_nickname.len > 0) {
        if (isRLabel(generic_nickname)) {
            if (generic_nickname.len > 1) rgroup = stoi(generic_nickname[1..]) orelse return error.Skip;
            query_label = generic_nickname;
            elemno = 0;
        } else if (isQueryLabel(generic_nickname) or std.mem.eql(u8, generic_nickname, "*")) {
            query_label = generic_nickname;
            elemno = 0;
        }
    }
    // Query atoms are read as what they stand for in a graph: a dummy atom,
    // or the first element of the list.
    if (element_list and listed != null) elemno = listed.?;
    if (query_label.len > 0 and isQueryLabel(query_label)) elemno = 0;
    if (elemno < 0 or elemno > element.max_atomic_num) return error.Skip;
    // An atom with a text label takes its hydrogens from its valence, as in
    // RDKit's ChemDraw reader (the plain XML reader always takes the count);
    // hydrogen atoms keep theirs.
    if (node.child("t") != null and elemno != 1) atom.hydrogens = null;
    atom.atomic_num = @intCast(elemno);
    atom.id = @intCast(atom_id);
    if (rgroup >= 0) atom.map = @intCast(rgroup);
    atom.fuse = atommap;
    if (sgroup != -1) atom.stereo = .{ .number = @intCast(sgroup), .kind = group_kind };

    const index: u32 = @intCast(frag.atoms.items.len);
    try frag.atoms.append(ctx.arena, atom);
    try frag.ids.put(ctx.arena, atom.id, index);
    try ctx.seen.put(ctx.arena, atom.id, {});
    if (std.mem.eql(u8, nodetype, "Nickname") or std.mem.eql(u8, nodetype, "Fragment")) {
        for (node.children) |*child| {
            if (!std.mem.eql(u8, child.name, "fragment")) continue;
            try parseFragment(ctx, frag, child, @intCast(atom_id));
            frag.needs_fuse = true;
        }
    }
    return index;
}

const BondRow = struct { id: i32, start: i32, end: i32, order: mol_mod.BondOrder, display: []const u8 };

fn parseBondNode(ctx: *Context, node: *const Node) (Fail || Allocator.Error)!BondRow {
    var bond_id: i32 = -1;
    var start: i32 = -1;
    var end: i32 = -1;
    var order: mol_mod.BondOrder = .single;
    var display: []const u8 = "";
    for (node.attributes) |attr| {
        const name = attr.name;
        const value = attr.value;
        if (std.mem.eql(u8, name, "id")) {
            bond_id = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "B")) {
            start = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "E")) {
            end = stoi(value) orelse return error.Skip;
        } else if (std.mem.eql(u8, name, "Order")) {
            var tokens = std.mem.tokenizeAny(u8, value, " \t\r\n");
            const first = tokens.next() orelse return error.Skip;
            const has_more = tokens.next() != null;
            if (has_more or std.mem.eql(u8, value, "any")) {
                ctx.unsupported = "query bonds are not supported";
                return error.Skip;
            }
            if (std.mem.eql(u8, value, "1.5")) {
                order = .aromatic;
            } else if (std.mem.eql(u8, value, "dative")) {
                order = .dative;
            } else if (std.mem.eql(u8, value, "hydrogen") or std.mem.eql(u8, value, "Hydrogen")) {
                order = .zero;
            } else switch (stoi(first) orelse 1) {
                // Text that is no number is a single bond, as in RDKit's
                // ChemDraw reader (the plain XML reader drops the fragment).
                1 => order = .single,
                2 => order = .double,
                3 => order = .triple,
                4 => order = .quadruple,
                else => return error.Skip,
            }
        } else if (std.mem.eql(u8, name, "Topology")) {
            if (std.mem.eql(u8, value, "Ring") or std.mem.eql(u8, value, "Chain")) {
                ctx.unsupported = "query bonds are not supported";
                return error.Skip;
            } else if (!std.mem.eql(u8, value, "RingOrChain") and !std.mem.eql(u8, value, "Unspecified")) return error.Skip;
        } else if (std.mem.eql(u8, name, "Display")) {
            display = value;
        }
    }
    return .{ .id = bond_id, .start = start, .end = end, .order = order, .display = display };
}

fn parseFragment(ctx: *Context, frag: *Fragment, node: *const Node, external_attachment: i32) (Fail || Allocator.Error)!void {
    var rows: std.ArrayList(BondRow) = .empty;
    for (node.children) |*child| {
        if (std.mem.eql(u8, child.name, "n")) {
            _ = try parseAtomNode(ctx, frag, child, external_attachment);
        } else if (std.mem.eql(u8, child.name, "b")) {
            const b = try parseBondNode(ctx, child);
            // Both atoms have to be known by now.
            const s = frag.ids.get(@intCast(@max(b.start, 0)));
            const e = frag.ids.get(@intCast(@max(b.end, 0)));
            if (b.start < 0 or b.end < 0 or s == null or e == null or s.? == e.?) return error.Skip;
            try rows.append(ctx.arena, b);
        }
    }
    for (rows.items) |b| {
        var begin = frag.ids.get(@intCast(b.start)).?;
        var end = frag.ids.get(@intCast(b.end)).?;
        var display = b.display;
        if (std.mem.eql(u8, display, "WedgeEnd")) {
            std.mem.swap(u32, &begin, &end);
            display = "WedgeBegin";
        } else if (std.mem.eql(u8, display, "WedgedHashEnd")) {
            std.mem.swap(u32, &begin, &end);
            display = "WedgedHashBegin";
        }
        var wedge: Wedge = .none;
        if (std.mem.eql(u8, display, "WedgeBegin")) {
            wedge = .up;
        } else if (std.mem.eql(u8, display, "WedgedHashBegin")) {
            wedge = .down;
        } else if (std.mem.eql(u8, display, "Wavy") and (b.order == .single or b.order == .double)) {
            wedge = .either;
        }
        try frag.bonds.append(ctx.arena, .{ .begin = begin, .end = end, .order = b.order, .cdx_id = b.id, .wedge = wedge });
    }
}

// ---------------------------------------------------------------------------
// Fusing nicknames: `replaceFragments` and `molzip`.

fn bondsOf(frag: *const Fragment, atom: u32, out: *std.ArrayList(u32), arena: Allocator) Allocator.Error!void {
    out.clearRetainingCapacity();
    for (frag.bonds.items, 0..) |b, i| {
        if (b.removed) continue;
        if (b.begin == atom or b.end == atom) try out.append(arena, @intCast(i));
    }
}

fn removeAtom(frag: *Fragment, atom: u32) void {
    frag.atoms.items[atom].removed = true;
    for (frag.bonds.items) |*b| {
        if (b.begin == atom or b.end == atom) b.removed = true;
    }
}

/// `replaceFragments`; false when RDKit gives the fragment up.
fn replaceFragments(ctx: *Context, frag: *Fragment) Allocator.Error!bool {
    // Labels in ascending order, as RDKit's std::map.
    var labels: std.ArrayList(u32) = .empty;
    for (frag.atoms.items) |a| {
        if (a.fuse == 0) continue;
        if (std.mem.indexOfScalar(u32, labels.items, a.fuse) == null) try labels.append(ctx.arena, a.fuse);
    }
    std.mem.sort(u32, labels.items, {}, std.sort.asc(u32));
    var to_remove: std.ArrayList(u32) = .empty;
    var ok = true;
    var bond_list: std.ArrayList(u32) = .empty;
    var xbond_list: std.ArrayList(u32) = .empty;
    for (labels.items) |label| {
        var replacement: ?u32 = null;
        var fragment_atoms: std.ArrayList(u32) = .empty;
        for (frag.atoms.items, 0..) |a, i| {
            if (a.fuse != label) continue;
            if (a.ordering != null) {
                replacement = @intCast(i);
            } else {
                try fragment_atoms.append(ctx.arena, @intCast(i));
            }
        }
        const rep = replacement orelse continue;
        const ordering = frag.atoms.items[rep].ordering.?;
        try bondsOf(frag, rep, &bond_list, ctx.arena);
        const original = try ctx.arena.dupe(u32, bond_list.items);
        for (original) |bi| {
            const bond = frag.bonds.items[bi];
            const pos = std.mem.indexOfScalar(i32, ordering, bond.cdx_id) orelse {
                ok = false;
                break;
            };
            if (pos >= fragment_atoms.items.len) {
                ok = false;
                break;
            }
            const xatom = fragment_atoms.items[pos];
            try bondsOf(frag, xatom, &xbond_list, ctx.arena);
            const xbonds = try ctx.arena.dupe(u32, xbond_list.items);
            for (xbonds) |xi| {
                const xb = frag.bonds.items[xi];
                const inner = if (xb.begin == xatom) xb.end else xb.begin;
                if (bond.begin == rep) {
                    try frag.bonds.append(ctx.arena, .{ .begin = inner, .end = bond.end, .order = bond.order, .cdx_id = -1 });
                } else {
                    try frag.bonds.append(ctx.arena, .{ .begin = bond.begin, .end = inner, .order = bond.order, .cdx_id = -1 });
                }
            }
        }
        if (!ok) break;
        try to_remove.append(ctx.arena, rep);
        try to_remove.appendSlice(ctx.arena, fragment_atoms.items);
    }
    // The batch is committed even when a replacement failed, but the
    // fragment is given up anyway.
    for (to_remove.items) |a| removeAtom(frag, a);
    return ok;
}

fn bondBetween(frag: *const Fragment, a: u32, b: u32) ?u32 {
    for (frag.bonds.items, 0..) |bond, i| {
        if (bond.removed) continue;
        if ((bond.begin == a and bond.end == b) or (bond.begin == b and bond.end == a)) return @intCast(i);
    }
    return null;
}

/// `molzip` on the node label: atoms with the same label are removed and
/// their neighbours bonded. false for the cases RDKit raises on.
fn molzip(ctx: *Context, frag: *Fragment) Allocator.Error!bool {
    const Mapping = struct { label: u32, a: ?u32 = null, a_dummy: u32, b: ?u32 = null, b_dummy: ?u32 = null };
    var mappings: std.ArrayList(Mapping) = .empty;
    var bond_list: std.ArrayList(u32) = .empty;
    for (frag.atoms.items, 0..) |atom, i| {
        if (atom.removed or atom.fuse == 0) continue;
        try bondsOf(frag, @intCast(i), &bond_list, ctx.arena);
        const attached: ?u32 = if (bond_list.items.len == 1) blk: {
            const b = frag.bonds.items[bond_list.items[0]];
            break :blk if (b.begin == i) b.end else b.begin;
        } else null;
        if (attached) |o| {
            if (frag.atoms.items[o].fuse != 0) return false; // linker bonds: not supported
        }
        var existing: ?*Mapping = null;
        for (mappings.items) |*m| {
            if (m.label == atom.fuse) existing = m;
        }
        if (existing) |m| {
            if (m.a == null or m.b_dummy != null) return false;
            m.b = attached;
            m.b_dummy = @intCast(i);
        } else {
            try mappings.append(ctx.arena, .{ .label = atom.fuse, .a = attached, .a_dummy = @intCast(i) });
        }
    }
    std.mem.sort(Mapping, mappings.items, {}, struct {
        fn less(_: void, x: Mapping, y: Mapping) bool {
            return x.label < y.label;
        }
    }.less);

    var used: std.ArrayList(u32) = .empty;
    for (mappings.items) |m| {
        const a = m.a orelse continue;
        const b = m.b orelse continue;
        const b_dummy = m.b_dummy orelse continue;
        if (bondBetween(frag, a, b) != null) return false;
        const bond_a = frag.bonds.items[bondBetween(frag, a, m.a_dummy) orelse return false];
        const bond_b = frag.bonds.items[bondBetween(frag, b, b_dummy) orelse return false];
        const a_is_start = bond_a.begin == a;
        const b_is_start = bond_b.begin == b;
        var dir_a: Wedge = bond_a.wedge;
        var dir_b: Wedge = bond_b.wedge;
        if (dir_a != .none and dir_b != .none) {
            if (!(dir_a == dir_b and a_is_start != b_is_start)) {
                dir_a = .none;
                dir_b = .none;
            } else dir_b = .none;
        }
        var start = a;
        var end = b;
        var dir: Wedge = .none;
        if (dir_a != .none) {
            if (!a_is_start) {
                start = b;
                end = a;
            }
            dir = dir_a;
        } else if (dir_b != .none) {
            if (b_is_start) {
                start = b;
                end = a;
            }
            dir = dir_b;
        }
        const order: mol_mod.BondOrder = if (bond_a.order != .single) bond_a.order else if (bond_b.order != .single) bond_b.order else .single;
        try frag.bonds.append(ctx.arena, .{ .begin = start, .end = end, .order = order, .cdx_id = -1, .wedge = dir });
        try used.append(ctx.arena, m.a_dummy);
        try used.append(ctx.arena, b_dummy);
    }
    for (used.items) |a| removeAtom(frag, a);
    return true;
}

// ---------------------------------------------------------------------------

/// The molecule of a finished fragment, or null when it is left out.
fn buildMolecule(allocator: Allocator, ctx: *Context, frag: *Fragment, bond_length: f64) (Allocator.Error || error{BadFormat})!?Mol {
    const arena = ctx.arena;
    const map = try arena.alloc(u32, frag.atoms.items.len);
    var kept: u32 = 0;
    for (frag.atoms.items, 0..) |a, i| {
        map[i] = if (a.removed) mol_mod.removed_atom else kept;
        if (!a.removed) kept += 1;
    }
    var m = Mol.init(allocator);
    errdefer m.deinit();
    const coords = try arena.alloc(Coord, kept);
    const scale: f64 = if (bond_length > 0) target_bond_length / bond_length else 1;
    var any_atoms = false;
    for (frag.atoms.items) |a| {
        if (a.removed) continue;
        any_atoms = true;
        var atom: mol_mod.Atom = .{ .atomic_num = a.atomic_num };
        atom.formal_charge = @intCast(std.math.clamp(a.charge, -127, 127));
        atom.isotope = @intCast(@min(a.isotope, std.math.maxInt(u16)));
        if (a.hydrogens) |h| {
            atom.explicit_hs = @intCast(@min(h, 255));
            atom.no_implicit = true;
        }
        atom.atom_map = a.map;
        const idx = try m.addAtom(atom);
        coords[idx] = if (a.pos) |p| .{ p[0] * scale, -p[1] * scale, 0 } else .{ 0, 0, 0 };
    }
    var wedges: std.ArrayList(Wedge) = .empty;
    for (frag.bonds.items) |b| {
        if (b.removed) continue;
        const begin = map[b.begin];
        const end = map[b.end];
        if (begin == end or m.bondBetween(begin, end) != null) return null;
        _ = try m.addBond(begin, end, b.order);
        if (b.order == .aromatic) {
            m.atoms.items[begin].is_aromatic = true;
            m.atoms.items[end].is_aromatic = true;
        }
        try wedges.append(arena, b.wedge);
    }

    // Enhanced stereo groups, by number and kind.
    const Key = struct { kind: mol_mod.StereoGroupKind, number: i32 };
    var keys: std.ArrayList(Key) = .empty;
    var members: std.ArrayList(std.ArrayList(AtomIdx)) = .empty;
    for (frag.atoms.items, 0..) |a, i| {
        if (a.removed) continue;
        const mark = a.stereo orelse continue;
        var found: ?usize = null;
        for (keys.items, 0..) |k, j| {
            if (k.kind == mark.kind and k.number == mark.number) found = j;
        }
        if (found == null) {
            try keys.append(arena, .{ .kind = mark.kind, .number = mark.number });
            try members.append(arena, .empty);
            found = keys.items.len - 1;
        }
        try members.items[found.?].append(arena, map[i]);
    }
    for (keys.items, members.items) |k, ms| {
        const id: u32 = if (k.kind != .absolute and k.number > 0) @intCast(k.number) else 0;
        try m.addStereoGroup(k.kind, id, ms.items);
    }

    if (any_atoms) try m.setCoords(coords, false);
    if (ctx.options.sanitize) {
        builder.perceive(allocator, &m, .{ .wedges = wedges.items }) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            // RDKit leaves the fragment out.
            else => {
                m.deinit();
                return null;
            },
        };
    }
    return m;
}

fn visit(allocator: Allocator, ctx: *Context, node: *const Node, bond_length: f64, mols: *std.ArrayList(Mol)) (Allocator.Error || error{BadFormat})!void {
    for (node.children) |*child| {
        if (std.mem.eql(u8, child.name, "fragment")) {
            var frag: Fragment = .{ .arena = ctx.arena };
            ctx.unsupported = null;
            parseFragment(ctx, &frag, child, -1) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.Skip => {
                    if (ctx.unsupported != null) return error.BadFormat;
                    continue;
                },
            };
            if (frag.needs_fuse) {
                if (!try replaceFragments(ctx, &frag)) continue;
                if (!try molzip(ctx, &frag)) continue;
            }
            if (try buildMolecule(allocator, ctx, &frag, bond_length)) |m| try mols.append(allocator, m);
        } else if (std.mem.eql(u8, child.name, "scheme")) {
            // Reactions are not read.
        } else {
            try visit(allocator, ctx, child, bond_length, mols);
        }
    }
}

/// Reads the molecules of a CDXML document, in document order.
pub fn parse(allocator: Allocator, text: []const u8, options: ReadOptions) (ParseError || Allocator.Error)!Document {
    var doc = xml.parse(allocator, text) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.InvalidXml => return error.InvalidXml,
    };
    defer doc.deinit();

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    var ctx: Context = .{ .arena = arena_state.allocator(), .options = options };

    var mols: std.ArrayList(Mol) = .empty;
    errdefer {
        for (mols.items) |*m| m.deinit();
        mols.deinit(allocator);
    }
    if (std.mem.eql(u8, doc.root.name, "CDXML")) {
        const bond_length = parseDouble(doc.root.attr("BondLength") orelse return fail(options, "a CDXML document needs a BondLength")) orelse
            return fail(options, "BondLength is not a number");
        for (doc.root.children) |*page| {
            if (!std.mem.eql(u8, page.name, "page")) continue;
            visit(allocator, &ctx, page, bond_length, &mols) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.BadFormat => return fail(options, ctx.unsupported orelse "unreadable CDXML"),
            };
        }
    }

    const entries = try allocator.alloc(json.Entry, mols.items.len);
    errdefer allocator.free(entries);
    for (mols.items, entries) |m, *e| e.* = .{ .mol = m };
    mols.deinit(allocator);
    return .{ .allocator = allocator, .entries = entries };
}

const testing = std.testing;
const smiles_writer = @import("smiles_writer.zig");

fn expectMolecules(text: []const u8, expected: []const []const u8) !void {
    var doc = try parse(testing.allocator, text, .{});
    defer doc.deinit();
    try testing.expectEqual(expected.len, doc.entries.len);
    for (doc.entries, expected) |*e, want| {
        const s = try smiles_writer.write(testing.allocator, &e.mol, .{});
        defer testing.allocator.free(s);
        try testing.expectEqualStrings(want, s);
    }
}

test "a fragment with a wedge" {
    try expectMolecules(
        \\<?xml version="1.0"?><CDXML BondLength="14.4"><page>
        \\<fragment id="1">
        \\<n id="2" p="100 100"/><n id="3" p="114 108" Element="7"/>
        \\<n id="4" p="114 92" Element="8" Charge="-1"/><n id="5" p="128 100" Element="8"/>
        \\<b id="6" B="2" E="3"/><b id="7" B="2" E="4" Display="WedgeBegin"/><b id="8" B="2" E="5" Order="2"/>
        \\</fragment></page></CDXML>
    , &.{"NC([O-])=O"});
}

test "a nickname is replaced by its fragment" {
    // C-X with X = O-CH3 (nickname OMe).
    try expectMolecules(
        \\<CDXML BondLength="14.4"><page>
        \\<fragment id="1">
        \\<n id="2" p="0 0"/><n id="3" p="10 0" NodeType="Nickname" BondOrdering="5">
        \\<fragment id="10"><n id="11" NodeType="ExternalConnectionPoint" p="0 0"/><n id="12" Element="8" p="1 0"/><n id="13" p="2 0"/>
        \\<b id="14" B="11" E="12"/><b id="15" B="12" E="13"/></fragment></n>
        \\<b id="5" B="2" E="3"/>
        \\</fragment></page></CDXML>
    , &.{"COC"});
}

test "errors" {
    try testing.expectError(error.InvalidXml, parse(testing.allocator, "<CDXML>", .{}));
    try testing.expectError(error.BadFormat, parse(testing.allocator, "<CDXML><page/></CDXML>", .{}));
    var doc = try parse(testing.allocator, "<other/>", .{});
    defer doc.deinit();
    try testing.expectEqual(@as(usize, 0), doc.entries.len);
}
