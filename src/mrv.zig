//! Marvin documents (MRV, ChemAxon's dialect of CML), after RDKit's
//! `MarvinParser.cpp` and `MarvinWriter.cpp` (Tad Hurst, Greg Landrum),
//! for molecules.
//!
//! Reading takes the first `MChemicalStruct` of the first `MDocument`, as
//! RDKit does. Atoms come in two forms: one `<atom>` element each, or lists
//! in the attributes of `atomArray` (`atomID`, `elementType`, `x2`, `y2`,
//! `formalCharge`, `isotope`, `radical`, `hydrogenCount`, `mrvValence`,
//! `mrvMap`, `mrvStereoGroup`). Bonds are `<bond>` elements (`atomRefs2`,
//! `order` 1, 2, 3 or A, `convention` for dative bonds, `bondStereo` W or H
//! or an MDL convention); the attribute-list form of `bondArray`
//! (`atomRef1`, `atomRef2`, `order`) is read too, which RDKit does not do.
//! Tetrahedral centres come from the wedges of 2D coordinates or from 3D
//! coordinates, double bonds from the coordinates; `cisTrans` is not read, as
//! in RDKit. A molecule with both 2D and 3D coordinates keeps one set: the 2D
//! one when it has wedges, else the 3D one. Hydrogens are folded into counts
//! as `mrvValence` says. Not read: reactions, S-groups (the nested
//! `molecule` elements), query atoms and bonds (they fail), `rgroupRef`
//! atoms become dummy atoms with the number as isotope, as in RDKit.
//!
//! Writing gives one `<atom>` per atom with 2D or 3D coordinates, kekulized
//! bonds, wedges chosen as the Molfile writer does, radicals, isotopes,
//! atom maps, stereo groups and, where the hydrogen count cannot follow from
//! the bonds, `mrvValence`. A molecule without coordinates is drawn first.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Io = std.Io;
const mol_mod = @import("mol.zig");
const json = @import("json.zig");
const xml = @import("xml.zig");
const builder = @import("builder.zig");
const coord_stereo = @import("coord_stereo.zig");
const atrop = @import("atrop.zig");
const depict = @import("depict.zig");
const element = @import("element.zig");
const kekulize = @import("kekulize.zig");
const molfile = @import("molfile.zig");
const sanitize_mod = @import("sanitize.zig");
const valence = @import("valence.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Coord = mol_mod.Coord;
const Wedge = coord_stereo.Wedge;

pub const ReadOptions = json.ReadOptions;
pub const Document = json.Document;
pub const ParseError = error{
    /// The text is not XML.
    InvalidXml,
    /// XML, but not a molecule RDKit would read.
    BadFormat,
} || sanitize_mod.SanitizeError;

pub const WriteError = error{
    /// A bond order Marvin has no word for.
    UnsupportedBondOrder,
} || Allocator.Error || Io.Writer.Error;

pub const WriteOptions = struct {
    /// Draw a molecule that has no coordinates (2D, with wedges for its
    /// stereocentres). Without it the molecule is written without positions
    /// and without stereo.
    generate_coords: bool = true,
};

const radical_names = [_]struct { []const u8, u8 }{
    .{ "monovalent", 1 },
    .{ "divalent", 2 },
    .{ "divalent1", 2 },
    .{ "divalent3", 2 },
    .{ "trivalent", 3 },
    .{ "trivalent2", 3 },
    .{ "trivalent4", 3 },
    .{ "4", 4 },
};

const Atom = struct {
    id: []const u8 = "",
    element: []const u8 = "",
    xy: ?[2]f64 = null,
    xyz: ?Coord = null,
    charge: i32 = 0,
    radical: []const u8 = "",
    isotope: u32 = 0,
    valence: i32 = -1,
    hydrogens: i32 = -1,
    rgroup: i32 = -1,
    stereo_group: []const u8 = "",
    map: u32 = 0,
};

const Kind = enum { single, double, triple, aromatic, dative, hydrogen };

const Bond = struct {
    begin: []const u8,
    end: []const u8,
    kind: Kind,
    wedge: Wedge = .none,
};

fn fail(options: ReadOptions, message: []const u8) ParseError {
    if (options.diagnostic) |d| d.* = .{ .message = message };
    return error.BadFormat;
}

/// `getCleanNumber`: the whole text is the number, no blanks.
fn number(comptime T: type, text: []const u8) ?T {
    if (text.len == 0 or !std.mem.eql(u8, std.mem.trim(u8, text, " \t\r\n"), text)) return null;
    return switch (@typeInfo(T)) {
        .int => std.fmt.parseInt(T, text, 10) catch null,
        else => std.fmt.parseFloat(T, text) catch null,
    };
}

fn sameIgnoreCase(a: []const u8, b: []const u8) bool {
    return std.ascii.eqlIgnoreCase(a, b);
}

/// The list attribute `name` of an element, split at blanks.
fn list(node: *const xml.Node, name: []const u8) ?std.mem.TokenIterator(u8, .any) {
    const value = node.attr(name) orelse return null;
    if (value.len == 0) return null;
    return std.mem.tokenizeAny(u8, value, " \t\r\n");
}

fn attrOr(node: *const xml.Node, name: []const u8) []const u8 {
    return node.attr(name) orelse "";
}

fn nth(node: *const xml.Node, name: []const u8, index: usize) ?[]const u8 {
    var it = list(node, name) orelse return null;
    var k: usize = 0;
    while (it.next()) |t| : (k += 1) {
        if (k == index) return t;
    }
    return null;
}

fn parseAtomLong(options: ReadOptions, node: *const xml.Node) ParseError!Atom {
    var a: Atom = .{};
    a.id = node.attr("id") orelse "";
    a.element = node.attr("elementType") orelse "";
    if (a.id.len == 0 or a.element.len == 0) return fail(options, "Expected id, elementType for an atom definition in MRV file");
    const x2 = node.attr("x2") orelse "";
    const y2 = node.attr("y2") orelse "";
    if (x2.len > 0 and y2.len > 0) {
        a.xy = .{
            number(f64, x2) orelse return fail(options, "The values x2 and y2 must be large floats in MRV file"),
            number(f64, y2) orelse return fail(options, "The values x2 and y2 must be large floats in MRV file"),
        };
    }
    const x3 = node.attr("x3") orelse "";
    const y3 = node.attr("y3") orelse "";
    const z3 = node.attr("z3") orelse "";
    if (x3.len > 0 and y3.len > 0 and z3.len > 0) {
        const bad = "The values x3, y3, and z3 must be large floats in MRV file";
        a.xyz = .{
            number(f64, x3) orelse return fail(options, bad),
            number(f64, y3) orelse return fail(options, bad),
            number(f64, z3) orelse return fail(options, bad),
        };
    }
    if (node.attr("formalCharge")) |t| {
        if (t.len > 0) a.charge = number(i32, t) orelse return fail(options, "The value for formalCharge must be an integer in MRV file");
    }
    a.radical = node.attr("radical") orelse "";
    if (a.radical.len > 0 and radicalElectrons(a.radical) == null) return fail(options, "Unknown radical in MRV file");
    if (node.attr("isotope")) |t| {
        if (t.len > 0) {
            const n = number(i32, t) orelse return fail(options, "The value for isotope must be a positive number in MRV file");
            if (n <= 0) return fail(options, "The value for isotope must be a positive number in MRV file");
            a.isotope = @intCast(n);
        }
    }
    if (node.attr("mrvValence")) |t| {
        if (t.len > 0) {
            a.valence = number(i32, t) orelse -1;
            if (a.valence < 0) return fail(options, "The value for mrvValence must be a positive number in MRV file");
        }
    }
    if (node.attr("hydrogenCount")) |t| {
        if (t.len > 0) {
            a.hydrogens = number(i32, t) orelse -1;
            if (a.hydrogens < 0) return fail(options, "The value for hydrogenCount must be a non-negative number in MRV file");
        }
    }
    if (node.attr("rgroupRef")) |t| a.rgroup = number(i32, t) orelse -1;
    a.stereo_group = node.attr("mrvStereoGroup") orelse "";
    if (std.mem.eql(u8, a.stereo_group, "0")) a.stereo_group = "";
    if (node.attr("mrvMap")) |t| {
        if (t.len > 0) {
            const n = number(i32, t) orelse return fail(options, "The value for mrvMap must be an integer in MRV file");
            if (n <= 0) return fail(options, "The value for mrvMap must be a positive integer in MRV file");
            a.map = @intCast(n);
        }
    }
    return a;
}

fn radicalElectrons(name: []const u8) ?u8 {
    for (radical_names) |r| {
        if (std.mem.eql(u8, r[0], name)) return r[1];
    }
    return null;
}

fn parseAtomShort(options: ReadOptions, node: *const xml.Node, ids: []const []const u8, index: usize) ParseError!Atom {
    var a: Atom = .{};
    a.id = ids[index];
    a.element = nth(node, "elementType", index) orelse "";
    if (a.element.len == 0) return fail(options, "There must be an element type for each atom id");
    if (nth(node, "x2", index)) |x| {
        if (nth(node, "y2", index)) |y| {
            const bad = "The values x2 and y2 must be large floats in MRV file";
            a.xy = .{ number(f64, x) orelse return fail(options, bad), number(f64, y) orelse return fail(options, bad) };
        }
    }
    if (nth(node, "formalCharge", index)) |t| a.charge = number(i32, t) orelse return fail(options, "The value for formalCharge must be an integer in MRV file");
    if (nth(node, "isotope", index)) |t| {
        const n = number(i32, t) orelse return fail(options, "The value for isotope must be an integer in MRV file");
        a.isotope = if (n > 0) @intCast(n) else 0;
    }
    if (nth(node, "mrvValence", index)) |t| {
        if (!std.mem.eql(u8, t, "-")) a.valence = number(i32, t) orelse return fail(options, "The value for mrvValence must be an integer in MRV file");
    }
    if (nth(node, "hydrogenCount", index)) |t| {
        if (!std.mem.eql(u8, t, "-")) a.hydrogens = number(i32, t) orelse return fail(options, "The value for hydrogenCount must be an integer in MRV file");
    }
    if (nth(node, "radical", index)) |t| {
        if (!std.mem.eql(u8, t, "0")) {
            if (radicalElectrons(t) == null) return fail(options, "Unknown radical in MRV file");
            a.radical = t;
        }
    }
    if (nth(node, "rgroupRef", index)) |t| a.rgroup = number(i32, t) orelse return fail(options, "rgroupRef value must be an integer in MRV file");
    if (nth(node, "mrvStereoGroup", index)) |t| {
        if (!std.mem.eql(u8, t, "0")) a.stereo_group = t;
    }
    if (nth(node, "mrvMap", index)) |t| {
        const n = number(i32, t) orelse return fail(options, "The value for mrvMap must be a non-negative integer in MRV file");
        if (n < 0) return fail(options, "The value for mrvMap must be a non-negative integer in MRV file");
        a.map = @intCast(n);
    }
    return a;
}

fn parseKind(options: ReadOptions, order: []const u8, query: []const u8, convention: []const u8) ParseError!Kind {
    if (query.len > 0) return fail(options, "query bonds are not supported");
    if (convention.len > 0) {
        if (sameIgnoreCase(convention, "cxn:coord")) return .dative;
        if (sameIgnoreCase(convention, "cxn:hydrogen")) return .hydrogen;
        return fail(options, "unrecognized convention in MRV file");
    }
    if (std.mem.eql(u8, order, "1")) return .single;
    if (std.mem.eql(u8, order, "2")) return .double;
    if (std.mem.eql(u8, order, "3")) return .triple;
    if (std.mem.eql(u8, order, "A") or std.mem.eql(u8, order, "a")) return .aromatic;
    if (order.len == 0) return fail(options, "bond must have one of: order, queryType, or convention in MRV File");
    return fail(options, "unrecognized bond type in MRV File");
}

fn parseBondElement(options: ReadOptions, node: *const xml.Node, atoms: []const Atom) ParseError!Bond {
    if (attrOr(node, "id").len == 0) return fail(options, "Expected id for an bond definition in MRV file");
    const refs = node.attr("atomRefs2") orelse "";
    var it = std.mem.tokenizeAny(u8, refs, " \t\r\n");
    const first = it.next() orelse return fail(options, "atomRefs2 must contain two atom refs that must appear in the atoms array in MRV file");
    const second = it.next() orelse return fail(options, "atomRefs2 must contain two atom refs that must appear in the atoms array in MRV file");
    if (it.next() != null or indexOfId(atoms, first) == null or indexOfId(atoms, second) == null) {
        return fail(options, "atomRefs2 must contain two atom refs that must appear in the atoms array in MRV file");
    }
    const order = node.attr("order") orelse "";
    if (order.len > 0 and !std.mem.eql(u8, order, "1") and !std.mem.eql(u8, order, "2") and !std.mem.eql(u8, order, "3") and !std.mem.eql(u8, order, "A")) {
        return fail(options, "Expected one of 1, 2, 3, A for order for an bond definition in MRV file");
    }
    var bond: Bond = .{
        .begin = first,
        .end = second,
        .kind = try parseKind(options, order, node.attr("queryType") orelse "", node.attr("convention") orelse ""),
    };

    // At most one of: a value, a dictRef or an MDL convention.
    var declarations: usize = 0;
    if (node.child("bondStereo")) |stereo| {
        const text = std.mem.trim(u8, stereo.text, " \t\r\n");
        if (text.len > 0) {
            declarations += 1;
            if (sameIgnoreCase(text, "w")) {
                bond.wedge = .up;
            } else if (sameIgnoreCase(text, "h")) {
                bond.wedge = .down;
            } else if (!sameIgnoreCase(text, "c") and !sameIgnoreCase(text, "t")) {
                return fail(options, "The value for bondStereo must be \"H\", \"W\", \"C\" or \"T\" in MRV file");
            }
        }
        if (stereo.attr("convention")) |c| {
            if (c.len > 0) {
                declarations += 1;
                if (!std.mem.eql(u8, c, "MDL")) return fail(options, "Expected MDL as value for the bond convention attribute");
                const v = stereo.attr("conventionValue") orelse "";
                // Only the value is read when no plain value was given.
                if (text.len == 0 or bond.wedge == .none) {
                    if (std.mem.eql(u8, v, "1")) {
                        bond.wedge = .up;
                    } else if (std.mem.eql(u8, v, "6")) {
                        bond.wedge = .down;
                    } else if (std.mem.eql(u8, v, "3") or std.mem.eql(u8, v, "4")) {
                        bond.wedge = .either;
                    } else return fail(options, "MDL Convention Value must be one of: 1, 3, 4, 6");
                }
            }
        }
        if (stereo.attr("dictRef")) |d| {
            if (d.len > 0) {
                declarations += 1;
                if (std.mem.eql(u8, d, "cml:W")) {
                    bond.wedge = .up;
                } else if (std.mem.eql(u8, d, "cml:H")) {
                    bond.wedge = .down;
                } else return fail(options, "dictRef must be one of: cml:W or cml:H");
            }
        }
    }
    if (declarations > 1) return fail(options, "bondStereo can either have only one of: a value, dictRef, or convention value");
    return bond;
}

fn indexOfId(atoms: []const Atom, id: []const u8) ?usize {
    for (atoms, 0..) |a, i| {
        if (std.mem.eql(u8, a.id, id)) return i;
    }
    return null;
}

/// Hydrogen count `mrvValence` asks for beyond the bonds, as RDKit counts
/// the bonds (aromatic bonds 1.5, dative and hydrogen bonds nothing).
fn drawnValence(atoms: []const Atom, bonds: []const Bond, index: usize) i32 {
    var times10: i32 = 0;
    const id = atoms[index].id;
    for (bonds) |b| {
        if (!std.mem.eql(u8, b.begin, id) and !std.mem.eql(u8, b.end, id)) continue;
        times10 += switch (b.kind) {
            .single => 10,
            .double => 20,
            .triple => 30,
            .aromatic => 15,
            .dative, .hydrogen => 0,
        };
    }
    return @divTrunc(times10, 10);
}

fn buildMolecule(allocator: Allocator, options: ReadOptions, molecule: *const xml.Node) (ParseError || Allocator.Error)!Mol {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    const array = molecule.child("atomArray") orelse return fail(options, "Expected an atomArray in MRV file");
    var atoms: std.ArrayList(Atom) = .empty;
    if (array.attr("atomID")) |ids_text| {
        var ids: std.ArrayList([]const u8) = .empty;
        var it = std.mem.tokenizeAny(u8, ids_text, " \t\r\n");
        while (it.next()) |t| try ids.append(arena, t);
        if (ids.items.len > 0 and attrOr(array, "elementType").len == 0) {
            return fail(options, "Expected an elementType array for an atomArray definition in MRV file");
        }
        for (0..ids.items.len) |i| try atoms.append(arena, try parseAtomShort(options, array, ids.items, i));
    } else {
        for (array.children) |*c| {
            if (std.mem.eql(u8, c.name, "atom")) try atoms.append(arena, try parseAtomLong(options, c));
        }
    }

    var bonds: std.ArrayList(Bond) = .empty;
    if (molecule.child("bondArray")) |bond_array| {
        for (bond_array.children) |*c| {
            if (std.mem.eql(u8, c.name, "bond")) try bonds.append(arena, try parseBondElement(options, c, atoms.items));
        }
        // The attribute-list form: atomRef1, atomRef2 and order lists.
        if (bond_array.attr("atomRef1") != null and bond_array.attr("atomRef2") != null) {
            var k: usize = 0;
            while (nth(bond_array, "atomRef1", k)) |first| : (k += 1) {
                const second = nth(bond_array, "atomRef2", k) orelse return fail(options, "atomRef2 is missing for a bond in MRV file");
                if (indexOfId(atoms.items, first) == null or indexOfId(atoms.items, second) == null) {
                    return fail(options, "atomRefs2 must contain two atom refs that must appear in the atoms array in MRV file");
                }
                const order = nth(bond_array, "order", k) orelse "";
                try bonds.append(arena, .{
                    .begin = first,
                    .end = second,
                    .kind = try parseKind(options, order, nth(bond_array, "queryType", k) orelse "", nth(bond_array, "convention", k) orelse ""),
                });
            }
        }
    }

    var m = Mol.init(allocator);
    errdefer m.deinit();
    var any_2d = false;
    var any_3d = false;
    for (atoms.items, 0..) |a, i| {
        var atom: mol_mod.Atom = .{};
        const symbol = std.mem.trim(u8, a.element, " \t\r\n");
        if (std.mem.eql(u8, symbol, "*")) {
            atom.no_implicit = true;
        } else if (std.mem.eql(u8, symbol, "R")) {
            if (a.rgroup < 0) return fail(options, "Expected an R group atom to have an rgroupRef designation");
            atom.isotope = @intCast(a.rgroup);
        } else if (symbol.len <= 2 and symbol.len > 0) {
            var buf: [2]u8 = undefined;
            @memcpy(buf[0..symbol.len], symbol);
            if (symbol.len == 2 and std.ascii.isUpper(buf[1])) buf[1] = std.ascii.toLower(buf[1]);
            atom.atomic_num = element.fromSymbol(buf[0..symbol.len]) orelse return fail(options, "Unrecognized element in MRV file");
        } else return fail(options, "Unrecognized atom type in MRV file");

        if (a.charge < -127 or a.charge > 127) return fail(options, "formalCharge out of range");
        atom.formal_charge = @intCast(a.charge);
        if (atom.atomic_num != 0 or atom.isotope == 0) atom.isotope = @intCast(@min(a.isotope, std.math.maxInt(u16)));
        if (a.hydrogens >= 0) atom.explicit_hs = @intCast(@min(a.hydrogens, 255));
        if (a.valence >= 0) {
            const h = a.valence - drawnValence(atoms.items, bonds.items, i);
            if (h >= 0) {
                if (a.hydrogens >= 0) {
                    if (a.hydrogens != h) return fail(options, "mrvValence and hydrogenCount both specified for an atom, and they do not agree");
                } else {
                    atom.no_implicit = true;
                    atom.explicit_hs = @intCast(@min(h, 255));
                }
            }
        }
        if (a.radical.len > 0) atom.radical_electrons = radicalElectrons(a.radical).?;
        atom.atom_map = a.map;
        _ = try m.addAtom(atom);
        any_2d = any_2d or a.xy != null;
        any_3d = any_3d or a.xyz != null;
    }

    const wedges = try arena.alloc(Wedge, bonds.items.len);
    var wedged = false;
    for (bonds.items, 0..) |b, i| {
        const begin: AtomIdx = @intCast(indexOfId(atoms.items, b.begin).?);
        const end: AtomIdx = @intCast(indexOfId(atoms.items, b.end).?);
        var kind = b.kind;
        var wedge = b.wedge;
        // A wedge means a single bond; the "either" mark of a double bond
        // keeps it.
        if (wedge == .up or wedge == .down) kind = .single;
        if (wedge == .either and kind != .single and kind != .double) wedge = .none;
        if (begin == end) return fail(options, "bond from an atom to itself");
        if (m.bondBetween(begin, end) != null) return fail(options, "two bonds between the same atoms");
        const order: mol_mod.BondOrder = switch (kind) {
            .single => .single,
            .double => .double,
            .triple => .triple,
            .aromatic => .aromatic,
            .dative => .dative,
            .hydrogen => .zero,
        };
        _ = try m.addBond(begin, end, order);
        if (order == .aromatic) {
            m.atoms.items[begin].is_aromatic = true;
            m.atoms.items[end].is_aromatic = true;
        }
        wedges[i] = wedge;
        wedged = wedged or wedge == .up or wedge == .down;
    }

    try addStereoGroups(arena, options, &m, atoms.items);

    if (any_2d or any_3d) {
        const coords = try arena.alloc(Coord, atoms.items.len);
        const use_3d = any_3d and !(any_2d and wedged);
        for (atoms.items, coords) |a, *c| {
            c.* = if (use_3d)
                (a.xyz orelse .{ 0, 0, 0 })
            else if (a.xy) |xy| .{ xy[0], xy[1], 0 } else .{ 0, 0, 0 };
        }
        try m.setCoords(coords, use_3d);
    }

    if (options.sanitize) {
        var atom: ?AtomIdx = null;
        var message: []const u8 = "";
        builder.perceive(allocator, &m, .{ .wedges = wedges, .atom = &atom, .message = &message }) catch |err| {
            if (options.diagnostic) |d| d.* = .{ .message = message };
            return err;
        };
    }
    return m;
}

fn addStereoGroups(arena: Allocator, options: ReadOptions, m: *Mol, atoms: []const Atom) (ParseError || Allocator.Error)!void {
    const Key = struct { kind: mol_mod.StereoGroupKind, id: u32 };
    var keys: std.ArrayList(Key) = .empty;
    var members: std.ArrayList(std.ArrayList(AtomIdx)) = .empty;
    for (atoms, 0..) |a, i| {
        if (a.stereo_group.len == 0) continue;
        var lower_buf: [32]u8 = undefined;
        if (a.stereo_group.len > lower_buf.len) return fail(options, "Unrecognized group definition");
        const lower = std.ascii.lowerString(&lower_buf, a.stereo_group);
        var key: Key = undefined;
        if (std.mem.eql(u8, lower, "abs")) {
            key = .{ .kind = .absolute, .id = 0 };
        } else if (std.mem.startsWith(u8, lower, "and") or std.mem.startsWith(u8, lower, "or")) {
            const is_and = lower[0] == 'a';
            const digits = lower[if (is_and) 3 else 2..];
            const n = number(u32, digits) orelse return fail(options, "Group Number must be an integer in a stereo group in a MRV file");
            key = .{ .kind = if (is_and) .@"and" else .@"or", .id = n };
        } else return fail(options, "Unrecognized group definition");
        var found: ?usize = null;
        for (keys.items, 0..) |k, j| {
            if (k.kind == key.kind and k.id == key.id) found = j;
        }
        if (found == null) {
            try keys.append(arena, key);
            try members.append(arena, .empty);
            found = keys.items.len - 1;
        }
        try members.items[found.?].append(arena, @intCast(i));
    }
    for (keys.items, members.items) |k, ms| try m.addStereoGroup(k.kind, k.id, ms.items);
}

/// Reads the molecule of a Marvin document: one entry, empty when the
/// document has no `MChemicalStruct`.
pub fn parse(allocator: Allocator, text: []const u8, options: ReadOptions) (ParseError || Allocator.Error)!Document {
    var doc = xml.parse(allocator, text) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.InvalidXml => return error.InvalidXml,
    };
    defer doc.deinit();
    if (!std.mem.eql(u8, doc.root.name, "cml")) return fail(options, "Expected \"molecule\" in MRV file");

    var m: Mol = blk: {
        const mdoc = doc.root.child("MDocument") orelse break :blk Mol.init(allocator);
        const struct_node = mdoc.child("MChemicalStruct") orelse break :blk Mol.init(allocator);
        const molecule = struct_node.child("molecule") orelse break :blk Mol.init(allocator);
        break :blk try buildMolecule(allocator, options, molecule);
    };
    errdefer m.deinit();

    const entries = try allocator.alloc(json.Entry, 1);
    entries[0] = .{ .mol = m };
    return .{ .allocator = allocator, .entries = entries };
}

// ---------------------------------------------------------------------------
// Writing.

fn radicalName(electrons: u8) ?[]const u8 {
    return switch (electrons) {
        1 => "monovalent",
        2 => "divalent",
        3 => "trivalent4",
        4 => "4",
        else => null,
    };
}

fn writeNumber(w: *Io.Writer, value: f64) Io.Writer.Error!void {
    // No "-0.000000".
    try w.print("{d:.6}", .{if (@abs(value) < 5e-7) 0.0 else value});
}

/// Writes a molecule as a Marvin document (one `MDocument` with one
/// molecule). `mol` may gain ring information and, when it has no
/// coordinates, is drawn on a copy.
pub fn write(allocator: Allocator, out: *Io.Writer, given: *Mol, options: WriteOptions) WriteError!void {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var mol = given;
    if (given.coords == null and options.generate_coords and given.numAtoms() > 0) {
        const drawn = try arena.create(Mol);
        drawn.* = try given.clone(arena);
        _ = try depict.compute2DCoords(arena, drawn, .{});
        mol = drawn;
    }

    var kekule = try mol.clone(arena);
    valence.update(&kekule, false, null) catch {};
    var has_aromatic = false;
    for (kekule.bonds.items) |b| has_aromatic = has_aromatic or b.order == .aromatic;
    if (has_aromatic) {
        const info = try kekule.ringInfo();
        kekulize.kekulize(arena, &kekule, info) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.CannotKekulize, error.AromaticOutsideRing => kekule = try mol.clone(arena),
        };
        valence.update(&kekule, false, null) catch {};
    }

    const n_bonds = mol.numBonds();
    const wedges = try arena.alloc(Wedge, n_bonds);
    @memset(wedges, .none);
    const reversed = try arena.alloc(bool, n_bonds);
    @memset(reversed, false);
    var chiral = false;
    for (mol.atoms.items) |a| chiral = chiral or a.chiral_tag != .none;
    if (mol.coords != null) {
        if (chiral and !mol.coords_3d) _ = try coord_stereo.wedgesFromChiralTags(mol, wedges, reversed);
        // Atropisomers: a wedge next to the bond, in 3D as a marker only,
        // on a single bond of the Kekule structure written.
        if (atrop.hasAny(mol)) _ = coord_stereo.wedgesFromAtropisomers(&kekule, wedges, reversed, true, null);
        try molfile.markUnspecifiedDoubleBonds(arena, mol, wedges);
    }

    try out.writeAll("<?xml version=\"1.0\" encoding=\"utf-8\"?>\n");
    try out.writeAll("<cml xmlns=\"http://www.chemaxon.com\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" " ++
        "xsi:schemaLocation=\"http://www.chemaxon.com http://www.chemaxon.com/marvin/schema/mrvSchema_20_20_0.xsd\">" ++
        "<MDocument><MChemicalStruct><molecule molID=\"m1\"><atomArray>");

    // Stereo group labels, numbered per kind.
    const group_labels = try arena.alloc([]const u8, mol.numAtoms());
    @memset(group_labels, "");
    var n_or: usize = 0;
    var n_and: usize = 0;
    for (mol.stereo_groups.items) |g| {
        const label = switch (g.kind) {
            .absolute => "abs",
            .@"or" => blk: {
                n_or += 1;
                break :blk try std.fmt.allocPrint(arena, "or{d}", .{n_or});
            },
            .@"and" => blk: {
                n_and += 1;
                break :blk try std.fmt.allocPrint(arena, "and{d}", .{n_and});
            },
        };
        for (g.atoms) |a| group_labels[a] = label;
    }

    for (mol.atoms.items, 0..) |atom, i| {
        const idx: AtomIdx = @intCast(i);
        try out.print("<atom id=\"a{d}\" elementType=\"{s}\"", .{ i + 1, if (atom.atomic_num == 0) "*" else element.symbol(atom.atomic_num) });
        if (mol.coords) |coords| {
            const c = coords[i];
            if (mol.coords_3d) {
                try out.writeAll(" x3=\"");
                try writeNumber(out, c[0]);
                try out.writeAll("\" y3=\"");
                try writeNumber(out, c[1]);
                try out.writeAll("\" z3=\"");
                try writeNumber(out, c[2]);
            } else {
                try out.writeAll(" x2=\"");
                try writeNumber(out, c[0]);
                try out.writeAll("\" y2=\"");
                try writeNumber(out, c[1]);
            }
            try out.writeByte('"');
        }
        if (atom.formal_charge != 0) try out.print(" formalCharge=\"{d}\"", .{atom.formal_charge});
        const radical = radicalName(atom.radical_electrons);
        if (radical) |r| try out.print(" radical=\"{s}\"", .{r});
        if (atom.atomic_num != 0 and atom.isotope != 0) try out.print(" isotope=\"{d}\"", .{atom.isotope});
        if (atom.atomic_num != 0) {
            if (try valenceToWrite(&kekule, idx, atom, radical != null)) |v| try out.print(" mrvValence=\"{d}\"", .{v});
        }
        if (group_labels[i].len > 0) try out.print(" mrvStereoGroup=\"{s}\"", .{group_labels[i]});
        if (atom.atom_map != 0) try out.print(" mrvMap=\"{d}\"", .{atom.atom_map});
        try out.writeAll("/>");
    }
    try out.writeAll("</atomArray>");

    if (n_bonds > 0) {
        try out.writeAll("<bondArray>");
        for (kekule.bonds.items, 0..) |b, i| {
            const first: AtomIdx = if (reversed[i]) b.end else b.begin;
            const second: AtomIdx = if (reversed[i]) b.begin else b.end;
            try out.print("<bond id=\"b{d}\" atomRefs2=\"a{d} a{d}\"", .{ i + 1, first + 1, second + 1 });
            switch (b.order) {
                .single => try out.writeAll(" order=\"1\""),
                .double => try out.writeAll(" order=\"2\""),
                .triple => try out.writeAll(" order=\"3\""),
                .aromatic => try out.writeAll(" order=\"A\""),
                .dative => try out.writeAll(" convention=\"cxn:coord\""),
                .zero, .quadruple => return error.UnsupportedBondOrder,
            }
            switch (wedges[i]) {
                .none => try out.writeAll("/>"),
                .up => try out.writeAll("><bondStereo>W</bondStereo></bond>"),
                .down => try out.writeAll("><bondStereo>H</bondStereo></bond>"),
                .either => try out.print("><bondStereo convention=\"MDL\" conventionValue=\"{s}\"/></bond>", .{if (b.order == .double) "3" else "4"}),
            }
        }
        try out.writeAll("</bondArray>");
    }
    try out.writeAll("</molecule></MChemicalStruct></MDocument></cml>\n");
}

/// The value for `mrvValence`, where the reader would not arrive at the
/// atom's hydrogen count from the bonds alone (or the atom has a valence
/// that is not the usual one). The bonds count as RDKit counts them: a
/// dative bond adds nothing to either end.
fn valenceToWrite(kekule: *Mol, idx: AtomIdx, saved: mol_mod.Atom, has_radical_name: bool) Allocator.Error!?u32 {
    const atom = &kekule.atoms.items[idx];
    defer atom.* = saved;
    const total_hs = saved.totalHs();
    atom.explicit_hs = 0;
    atom.no_implicit = false;
    if (!has_radical_name) atom.radical_electrons = 0;
    const drawn = valence.calcExplicit(kekule, idx, false) catch 0;
    const implied = valence.calcImplicit(kekule, idx, drawn, false) catch 0;
    const unusual = saved.no_implicit and saved.atomic_num != 0 and
        @as(i32, drawn) + total_hs != @max(valence.defaultValenceOf(saved), 0);
    if (implied == total_hs and !unusual) return null;
    // What a reader counts from the bonds.
    var bonds_valence: u32 = 0;
    for (kekule.bondsOf(idx)) |bi| {
        const b = kekule.bonds.items[bi];
        bonds_valence += switch (b.order) {
            .single => 1,
            .double => 2,
            .triple => 3,
            .quadruple => 4,
            else => 0,
        };
    }
    return bonds_valence + total_hs;
}

const testing = std.testing;
const smiles_writer = @import("smiles_writer.zig");

fn firstSmiles(doc: *Document) ![]u8 {
    return smiles_writer.write(testing.allocator, &doc.entries[0].mol, .{});
}

test "atoms and bonds as elements" {
    var doc = try parse(testing.allocator,
        \\<cml><MDocument><MChemicalStruct><molecule molID="m1"><atomArray>
        \\<atom id="a1" elementType="C" x2="0" y2="0"/>
        \\<atom id="a2" elementType="C" x2="1.3" y2="0.75"/>
        \\<atom id="a3" elementType="O" x2="2.6" y2="0" formalCharge="-1"/>
        \\<atom id="a4" elementType="Fe" x2="3" y2="1" isotope="56"/>
        \\</atomArray><bondArray>
        \\<bond id="b1" atomRefs2="a1 a2" order="2"/><bond id="b2" atomRefs2="a2 a3" order="1"/>
        \\</bondArray></molecule></MChemicalStruct></MDocument></cml>
    , .{});
    defer doc.deinit();
    const s = try firstSmiles(&doc);
    defer testing.allocator.free(s);
    try testing.expectEqualStrings("C=C[O-].[56Fe]", s);
}

test "atom lists and a wedge" {
    var doc = try parse(testing.allocator,
        \\<cml><MDocument><MChemicalStruct><molecule molID="m1">
        \\<atomArray atomID="a1 a2 a3 a4" elementType="C C N O" x2="0 1 1.5 1.5" y2="0 0.5 1.5 -0.5"/>
        \\<bondArray><bond id="b1" atomRefs2="a1 a2" order="1"/>
        \\<bond id="b2" atomRefs2="a2 a3" order="1"/>
        \\<bond id="b3" atomRefs2="a2 a4" order="1"><bondStereo>W</bondStereo></bond>
        \\</bondArray></molecule></MChemicalStruct></MDocument></cml>
    , .{});
    defer doc.deinit();
    try testing.expectEqual(@as(u32, 4), doc.entries[0].mol.numAtoms());
    try testing.expect(doc.entries[0].mol.atoms.items[1].chiral_tag != .none);
}

test "bonds as attribute lists" {
    var doc = try parse(testing.allocator,
        \\<cml><MDocument><MChemicalStruct><molecule>
        \\<atomArray atomID="a1 a2 a3" elementType="C C O"/>
        \\<bondArray atomRef1="a1 a2" atomRef2="a2 a3" order="1 2"/>
        \\</molecule></MChemicalStruct></MDocument></cml>
    , .{});
    defer doc.deinit();
    const s = try firstSmiles(&doc);
    defer testing.allocator.free(s);
    try testing.expectEqualStrings("CC=O", s);
}

test "write and read back" {
    var m = try @import("root.zig").parseSmiles(testing.allocator, "C[C@H](N)C(=O)O", .{});
    defer m.deinit();
    var aw: Io.Writer.Allocating = .init(testing.allocator);
    defer aw.deinit();
    try write(testing.allocator, &aw.writer, &m, .{});
    var doc = try parse(testing.allocator, aw.written(), .{});
    defer doc.deinit();
    const s = try firstSmiles(&doc);
    defer testing.allocator.free(s);
    try testing.expectEqualStrings("C[C@H](N)C(=O)O", s);
}

test "errors" {
    try testing.expectError(error.InvalidXml, parse(testing.allocator, "<cml>", .{}));
    try testing.expectError(error.BadFormat, parse(testing.allocator, "<other/>", .{}));
    try testing.expectError(error.BadFormat, parse(testing.allocator,
        \\<cml><MDocument><MChemicalStruct><molecule><atomArray>
        \\<atom id="a1" elementType="Xx"/></atomArray></molecule></MChemicalStruct></MDocument></cml>
    , .{}));
    // No molecule: an empty one.
    var doc = try parse(testing.allocator, "<cml><MDocument/></cml>", .{});
    defer doc.deinit();
    try testing.expectEqual(@as(u32, 0), doc.entries[0].mol.numAtoms());
}

test "atropisomers are written as wedges and read back" {
    const root = @import("root.zig");
    const a = testing.allocator;
    for ([_][]const u8{ "CC(=O)N(CC)c1c(C)cccc1Cl |wU:6.6|", "CC(=O)N(CC)c1c(C)cccc1Cl |wD:6.6|", "Cc1cccc(Cl)c1-c1c(Br)cccc1I |wU:7.7|" }) |smiles| {
        var m = try root.parseSmiles(a, smiles, .{});
        defer m.deinit();
        var aw: Io.Writer.Allocating = .init(a);
        defer aw.deinit();
        try write(a, &aw.writer, &m, .{});
        var doc = try parse(a, aw.written(), .{});
        defer doc.deinit();
        const want = try root.writeSmiles(a, &m, .{ .cx = true });
        defer a.free(want);
        var back = &doc.entries[0].mol;
        // The coordinates of the drawing are not part of the comparison.
        back.clearCoords();
        const got = try root.writeSmiles(a, back, .{ .cx = true });
        defer a.free(got);
        try testing.expectEqualStrings(want, got);
    }
}
