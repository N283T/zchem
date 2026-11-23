//! Chemical components in the wwPDB Chemical Component Dictionary format.
//!
//! A component is one mmCIF data block with a `chem_comp_atom` and a
//! `chem_comp_bond` category: the CCD itself (`components.cif`), the BIRD
//! `prdcc` file, or a ligand definition written by another program in the
//! same layout. `parseBlock` reads the two tables out of the text of one
//! block and `Component.toMol` builds the molecule.
//!
//! The CIF reading here is the minimum these files need (data names, loops,
//! quoted strings, text fields). It is not a general mmCIF parser; a program
//! that has one fills `builder.AtomSpec` and `builder.BondSpec` itself and
//! calls `builder.build`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const builder = @import("builder.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Coord = mol_mod.Coord;

pub const ParseError = error{
    /// Malformed CIF: an unterminated string or text field, a loop without
    /// values, a value without a data name.
    InvalidCif,
    /// The block has no `chem_comp_atom` rows.
    NoAtoms,
    /// A column the tables cannot be read without is absent.
    MissingColumn,
    UnknownElement,
    InvalidCharge,
    InvalidCoordinate,
    UnknownBondOrder,
    /// A bond names an atom that is not in the atom table.
    UnknownAtomName,
    DuplicateAtomName,
} || Allocator.Error;

pub const Diagnostic = struct {
    /// Line within the text given to `parseBlock`, starting at 1, for CIF
    /// syntax errors.
    line: ?usize = null,
    /// The offending value, a slice of the input.
    value: []const u8 = "",
    message: []const u8 = "",
};

pub const Atom = struct {
    /// `atom_id`, a slice of the input.
    name: []const u8,
    spec: builder.AtomSpec,
    ideal: ?Coord,
    model: ?Coord,
};

pub const CoordSource = enum { ideal, model, none };

pub const Component = struct {
    allocator: Allocator,
    /// `chem_comp.id` when present, otherwise the block name. A slice of
    /// the input.
    id: []const u8,
    atoms: []Atom,
    bonds: []builder.BondSpec,

    pub fn deinit(self: *Component) void {
        self.allocator.free(self.atoms);
        self.allocator.free(self.bonds);
        self.* = undefined;
    }

    fn pick(atom: Atom, source: CoordSource) ?Coord {
        return switch (source) {
            .ideal => atom.ideal,
            .model => atom.model,
            .none => null,
        };
    }

    fn atOrigin(c: Coord) bool {
        return c[0] == 0 and c[1] == 0 and c[2] == 0;
    }

    /// Number of atoms with a position from `source`. Components without
    /// coordinates often carry zeros instead of missing values, so when
    /// more than one atom sits at the origin none of those counts.
    pub fn coordCoverage(self: *const Component, source: CoordSource) usize {
        var n: usize = 0;
        var at_origin: usize = 0;
        for (self.atoms) |a| {
            const c = pick(a, source) orelse continue;
            n += 1;
            if (atOrigin(c)) at_origin += 1;
        }
        return if (at_origin > 1) n - at_origin else n;
    }

    /// The coordinates stereo is read from by default: the ideal ones when
    /// every atom has one, then the model ones on the same condition, then
    /// whichever set covers more atoms.
    pub fn bestCoords(self: *const Component) CoordSource {
        const ideal = self.coordCoverage(.ideal);
        const model = self.coordCoverage(.model);
        if (ideal == self.atoms.len) return .ideal;
        if (model == self.atoms.len) return .model;
        if (ideal == 0 and model == 0) return .none;
        return if (model > ideal) .model else .ideal;
    }

    pub const MolOptions = struct {
        /// Coordinates to read stereo from; null picks `bestCoords`.
        coords: ?CoordSource = null,
        sanitize: bool = true,
        remove_hs: bool = true,
        /// Receives, for each atom of the molecule, its index in `atoms`;
        /// see `builder.Options.rows`.
        rows: ?*[]AtomIdx = null,
        diagnostic: ?*builder.Diagnostic = null,
    };

    /// Builds the molecule. A component lists all of its hydrogens, so none
    /// are added. Stereo comes from the 3D coordinates, and only from the
    /// atoms that have them; a component without coordinates gets none.
    pub fn toMol(self: *const Component, allocator: Allocator, options: MolOptions) builder.Error!Mol {
        const specs = try allocator.alloc(builder.AtomSpec, self.atoms.len);
        defer allocator.free(specs);
        for (self.atoms, specs) |a, *s| s.* = a.spec;

        const source = options.coords orelse self.bestCoords();
        const covered = self.coordCoverage(source);
        var coords: ?[]Coord = null;
        defer if (coords) |c| allocator.free(c);
        var known: ?[]bool = null;
        defer if (known) |k| allocator.free(k);
        if (covered > 0) {
            const c = try allocator.alloc(Coord, self.atoms.len);
            coords = c;
            var origins: usize = 0;
            for (self.atoms, c) |a, *dst| {
                dst.* = pick(a, source) orelse .{ 0, 0, 0 };
                origins += @intFromBool(pick(a, source) != null and atOrigin(dst.*));
            }
            if (covered < self.atoms.len) {
                const k = try allocator.alloc(bool, self.atoms.len);
                known = k;
                for (self.atoms, c, k) |a, pos, *dst| {
                    dst.* = pick(a, source) != null and !(origins > 1 and atOrigin(pos));
                }
            }
        }
        return builder.build(allocator, specs, self.bonds, .{
            .coords = coords,
            .coords_known = known,
            .hydrogens = .complete,
            .sanitize = options.sanitize,
            .remove_hs = options.remove_hs,
            .rows = options.rows,
            .diagnostic = options.diagnostic,
        });
    }
};

const Token = struct {
    text: []const u8,
    kind: enum { name, value, quoted, loop, block, end },
};

const Tokenizer = struct {
    text: []const u8,
    pos: usize = 0,

    fn atLineStart(self: *const Tokenizer) bool {
        return self.pos == 0 or self.text[self.pos - 1] == '\n';
    }

    fn next(self: *Tokenizer) error{InvalidCif}!Token {
        const text = self.text;
        while (self.pos < text.len) {
            const c = text[self.pos];
            if (c == '#') {
                self.pos = std.mem.indexOfScalarPos(u8, text, self.pos, '\n') orelse text.len;
            } else if (std.ascii.isWhitespace(c)) {
                self.pos += 1;
            } else break;
        }
        if (self.pos >= text.len) return .{ .text = "", .kind = .end };

        const start = self.pos;
        const c = text[start];
        if (c == ';' and self.atLineStart()) {
            const close = std.mem.indexOfPos(u8, text, start, "\n;") orelse return error.InvalidCif;
            self.pos = close + 2;
            return .{ .text = std.mem.trimEnd(u8, text[start + 1 .. close], "\r"), .kind = .quoted };
        }
        if (c == '\'' or c == '"') {
            // A quote closes the string only when white space follows it.
            var i = start + 1;
            while (i < text.len and text[i] != '\n') : (i += 1) {
                if (text[i] != c) continue;
                if (i + 1 == text.len or std.ascii.isWhitespace(text[i + 1])) {
                    self.pos = i + 1;
                    return .{ .text = text[start + 1 .. i], .kind = .quoted };
                }
            }
            return error.InvalidCif;
        }
        var end = start;
        while (end < text.len and !std.ascii.isWhitespace(text[end])) end += 1;
        self.pos = end;
        const word = text[start..end];
        if (c == '_') return .{ .text = word, .kind = .name };
        if (std.ascii.eqlIgnoreCase(word, "loop_")) return .{ .text = word, .kind = .loop };
        if (word.len >= 5 and std.ascii.eqlIgnoreCase(word[0..5], "data_")) return .{ .text = word[5..], .kind = .block };
        return .{ .text = word, .kind = .value };
    }

    fn line(self: *const Tokenizer) usize {
        return std.mem.count(u8, self.text[0..@min(self.pos, self.text.len)], "\n") + 1;
    }
};

/// A column of a category the tables are built from. A data name outside a
/// loop is a column with one value.
const Column = struct {
    name: []const u8,
    values: std.ArrayList(Token) = .empty,
};

const wanted_categories = [_][]const u8{ "_chem_comp.", "_chem_comp_atom.", "_chem_comp_bond." };

fn isWanted(name: []const u8) bool {
    for (wanted_categories) |prefix| {
        if (name.len > prefix.len and std.ascii.eqlIgnoreCase(name[0..prefix.len], prefix)) return true;
    }
    return false;
}

const Table = struct {
    columns: std.ArrayList(Column) = .empty,

    fn find(self: *const Table, name: []const u8) ?[]const Token {
        for (self.columns.items) |col| {
            if (std.ascii.eqlIgnoreCase(col.name, name)) return col.values.items;
        }
        return null;
    }

    /// A column that has to line up with another one of `rows` values.
    /// Columns of one category can come from separate loops, which need not
    /// have the same number of rows.
    fn findRows(self: *const Table, name: []const u8, rows: usize) error{InvalidCif}!?[]const Token {
        const col = self.find(name) orelse return null;
        if (col.len != rows) return error.InvalidCif;
        return col;
    }
};

fn isMissing(token: Token) bool {
    return token.kind == .value and (std.mem.eql(u8, token.text, "?") or std.mem.eql(u8, token.text, "."));
}

/// Reads the wanted categories of one data block into columns allocated in
/// `arena`.
fn readTable(arena: Allocator, text: []const u8, block_name: *[]const u8, diag: ?*Diagnostic) ParseError!Table {
    var table: Table = .{};
    var tok: Tokenizer = .{ .text = text };
    const fail = struct {
        fn f(d: ?*Diagnostic, t: *const Tokenizer, message: []const u8) ParseError {
            if (d) |dd| dd.* = .{ .line = t.line(), .message = message };
            return error.InvalidCif;
        }
    }.f;

    var pending: ?Token = null;
    while (true) {
        const t = pending orelse (tok.next() catch return fail(diag, &tok, "unterminated string or text field"));
        pending = null;
        switch (t.kind) {
            .end => break,
            .block => block_name.* = t.text,
            .name => {
                const v = tok.next() catch return fail(diag, &tok, "unterminated string or text field");
                if (v.kind != .value and v.kind != .quoted) return fail(diag, &tok, "data name without a value");
                if (!isWanted(t.text)) continue;
                if (table.find(t.text) != null) return fail(diag, &tok, "data name given twice");
                var col: Column = .{ .name = t.text };
                try col.values.append(arena, v);
                try table.columns.append(arena, col);
            },
            .loop => {
                const first = table.columns.items.len;
                var n_names: usize = 0;
                var keep = false;
                var v: Token = undefined;
                while (true) {
                    v = tok.next() catch return fail(diag, &tok, "unterminated string or text field");
                    if (v.kind != .name) break;
                    if (n_names == 0) keep = isWanted(v.text);
                    n_names += 1;
                    if (!keep) continue;
                    if (table.find(v.text) != null) return fail(diag, &tok, "data name given twice");
                    try table.columns.append(arena, .{ .name = v.text });
                }
                if (n_names == 0) return fail(diag, &tok, "loop without data names");
                var n_values: usize = 0;
                while (v.kind == .value or v.kind == .quoted) {
                    if (keep) try table.columns.items[first + n_values % n_names].values.append(arena, v);
                    n_values += 1;
                    v = tok.next() catch return fail(diag, &tok, "unterminated string or text field");
                }
                if (n_values % n_names != 0) return fail(diag, &tok, "loop with an incomplete row");
                pending = v;
            },
            .value, .quoted => return fail(diag, &tok, "value without a data name"),
        }
    }
    return table;
}

/// The element of a `type_symbol`, which the CCD writes in capitals.
/// Deuterium and tritium are hydrogen isotopes; `X` is an unknown atom.
fn atomSpecOf(symbol: []const u8) ?builder.AtomSpec {
    if (symbol.len == 0 or symbol.len > 2) return null;
    if (symbol.len == 1) switch (std.ascii.toUpper(symbol[0])) {
        'D' => return .{ .atomic_num = 1, .isotope = 2 },
        'T' => return .{ .atomic_num = 1, .isotope = 3 },
        'X' => return .{ .atomic_num = 0 },
        else => {},
    };
    var buf: [2]u8 = undefined;
    buf[0] = std.ascii.toUpper(symbol[0]);
    if (symbol.len == 2) buf[1] = std.ascii.toLower(symbol[1]);
    const z = element.fromSymbol(buf[0..symbol.len]) orelse return null;
    return .{ .atomic_num = z };
}

fn coordOf(table: *const Table, names: [3][]const u8, row: usize) error{InvalidCoordinate}!?Coord {
    var c: Coord = undefined;
    for (names, 0..) |name, k| {
        const col = table.find(name) orelse return null;
        if (row >= col.len or isMissing(col[row])) return null;
        c[k] = std.fmt.parseFloat(f64, col[row].text) catch return error.InvalidCoordinate;
        if (!std.math.isFinite(c[k])) return error.InvalidCoordinate;
    }
    return c;
}

fn bondOrderOf(text: []const u8) ?mol_mod.BondOrder {
    const names = [_]struct { []const u8, mol_mod.BondOrder }{
        .{ "SING", .single },    .{ "DOUB", .double },   .{ "TRIP", .triple },
        .{ "QUAD", .quadruple }, .{ "AROM", .aromatic }, .{ "DELO", .aromatic },
    };
    for (names) |n| {
        if (std.ascii.eqlIgnoreCase(text, n[0])) return n[1];
    }
    return null;
}

/// Parses the text of one data block. The component's names are slices of
/// `text`, which has to outlive it.
pub fn parseBlock(allocator: Allocator, text: []const u8, diag: ?*Diagnostic) ParseError!Component {
    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var block_name: []const u8 = "";
    const table = try readTable(arena, text, &block_name, diag);
    const fail = struct {
        fn f(d: ?*Diagnostic, err: ParseError, value: []const u8, message: []const u8) ParseError {
            if (d) |dd| dd.* = .{ .value = value, .message = message };
            return err;
        }
    }.f;

    var id = block_name;
    if (table.find("_chem_comp.id")) |col| {
        if (col.len == 1 and !isMissing(col[0])) id = col[0].text;
    }

    const names = table.find("_chem_comp_atom.atom_id") orelse
        return fail(diag, error.NoAtoms, "", "no chem_comp_atom category");
    if (names.len == 0) return fail(diag, error.NoAtoms, "", "chem_comp_atom has no rows");
    const uneven = "columns of one category differ in length";
    const symbols = (table.findRows("_chem_comp_atom.type_symbol", names.len) catch |err|
        return fail(diag, err, "", uneven)) orelse
        return fail(diag, error.MissingColumn, "", "no chem_comp_atom.type_symbol");
    const charges = table.findRows("_chem_comp_atom.charge", names.len) catch |err|
        return fail(diag, err, "", uneven);

    const atoms = try allocator.alloc(Atom, names.len);
    errdefer allocator.free(atoms);
    var index: std.StringHashMapUnmanaged(AtomIdx) = .empty;
    try index.ensureTotalCapacity(arena, @intCast(names.len));
    for (atoms, 0..) |*atom, row| {
        var spec = atomSpecOf(symbols[row].text) orelse
            return fail(diag, error.UnknownElement, symbols[row].text, "unknown element symbol");
        if (charges) |col| {
            if (!isMissing(col[row])) {
                spec.formal_charge = std.fmt.parseInt(i8, col[row].text, 10) catch
                    return fail(diag, error.InvalidCharge, col[row].text, "invalid formal charge");
            }
        }
        const ideal = coordOf(&table, .{
            "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_z_ideal",
        }, row) catch |err| return fail(diag, err, names[row].text, "invalid ideal coordinate");
        const model = coordOf(&table, .{
            "_chem_comp_atom.model_Cartn_x",
            "_chem_comp_atom.model_Cartn_y",
            "_chem_comp_atom.model_Cartn_z",
        }, row) catch |err| return fail(diag, err, names[row].text, "invalid model coordinate");
        atom.* = .{ .name = names[row].text, .spec = spec, .ideal = ideal, .model = model };
        const entry = index.getOrPutAssumeCapacity(atom.name);
        if (entry.found_existing) return fail(diag, error.DuplicateAtomName, atom.name, "atom name used twice");
        entry.value_ptr.* = @intCast(row);
    }

    var bonds: []builder.BondSpec = &.{};
    errdefer allocator.free(bonds);
    if (table.find("_chem_comp_bond.atom_id_1")) |first| {
        const second = (table.findRows("_chem_comp_bond.atom_id_2", first.len) catch |err|
            return fail(diag, err, "", uneven)) orelse
            return fail(diag, error.MissingColumn, "", "no chem_comp_bond.atom_id_2");
        const orders = (table.findRows("_chem_comp_bond.value_order", first.len) catch |err|
            return fail(diag, err, "", uneven)) orelse
            return fail(diag, error.MissingColumn, "", "no chem_comp_bond.value_order");
        bonds = try allocator.alloc(builder.BondSpec, first.len);
        for (bonds, 0..) |*bond, row| {
            const a = index.get(first[row].text) orelse
                return fail(diag, error.UnknownAtomName, first[row].text, "bond to an atom that is not in the atom table");
            const b = index.get(second[row].text) orelse
                return fail(diag, error.UnknownAtomName, second[row].text, "bond to an atom that is not in the atom table");
            const order = bondOrderOf(orders[row].text) orelse
                return fail(diag, error.UnknownBondOrder, orders[row].text, "unknown bond order");
            bond.* = .{ .begin = a, .end = b, .order = order };
        }
    }
    return .{ .allocator = allocator, .id = id, .atoms = atoms, .bonds = bonds };
}

/// Splits CIF text arriving line by line into data blocks.
///
/// Feed every line, in order, to `push`; when it returns a block, that is
/// the complete text of the previous data block, valid until the next call.
/// `finish` returns the last one.
pub const BlockSplitter = struct {
    allocator: Allocator,
    buffer: std.ArrayList(u8) = .empty,
    /// Length of the block that `push` just returned and that still sits at
    /// the front of the buffer.
    returned: usize = 0,
    in_text_field: bool = false,
    has_block: bool = false,

    pub fn deinit(self: *BlockSplitter) void {
        self.buffer.deinit(self.allocator);
    }

    pub fn push(self: *BlockSplitter, line: []const u8) Allocator.Error!?[]const u8 {
        if (self.returned > 0) {
            const rest = self.buffer.items.len - self.returned;
            std.mem.copyForwards(u8, self.buffer.items[0..rest], self.buffer.items[self.returned..]);
            self.buffer.shrinkRetainingCapacity(rest);
            self.returned = 0;
        }
        const word = std.mem.trimStart(u8, line, " \t");
        if (line.len > 0 and line[0] == ';') {
            self.in_text_field = !self.in_text_field;
        } else if (!self.in_text_field and word.len >= 5 and std.ascii.eqlIgnoreCase(word[0..5], "data_")) {
            if (self.has_block) self.returned = self.buffer.items.len;
            self.has_block = true;
        }
        try self.buffer.ensureUnusedCapacity(self.allocator, line.len + 1);
        self.buffer.appendSliceAssumeCapacity(line);
        self.buffer.appendAssumeCapacity('\n');
        return if (self.returned > 0) self.buffer.items[0..self.returned] else null;
    }

    pub fn finish(self: *BlockSplitter) ?[]const u8 {
        const start = self.returned;
        self.returned = 0;
        if (!self.has_block) return null;
        self.has_block = false;
        return self.buffer.items[start..];
    }
};

const testing = std.testing;
const smiles_writer = @import("smiles_writer.zig");

const ala =
    \\data_ALA
    \\#
    \\_chem_comp.id     ALA
    \\_chem_comp.name   ALANINE
    \\#
    \\loop_
    \\_chem_comp_atom.comp_id
    \\_chem_comp_atom.atom_id
    \\_chem_comp_atom.type_symbol
    \\_chem_comp_atom.charge
    \\_chem_comp_atom.model_Cartn_x
    \\_chem_comp_atom.model_Cartn_y
    \\_chem_comp_atom.model_Cartn_z
    \\_chem_comp_atom.pdbx_model_Cartn_x_ideal
    \\_chem_comp_atom.pdbx_model_Cartn_y_ideal
    \\_chem_comp_atom.pdbx_model_Cartn_z_ideal
    \\ALA N   N 0 2.281  26.213 12.804 -0.966 0.493  1.500
    \\ALA CA  C 0 1.169  26.942 13.411 0.257  0.418  0.692
    \\ALA C   C 0 1.539  28.344 13.874 -0.094 0.017  -0.716
    \\ALA O   O 0 2.709  28.647 14.114 -1.056 -0.682 -0.923
    \\ALA CB  C 0 0.601  26.143 14.574 1.204  -0.620 1.296
    \\ALA OXT O 0 0.523  29.194 13.997 0.661  0.439  -1.742
    \\ALA H   H 0 2.033  25.273 12.493 -1.383 -0.425 1.482
    \\ALA H2  H 0 3.080  26.184 13.436 -0.676 0.661  2.452
    \\ALA HA  H 0 0.399  27.067 12.613 0.746  1.392  0.682
    \\ALA HB1 H 0 -0.247 26.699 15.037 1.459  -0.330 2.316
    \\ALA HB2 H 0 0.308  25.110 14.270 0.715  -1.594 1.307
    \\ALA HB3 H 0 1.384  25.876 15.321 2.113  -0.676 0.697
    \\ALA HXT H 0 0.753  30.069 14.286 0.435  0.182  -2.647
    \\#
    \\loop_
    \\_chem_comp_bond.comp_id
    \\_chem_comp_bond.atom_id_1
    \\_chem_comp_bond.atom_id_2
    \\_chem_comp_bond.value_order
    \\ALA N   CA  SING
    \\ALA N   H   SING
    \\ALA N   H2  SING
    \\ALA CA  C   SING
    \\ALA CA  CB  SING
    \\ALA CA  HA  SING
    \\ALA C   O   DOUB
    \\ALA C   OXT SING
    \\ALA CB  HB1 SING
    \\ALA CB  HB2 SING
    \\ALA CB  HB3 SING
    \\ALA OXT HXT SING
    \\#
    \\loop_
    \\_pdbx_chem_comp_descriptor.comp_id
    \\_pdbx_chem_comp_descriptor.descriptor
    \\ALA "C[C@H](N)C(O)=O"
    \\ALA
    \\;a text field
    \\data_NOT_A_BLOCK
    \\;
    \\
;

fn expectSmiles(expected: []const u8, comp: *const Component, options: Component.MolOptions) !void {
    var m = try comp.toMol(testing.allocator, options);
    defer m.deinit();
    const smiles = try smiles_writer.write(testing.allocator, &m, .{});
    defer testing.allocator.free(smiles);
    try testing.expectEqualStrings(expected, smiles);
}

test "component with ideal and model coordinates" {
    var comp = try parseBlock(testing.allocator, ala, null);
    defer comp.deinit();
    try testing.expectEqualStrings("ALA", comp.id);
    try testing.expectEqual(@as(usize, 13), comp.atoms.len);
    try testing.expectEqual(@as(usize, 12), comp.bonds.len);
    try testing.expectEqualStrings("OXT", comp.atoms[5].name);
    try testing.expectEqual(CoordSource.ideal, comp.bestCoords());
    try expectSmiles("C[C@H](N)C(=O)O", &comp, .{});
    try expectSmiles("C[C@H](N)C(=O)O", &comp, .{ .coords = .model });
    try expectSmiles("CC(N)C(=O)O", &comp, .{ .coords = .none });
}

test "single atom written without loops, quoted names" {
    const text =
        \\data_ZN
        \\_chem_comp.id ZN
        \\_chem_comp_atom.comp_id ZN
        \\_chem_comp_atom.atom_id 'ZN'
        \\_chem_comp_atom.type_symbol ZN
        \\_chem_comp_atom.charge 2
        \\_chem_comp_atom.pdbx_model_Cartn_x_ideal 0.000
        \\_chem_comp_atom.pdbx_model_Cartn_y_ideal 0.000
        \\_chem_comp_atom.pdbx_model_Cartn_z_ideal 0.000
        \\
    ;
    var comp = try parseBlock(testing.allocator, text, null);
    defer comp.deinit();
    try expectSmiles("[Zn+2]", &comp, .{});

    const primes =
        \\data_X
        \\loop_
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\"O5'" O
        \\'C5"' C
        \\D1 D
        \\loop_
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\"O5'" 'C5"' doub
        \\'C5"' D1 SING
        \\
    ;
    var comp2 = try parseBlock(testing.allocator, primes, null);
    defer comp2.deinit();
    try testing.expectEqualStrings("X", comp2.id);
    try testing.expectEqualStrings("C5\"", comp2.atoms[1].name);
    try testing.expectEqual(CoordSource.none, comp2.bestCoords());
    try expectSmiles("[2H][C]=O", &comp2, .{});
}

test "errors in a block" {
    var diag: Diagnostic = .{};
    try testing.expectError(error.NoAtoms, parseBlock(testing.allocator, "data_A\n_chem_comp.id A\n", &diag));
    try testing.expectError(error.InvalidCif, parseBlock(testing.allocator, "data_A\n_chem_comp.id 'A\n", &diag));
    try testing.expectEqual(@as(?usize, 2), diag.line);
    try testing.expectError(error.InvalidCif, parseBlock(testing.allocator, "data_A\nloop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\nC1\n", &diag));
    try testing.expectError(error.UnknownElement, parseBlock(testing.allocator, "data_A\n_chem_comp_atom.atom_id C1\n_chem_comp_atom.type_symbol QQ\n", &diag));
    try testing.expectEqualStrings("QQ", diag.value);
    const uneven =
        \\data_A
        \\loop_
        \\_chem_comp_atom.atom_id
        \\C1 C2
        \\_chem_comp_atom.type_symbol C
        \\
    ;
    try testing.expectError(error.InvalidCif, parseBlock(testing.allocator, uneven, &diag));
    const twice =
        \\data_A
        \\_chem_comp_atom.atom_id C1
        \\_chem_comp_atom.type_symbol C
        \\_chem_comp_atom.atom_id N1
        \\
    ;
    try testing.expectError(error.InvalidCif, parseBlock(testing.allocator, twice, &diag));
    try testing.expectError(error.NoAtoms, parseBlock(testing.allocator, "data_A\nloop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n", &diag));
    // A form feed is white space like any other.
    var ff = try parseBlock(testing.allocator, "data_A\nloop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\nC1 C\x0c\n", &diag);
    ff.deinit();
    const dangling =
        \\data_A
        \\_chem_comp_atom.atom_id C1
        \\_chem_comp_atom.type_symbol C
        \\_chem_comp_bond.atom_id_1 C1
        \\_chem_comp_bond.atom_id_2 C2
        \\_chem_comp_bond.value_order SING
        \\
    ;
    try testing.expectError(error.UnknownAtomName, parseBlock(testing.allocator, dangling, &diag));
    try testing.expectEqualStrings("C2", diag.value);
}

test "splitting a file into blocks" {
    var splitter: BlockSplitter = .{ .allocator = testing.allocator };
    defer splitter.deinit();
    const text = "# header\ndata_A\n_a.b 1\n;\ndata_inside\n;\n  data_B\n_a.b 2\n";
    var blocks: std.ArrayList([]u8) = .empty;
    defer {
        for (blocks.items) |b| testing.allocator.free(b);
        blocks.deinit(testing.allocator);
    }
    var lines = std.mem.splitScalar(u8, text[0 .. text.len - 1], '\n');
    while (lines.next()) |line| {
        if (try splitter.push(line)) |block| try blocks.append(testing.allocator, try testing.allocator.dupe(u8, block));
    }
    if (splitter.finish()) |block| try blocks.append(testing.allocator, try testing.allocator.dupe(u8, block));
    try testing.expectEqual(@as(usize, 2), blocks.items.len);
    try testing.expectEqualStrings("# header\ndata_A\n_a.b 1\n;\ndata_inside\n;\n", blocks.items[0]);
    try testing.expectEqualStrings("  data_B\n_a.b 2\n", blocks.items[1]);
}
