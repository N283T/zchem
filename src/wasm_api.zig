//! WebAssembly interface (`zig build wasm`): `zchem.wasm`, built for
//! `wasm32-freestanding` and wrapped by `web/zchem.js`.
//!
//! The ABI is plain integers into linear memory:
//!
//! * `zchem_alloc(n)` / `zchem_free(ptr, n)` hand out buffers for the host's
//!   input text and options.
//! * Molecules and queries are handles (pointers); `zchem_mol_free` and
//!   `zchem_query_free` release them. A function that makes a new molecule
//!   returns its handle, or 0 with the message in `zchem_error_*`.
//! * A function with a text, JSON or binary result writes it into one shared
//!   result buffer and returns its length (-1 on failure, message in
//!   `zchem_error_*`). The host copies it out through `zchem_result_ptr` and
//!   `zchem_result_len` before the next call, which replaces it.
//! * Options are a blob of NUL-terminated `key`, `value` pairs
//!   (`width\x00300\x00legend\x00caffeine\x00`).
//!
//! Everything is single-threaded. Models compiled from tables (Crippen, QED,
//! the SMARTS-based descriptors, the standardizer) are built on first use and
//! kept. The build options of `build.zig` pick what goes in: `full` (the
//! default) adds the 217 RDKit descriptors, fingerprints, standardization,
//! 3D embedding and force fields to the small core (parsing, writers, SVG,
//! substructure search, the basic descriptors); `mordred` adds mordred's
//! 2D descriptors.

const std = @import("std");
const build_options = @import("wasm_options");
const zchem = @import("root.zig");

const Allocator = std.mem.Allocator;
const Mol = zchem.Mol;
const Query = zchem.Query;
const fp = zchem.fingerprint;

const full = build_options.full;
const with_mordred = build_options.mordred;

const gpa = std.heap.wasm_allocator;

/// What this build can do; bit values are part of the interface.
const feature_full: u32 = 1;
const feature_mordred: u32 = 2;

// ---------------------------------------------------------------------------
// Result and error buffers.

var result: std.ArrayList(u8) = .empty;
var error_buf: [512]u8 = undefined;
var error_len: usize = 0;
var last_energy: f64 = std.math.nan(f64);
var last_flag: u32 = 0;

fn setError(comptime fmt: []const u8, args: anytype) void {
    const text = std.fmt.bufPrint(&error_buf, fmt, args) catch error_buf[0..];
    error_len = text.len;
}

fn clearError() void {
    error_len = 0;
}

fn oom() void {
    setError("out of memory", .{});
}

fn unavailable(what: []const u8) void {
    setError("{s} is not part of this build of zchem.wasm", .{what});
}

fn inputError(err: anyerror, what: []const u8, diag: zchem.Diagnostic) void {
    if (err == error.OutOfMemory) return oom();
    const message = if (diag.message.len != 0) diag.message else @errorName(err);
    if (diag.pos) |pos| {
        setError("invalid {s}: {s} (position {d})", .{ what, message, pos + 1 });
    } else if (diag.line) |line| {
        setError("invalid {s}: {s} (line {d})", .{ what, message, line });
    } else if (diag.atom) |atom| {
        setError("invalid {s}: {s} (atom {d})", .{ what, message, atom + 1 });
    } else {
        setError("invalid {s}: {s}", .{ what, message });
    }
}

/// Finishes a call that filled `result`: its length, or -1.
fn done() i32 {
    return @intCast(result.items.len);
}

fn fail(comptime T: type) T {
    return switch (@typeInfo(T)) {
        .int => -1,
        .optional => null,
        .float => std.math.nan(f64),
        else => unreachable,
    };
}

fn resetResult() void {
    clearError();
    result.clearRetainingCapacity();
}

fn put(text: []const u8) Allocator.Error!void {
    try result.appendSlice(gpa, text);
}

fn print(comptime fmt: []const u8, args: anytype) Allocator.Error!void {
    try result.print(gpa, fmt, args);
}

/// Sets the result to `text` and returns its length.
fn textResult(text: []const u8) i32 {
    result.clearRetainingCapacity();
    result.appendSlice(gpa, text) catch {
        oom();
        return -1;
    };
    return done();
}

// ---------------------------------------------------------------------------
// Memory and buffers.

export fn zchem_alloc(n: usize) ?[*]u8 {
    const slice = gpa.alloc(u8, @max(n, 1)) catch return null;
    return slice.ptr;
}

export fn zchem_free(ptr: ?[*]u8, n: usize) void {
    const p = ptr orelse return;
    gpa.free(p[0..@max(n, 1)]);
}

export fn zchem_result_ptr() [*]const u8 {
    return result.items.ptr;
}

export fn zchem_result_len() usize {
    return result.items.len;
}

export fn zchem_error_ptr() [*]const u8 {
    return &error_buf;
}

export fn zchem_error_len() usize {
    return error_len;
}

/// Bit set of `feature_*`.
export fn zchem_features() u32 {
    return (if (full) feature_full else 0) | (if (with_mordred) feature_mordred else 0);
}

/// The energy of the last force-field call (NaN when there is none).
export fn zchem_last_energy() f64 {
    return last_energy;
}

/// Set by the last `zchem_mol_tautomers`: the enumeration hit a limit.
export fn zchem_last_flag() u32 {
    return last_flag;
}

// ---------------------------------------------------------------------------
// Options blob.

const Opts = struct {
    blob: []const u8,

    fn get(self: Opts, key: []const u8) ?[]const u8 {
        var it = std.mem.splitScalar(u8, self.blob, 0);
        while (it.next()) |k| {
            const v = it.next() orelse return null;
            if (std.mem.eql(u8, k, key)) return v;
        }
        return null;
    }

    fn flag(self: Opts, key: []const u8) bool {
        const v = self.get(key) orelse return false;
        return !(v.len == 0 or std.mem.eql(u8, v, "0") or std.mem.eql(u8, v, "false"));
    }

    fn float(self: Opts, key: []const u8) ?f64 {
        const v = self.get(key) orelse return null;
        return std.fmt.parseFloat(f64, v) catch null;
    }

    fn int(self: Opts, comptime T: type, key: []const u8) ?T {
        const v = self.get(key) orelse return null;
        return std.fmt.parseInt(T, v, 10) catch null;
    }
};

fn opts(ptr: ?[*]const u8, len: usize) Opts {
    return .{ .blob = if (ptr) |p| p[0..len] else "" };
}

// ---------------------------------------------------------------------------
// JSON helpers.

fn jsonString(text: []const u8) Allocator.Error!void {
    try result.append(gpa, '"');
    for (text) |c| switch (c) {
        '"' => try put("\\\""),
        '\\' => try put("\\\\"),
        '\n' => try put("\\n"),
        '\r' => try put("\\r"),
        '\t' => try put("\\t"),
        0...8, 11, 12, 14...31 => try print("\\u{x:0>4}", .{c}),
        else => try result.append(gpa, c),
    };
    try result.append(gpa, '"');
}

/// A number the way `Number()` reads it back; NaN and infinity are `null`.
fn jsonNumber(x: f64) Allocator.Error!void {
    if (std.math.isNan(x) or std.math.isInf(x)) return put("null");
    try print("{d}", .{x});
}

fn jsonKey(first: *bool, key: []const u8) Allocator.Error!void {
    if (!first.*) try result.append(gpa, ',');
    first.* = false;
    try jsonString(key);
    try result.append(gpa, ':');
}

// ---------------------------------------------------------------------------
// Compiled models, built on first use.

fn Lazy(comptime T: type) type {
    return struct {
        value: ?T = null,

        fn get(self: *@This()) Allocator.Error!*const T {
            if (self.value == null) self.value = try T.init(gpa);
            return &self.value.?;
        }
    };
}

var crippen_model: Lazy(zchem.crippen.Model) = .{};
var qed_model: Lazy(zchem.qed.Model) = .{};
var rdkit_calculator: Lazy(zchem.rdkit_descriptors.Calculator) = .{};
var pattern_generator: Lazy(fp.pattern.Generator) = .{};
var maccs_generator: Lazy(fp.maccs.Generator) = .{};
var feature_patterns: Lazy(fp.feature.Patterns) = .{};
var uncharger: Lazy(zchem.standardize.Uncharger) = .{};
var normalizer: Lazy(zchem.standardize.Normalizer) = .{};
var mordred_calculator: Lazy(zchem.mordred.Calculator) = .{};

const Pipeline = struct {
    standardizer: zchem.standardize.Standardizer,
    remover: zchem.standardize.FragmentRemover,

    fn init(allocator: Allocator) !Pipeline {
        var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
        errdefer standardizer.deinit();
        return .{ .standardizer = standardizer, .remover = try zchem.standardize.FragmentRemover.init(allocator, .{}) };
    }
};
var pipeline: Lazy(Pipeline) = .{};

// ---------------------------------------------------------------------------
// Molecules.

fn wrapMol(mol: Mol) ?*Mol {
    const handle = gpa.create(Mol) catch {
        var m = mol;
        m.deinit();
        oom();
        return null;
    };
    handle.* = mol;
    return handle;
}

/// Flags: 1 reads the SMILES as RDKit writes it (lone-pair centres with a
/// ring-closure digit), 2 skips sanitization.
export fn zchem_mol_from_smiles(text: [*]const u8, len: usize, flags: u32) ?*Mol {
    clearError();
    var diag: zchem.Diagnostic = .{};
    const mol = zchem.parseSmiles(gpa, text[0..len], .{
        .diagnostic = &diag,
        .smiles_dialect = if (flags & 1 != 0) .rdkit else .opensmiles,
        .sanitize = flags & 2 == 0,
    }) catch |err| {
        inputError(err, "SMILES", diag);
        return null;
    };
    return wrapMol(mol);
}

export fn zchem_mol_from_molblock(text: [*]const u8, len: usize, flags: u32) ?*Mol {
    clearError();
    var diag: zchem.Diagnostic = .{};
    const mol = zchem.parseMolfile(gpa, text[0..len], .{ .diagnostic = &diag, .sanitize = flags & 2 == 0 }) catch |err| {
        inputError(err, "Molfile", diag);
        return null;
    };
    return wrapMol(mol);
}

export fn zchem_mol_from_bytes(bytes: [*]const u8, len: usize) ?*Mol {
    clearError();
    const mol = zchem.serialize.read(gpa, bytes[0..len]) catch |err| {
        switch (err) {
            error.OutOfMemory => oom(),
            error.InvalidFormat => setError("not a serialized molecule, or one from a newer version", .{}),
            error.Corrupt => setError("serialized molecule is damaged", .{}),
        }
        return null;
    };
    return wrapMol(mol);
}

export fn zchem_mol_clone(handle: *const Mol) ?*Mol {
    clearError();
    const mol = handle.clone(gpa) catch {
        oom();
        return null;
    };
    return wrapMol(mol);
}

export fn zchem_mol_free(handle: ?*Mol) void {
    const h = handle orelse return;
    h.deinit();
    gpa.destroy(h);
}

export fn zchem_mol_num_atoms(handle: *const Mol) u32 {
    return handle.numAtoms();
}

export fn zchem_mol_num_bonds(handle: *const Mol) u32 {
    return handle.numBonds();
}

/// Flags as in the C interface: 1 not canonical, 2 not isomeric, 4 CXSMILES
/// without coordinates and radicals, 8 CXSMILES with everything.
export fn zchem_mol_to_smiles(handle: *Mol, flags: u32) i32 {
    resetResult();
    const text = zchem.writeSmiles(gpa, handle, .{
        .canonical = flags & 1 == 0,
        .isomeric = flags & 2 == 0,
        .cx = flags & (4 | 8) != 0,
        .cx_fields = if (flags & 8 != 0) .{} else .{ .coords = false, .radicals = false },
    }) catch {
        oom();
        return -1;
    };
    defer gpa.free(text);
    return textResult(text);
}

/// Flags: 1 V3000, 2 do not generate coordinates when there are none.
export fn zchem_mol_to_molblock(handle: *Mol, flags: u32) i32 {
    resetResult();
    const text = zchem.writeMolfile(gpa, handle, .{
        .force_v3000 = flags & 1 != 0,
        .generate_coords = flags & 2 == 0,
    }) catch |err| {
        switch (err) {
            error.OutOfMemory => oom(),
            else => setError("molecule cannot be written as a Molfile: {s}", .{@errorName(err)}),
        }
        return -1;
    };
    defer gpa.free(text);
    return textResult(text);
}

export fn zchem_mol_to_bytes(handle: *const Mol) i32 {
    resetResult();
    const bytes = zchem.serialize.write(gpa, handle) catch {
        oom();
        return -1;
    };
    defer gpa.free(bytes);
    return textResult(bytes);
}

/// `[{"atomic_num":6,...}, ...]` for every atom.
export fn zchem_mol_atoms(handle: *const Mol) i32 {
    resetResult();
    writeAtoms(handle) catch {
        oom();
        return -1;
    };
    return done();
}

fn writeAtoms(mol: *const Mol) Allocator.Error!void {
    try result.append(gpa, '[');
    for (mol.atoms.items, 0..) |a, i| {
        if (i > 0) try result.append(gpa, ',');
        try print("{{\"atomic_num\":{d},\"formal_charge\":{d},\"isotope\":{d},\"hydrogens\":{d},\"radical_electrons\":{d},\"is_aromatic\":{},\"degree\":{d},\"atom_map\":{d}}}", .{
            a.atomic_num,            a.formal_charge,     a.isotope,
            a.totalHs(),             a.radical_electrons, a.is_aromatic,
            mol.degree(@intCast(i)), a.atom_map,
        });
    }
    try result.append(gpa, ']');
}

export fn zchem_mol_bonds(handle: *const Mol) i32 {
    resetResult();
    writeBonds(handle) catch {
        oom();
        return -1;
    };
    return done();
}

fn writeBonds(mol: *const Mol) Allocator.Error!void {
    try result.append(gpa, '[');
    for (mol.bonds.items, 0..) |b, i| {
        if (i > 0) try result.append(gpa, ',');
        try print("{{\"begin\":{d},\"end\":{d},\"order\":{d},\"is_aromatic\":{}}}", .{ b.begin, b.end, @intFromEnum(b.order), b.is_aromatic });
    }
    try result.append(gpa, ']');
}

/// `{"dim":2,"coords":[[x,y,z],...]}`, or `null` without coordinates.
export fn zchem_mol_coords(handle: *const Mol) i32 {
    resetResult();
    writeCoords(handle) catch {
        oom();
        return -1;
    };
    return done();
}

fn writeCoords(mol: *const Mol) Allocator.Error!void {
    const coords = mol.coords orelse return put("null");
    try print("{{\"dim\":{d},\"coords\":[", .{@as(u8, if (mol.coords_3d) 3 else 2)});
    for (coords, 0..) |c, i| {
        if (i > 0) try result.append(gpa, ',');
        try result.append(gpa, '[');
        for (c, 0..) |x, k| {
            if (k > 0) try result.append(gpa, ',');
            try jsonNumber(x);
        }
        try result.append(gpa, ']');
    }
    try put("]}");
}

export fn zchem_mol_compute_2d_coords(handle: *Mol) i32 {
    clearError();
    _ = zchem.compute2DCoords(gpa, handle, .{}) catch {
        oom();
        return -1;
    };
    return 0;
}

export fn zchem_mol_add_hs(handle: *Mol) i32 {
    clearError();
    zchem.hydrogens.addHs(handle) catch {
        oom();
        return -1;
    };
    return 0;
}

fn labelChar(label: zchem.cip.Label) u8 {
    return switch (label) {
        .none => ' ',
        .unknown => '?',
        .R => 'R',
        .S => 'S',
        .r => 'r',
        .s => 's',
        .E => 'E',
        .Z => 'Z',
        .seq_trans => 'e',
        .seq_cis => 'z',
        .M => 'M',
        .P => 'P',
        .m => 'm',
        .p => 'p',
    };
}

/// `{"atoms":{"3":"R"},"bonds":{"4":"E"}}`: the CIP labels that exist.
export fn zchem_mol_cip_labels(handle: *Mol) i32 {
    resetResult();
    var labels = zchem.cip.assign(gpa, handle, .{}) catch {
        oom();
        return -1;
    };
    defer labels.deinit();
    writeLabels(labels) catch {
        oom();
        return -1;
    };
    return done();
}

fn writeLabels(labels: anytype) Allocator.Error!void {
    try put("{\"atoms\":{");
    var first = true;
    for (labels.atoms, 0..) |label, i| {
        const c = labelChar(label);
        if (c == ' ') continue;
        if (!first) try result.append(gpa, ',');
        first = false;
        try print("\"{d}\":\"{c}\"", .{ i, c });
    }
    try put("},\"bonds\":{");
    first = true;
    for (labels.bonds, 0..) |label, i| {
        const c = labelChar(label);
        if (c == ' ') continue;
        if (!first) try result.append(gpa, ',');
        first = false;
        try print("\"{d}\":\"{c}\"", .{ i, c });
    }
    try put("}}");
}

// ---------------------------------------------------------------------------
// SVG.

/// Options (all optional): `width`, `height`, `bond_length`, `padding`,
/// `legend`, `highlight` (SMARTS: every atom of every match),
/// `highlight_atoms` (comma-separated indices), `highlight_color`,
/// `background`, `color`, `no_element_colors`, `atom_indices`,
/// `bond_indices`, `stereo_labels`, `methyl`, `no_maps`, `wavy`.
export fn zchem_mol_to_svg(handle: *Mol, opt_ptr: ?[*]const u8, opt_len: usize) i32 {
    resetResult();
    const o = opts(opt_ptr, opt_len);
    var arena_state = std.heap.ArenaAllocator.init(gpa);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var options: zchem.svg.Options = .{};
    if (o.float("bond_length")) |v| options.bond_length = v;
    if (o.float("padding")) |v| options.padding = v;
    if (o.float("width")) |v| options.width = v;
    if (o.float("height")) |v| options.height = v;
    if (o.get("legend")) |v| {
        if (v.len > 0) options.legend = v;
    }
    if (o.get("highlight_color")) |v| options.highlight_color = v;
    if (o.get("background")) |v| options.background = v;
    if (o.get("color")) |v| options.color = v;
    if (o.flag("no_element_colors")) {
        options.element_colors = false;
        if (o.get("color") == null) options.color = "currentColor";
    }
    options.atom_indices = o.flag("atom_indices");
    options.bond_indices = o.flag("bond_indices");
    if (o.flag("stereo_labels")) {
        options.stereo_labels = true;
        options.stereo_group_labels = true;
    }
    options.label_terminal_carbons = o.flag("methyl");
    if (o.flag("no_maps")) options.atom_map_numbers = false;
    options.wavy_unspecified = o.flag("wavy");

    if (o.get("highlight")) |pattern| {
        if (pattern.len > 0) {
            var diag: zchem.Diagnostic = .{};
            var query = zchem.parseSmarts(gpa, pattern, .{ .diagnostic = &diag }) catch |err| {
                inputError(err, "SMARTS", diag);
                return -1;
            };
            defer query.deinit();
            const matches = zchem.getSubstructMatches(arena, handle, &query, .{}) catch {
                oom();
                return -1;
            };
            options.highlight_atoms = matches.atoms;
        }
    }
    if (o.get("highlight_atoms")) |list| {
        var atoms: std.ArrayList(zchem.AtomIdx) = .empty;
        var it = std.mem.tokenizeScalar(u8, list, ',');
        while (it.next()) |field| {
            const idx = std.fmt.parseInt(zchem.AtomIdx, field, 10) catch continue;
            if (idx < handle.numAtoms()) atoms.append(arena, idx) catch {
                oom();
                return -1;
            };
        }
        options.highlight_atoms = atoms.items;
    }

    const text = zchem.svg.write(gpa, handle, options) catch {
        oom();
        return -1;
    };
    defer gpa.free(text);
    return textResult(text);
}

// ---------------------------------------------------------------------------
// Descriptors.

/// The basic descriptors as an object, under the column names of
/// `zchem desc`.
export fn zchem_mol_descriptors(handle: *Mol) i32 {
    resetResult();
    var arena_state = std.heap.ArenaAllocator.init(gpa);
    defer arena_state.deinit();
    basicDescriptors(arena_state.allocator(), handle) catch |err| {
        if (error_len == 0) {
            if (err == error.OutOfMemory) oom() else setError("descriptors failed: {s}", .{@errorName(err)});
        }
        return -1;
    };
    return done();
}

fn basicDescriptors(a: Allocator, m: *Mol) !void {
    const d = try zchem.descriptors.calcAll(a, m);
    const crippen = try crippen_model.get();
    const c = try crippen.calc(a, m);
    const topo = zchem.topological;
    const k = d.ring_kinds;
    var first = true;
    try result.append(gpa, '{');
    inline for (.{
        .{ "mol_weight", d.mol_weight },
        .{ "exact_mass", d.exact_mass },
        .{ "formal_charge", d.formal_charge },
        .{ "heavy_atoms", d.heavy_atoms },
        .{ "heteroatoms", d.heteroatoms },
        .{ "rings", d.rings },
        .{ "aromatic_rings", d.aromatic_rings },
        .{ "rotatable_bonds", d.rotatable_bonds },
        .{ "h_bond_donors", d.h_bond_donors },
        .{ "h_bond_acceptors", d.h_bond_acceptors },
        .{ "lipinski_donors", d.lipinski_donors },
        .{ "lipinski_acceptors", d.lipinski_acceptors },
        .{ "fraction_csp3", d.fraction_csp3 },
        .{ "stereocenters", d.stereocenters },
        .{ "unspecified_stereocenters", d.unspecified_stereocenters },
        .{ "tpsa", d.tpsa },
        .{ "crippen_logp", c.logp },
        .{ "crippen_mr", c.mr },
        .{ "amide_bonds", d.amide_bonds },
        .{ "spiro_atoms", d.spiro_atoms },
        .{ "bridgehead_atoms", d.bridgehead_atoms },
        .{ "saturated_rings", k.saturated },
        .{ "aliphatic_rings", k.aliphatic },
        .{ "aromatic_heterocycles", k.aromatic_heterocycles },
        .{ "aromatic_carbocycles", k.aromatic_carbocycles },
        .{ "saturated_heterocycles", k.saturated_heterocycles },
        .{ "saturated_carbocycles", k.saturated_carbocycles },
        .{ "aliphatic_heterocycles", k.aliphatic_heterocycles },
        .{ "aliphatic_carbocycles", k.aliphatic_carbocycles },
        .{ "heterocycles", k.heterocycles },
        .{ "valence_electrons", d.valence_electrons },
        .{ "radical_electrons", d.radical_electrons },
        .{ "heavy_atom_mol_weight", d.heavy_atom_mol_weight },
    }) |entry| {
        try jsonKey(&first, entry[0]);
        try jsonNumber(num(entry[1]));
    }
    try jsonKey(&first, "formula");
    try jsonString(d.formula);
    try jsonKey(&first, "balaban_j");
    try jsonNumber(try topo.balabanJ(a, m));
    try jsonKey(&first, "bertz_ct");
    try jsonNumber(try topo.bertzCT(a, m));
    try jsonKey(&first, "chi0");
    try jsonNumber(topo.chi0(m));
    try jsonKey(&first, "chi1");
    try jsonNumber(topo.chi1(m));
    inline for (.{ "chi0v", "chi1v", "chi2v", "chi3v", "chi4v" }, 0..) |name, order| {
        try jsonKey(&first, name);
        try jsonNumber(try topo.chiV(a, m, order));
    }
    inline for (.{ "chi0n", "chi1n", "chi2n", "chi3n", "chi4n" }, 0..) |name, order| {
        try jsonKey(&first, name);
        try jsonNumber(try topo.chiN_(a, m, order));
    }
    try jsonKey(&first, "kappa1");
    try jsonNumber(try topo.kappa1(a, m));
    try jsonKey(&first, "kappa2");
    try jsonNumber(try topo.kappa2(a, m));
    try jsonKey(&first, "kappa3");
    try jsonNumber(try topo.kappa3(a, m));
    try jsonKey(&first, "hall_kier_alpha");
    try jsonNumber(try topo.hallKierAlpha(a, m));
    try jsonKey(&first, "qed");
    try jsonNumber(try (try qed_model.get()).calc(a, m, crippen, zchem.qed.weights_mean));
    try jsonKey(&first, "labute_asa");
    try jsonNumber(try zchem.surface.labuteAsa(a, m));
    const vsa = try zchem.surface.vsa(a, m, crippen);
    for (vsa.peoe, 1..) |v, i| {
        try result.append(gpa, ',');
        try print("\"peoe_vsa{d}\":", .{i});
        try jsonNumber(v);
    }
    for (vsa.smr, 1..) |v, i| {
        try result.append(gpa, ',');
        try print("\"smr_vsa{d}\":", .{i});
        try jsonNumber(v);
    }
    for (vsa.slogp, 1..) |v, i| {
        try result.append(gpa, ',');
        try print("\"slogp_vsa{d}\":", .{i});
        try jsonNumber(v);
    }
    try result.append(gpa, '}');
}

fn num(x: anytype) f64 {
    return switch (@typeInfo(@TypeOf(x))) {
        .float, .comptime_float => x,
        else => @floatFromInt(x),
    };
}

/// All 217 descriptors of RDKit's `Descriptors.CalcMolDescriptors` as an
/// object under RDKit's names (`null` where RDKit has none).
export fn zchem_mol_descriptors_rdkit(handle: *Mol) i32 {
    resetResult();
    if (!full) {
        unavailable("the RDKit descriptor list");
        return -1;
    }
    return rdkitDescriptors(handle);
}

fn rdkitDescriptors(handle: *Mol) i32 {
    const calculator = rdkit_calculator.get() catch {
        oom();
        return -1;
    };
    const values = gpa.alloc(f64, zchem.rdkit_descriptors.names.len) catch {
        oom();
        return -1;
    };
    defer gpa.free(values);
    calculator.calc(gpa, handle, values) catch {
        oom();
        return -1;
    };
    result.append(gpa, '{') catch {
        oom();
        return -1;
    };
    for (zchem.rdkit_descriptors.names, values, 0..) |name, x, i| {
        (blk: {
            if (i > 0) result.append(gpa, ',') catch |e| break :blk e;
            jsonString(name) catch |e| break :blk e;
            result.append(gpa, ':') catch |e| break :blk e;
            jsonNumber(x) catch |e| break :blk e;
        }) catch {
            oom();
            return -1;
        };
    }
    result.append(gpa, '}') catch {
        oom();
        return -1;
    };
    return done();
}

export fn zchem_mol_formula(handle: *const Mol) i32 {
    resetResult();
    const text = zchem.descriptors.formula(gpa, handle) catch {
        oom();
        return -1;
    };
    defer gpa.free(text);
    return textResult(text);
}

/// The names of mordred's 2D descriptors as a JSON array.
export fn zchem_mordred_names() i32 {
    resetResult();
    if (!with_mordred) {
        unavailable("mordred");
        return -1;
    }
    return mordredNames();
}

fn mordredNames() i32 {
    put("[") catch {
        oom();
        return -1;
    };
    for (zchem.mordred.names, 0..) |name, i| {
        (blk: {
            if (i > 0) result.append(gpa, ',') catch |e| break :blk e;
            jsonString(name) catch |e| break :blk e;
        }) catch {
            oom();
            return -1;
        };
    }
    put("]") catch {
        oom();
        return -1;
    };
    return done();
}

/// mordred's 2D descriptors as a JSON array of numbers (`null` for missing
/// ones), in the order of `zchem_mordred_names`.
export fn zchem_mol_mordred(handle: *Mol) i32 {
    resetResult();
    if (!with_mordred) {
        unavailable("mordred");
        return -1;
    }
    return mordredValues(handle);
}

fn mordredValues(handle: *Mol) i32 {
    const calculator = mordred_calculator.get() catch {
        oom();
        return -1;
    };
    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    const values = calculator.calcAll(arena.allocator(), handle) catch {
        oom();
        return -1;
    };
    put("[") catch {
        oom();
        return -1;
    };
    for (values, 0..) |v, i| {
        (blk: {
            if (i > 0) result.append(gpa, ',') catch |e| break :blk e;
            jsonNumber(v.get() orelse std.math.nan(f64)) catch |e| break :blk e;
        }) catch {
            oom();
            return -1;
        };
    }
    put("]") catch {
        oom();
        return -1;
    };
    return done();
}

// ---------------------------------------------------------------------------
// Substructure search.

export fn zchem_query_from_smarts(text: [*]const u8, len: usize) ?*Query {
    clearError();
    var diag: zchem.Diagnostic = .{};
    const query = zchem.parseSmarts(gpa, text[0..len], .{ .diagnostic = &diag }) catch |err| {
        inputError(err, "SMARTS", diag);
        return null;
    };
    return wrapQuery(query);
}

export fn zchem_query_from_mol(handle: *const Mol) ?*Query {
    clearError();
    const query = zchem.queryFromMol(gpa, handle) catch {
        oom();
        return null;
    };
    return wrapQuery(query);
}

fn wrapQuery(query: Query) ?*Query {
    const handle = gpa.create(Query) catch {
        var q = query;
        q.deinit();
        oom();
        return null;
    };
    handle.* = query;
    return handle;
}

export fn zchem_query_free(handle: ?*Query) void {
    const h = handle orelse return;
    h.deinit();
    gpa.destroy(h);
}

export fn zchem_query_num_atoms(handle: *const Query) u32 {
    return handle.numAtoms();
}

/// 0 when the text is a SMARTS pattern, -1 (with the message) otherwise.
export fn zchem_smarts_validate(text: [*]const u8, len: usize) i32 {
    clearError();
    var diag: zchem.Diagnostic = .{};
    var query = zchem.parseSmarts(gpa, text[0..len], .{ .diagnostic = &diag }) catch |err| {
        inputError(err, "SMARTS", diag);
        return -1;
    };
    query.deinit();
    return 0;
}

/// Flags: 1 use chirality, 2 count every mapping, not only unique atom sets.
fn matchOptions(flags: u32, max_matches: usize) zchem.MatchOptions {
    return .{
        .use_chirality = flags & 1 != 0,
        .uniquify = flags & 2 == 0,
        .max_matches = max_matches,
    };
}

export fn zchem_has_substruct_match(handle: *Mol, query: *const Query, flags: u32) i32 {
    clearError();
    const found = zchem.hasSubstructMatch(gpa, handle, query, matchOptions(flags, 1)) catch {
        oom();
        return -1;
    };
    return @intFromBool(found);
}

/// The matches as a JSON array of arrays of atom indices (one entry per
/// query atom).
export fn zchem_substruct_matches(handle: *Mol, query: *const Query, flags: u32, max_matches: u32) i32 {
    resetResult();
    var matches = zchem.getSubstructMatches(gpa, handle, query, matchOptions(flags, if (max_matches == 0) std.math.maxInt(usize) else max_matches)) catch {
        oom();
        return -1;
    };
    defer matches.deinit();
    (blk: {
        result.append(gpa, '[') catch |e| break :blk e;
        for (0..matches.len()) |i| {
            if (i > 0) result.append(gpa, ',') catch |e| break :blk e;
            result.append(gpa, '[') catch |e| break :blk e;
            for (matches.get(i), 0..) |atom, k| {
                if (k > 0) result.append(gpa, ',') catch |e| break :blk e;
                print("{d}", .{atom}) catch |e| break :blk e;
            }
            result.append(gpa, ']') catch |e| break :blk e;
        }
        result.append(gpa, ']') catch |e| break :blk e;
    }) catch {
        oom();
        return -1;
    };
    return done();
}

// ---------------------------------------------------------------------------
// Fingerprints.

const FingerprintType = enum(u32) {
    morgan = 0,
    rdkit = 1,
    pattern = 2,
    maccs = 3,
    atom_pair = 4,
    torsion = 5,
    feature_morgan = 6,
};
const fp_chirality_flag = 0x100;
const max_fp_bits = 1 << 24;

fn fingerprintBytes(kind: FingerprintType, n_bits: u32) usize {
    if (kind == .maccs) return (fp.maccs.Bits.bit_count + 7) / 8;
    if (n_bits == 0 or n_bits > max_fp_bits) return 0;
    return (n_bits + 7) / 8;
}

/// A fingerprint as raw bytes in the result (bit i is bit i % 8 of byte
/// i / 8). `kind_and_flags` is the type, or-ed with 0x100 for chirality.
export fn zchem_mol_fingerprint(handle: *Mol, kind_and_flags: u32, param: u32, n_bits: u32) i32 {
    resetResult();
    if (!full) {
        unavailable("fingerprints");
        return -1;
    }
    return fingerprint(handle, kind_and_flags, param, n_bits);
}

fn fingerprint(handle: *Mol, kind_and_flags: u32, param: u32, n_bits: u32) i32 {
    const chirality = kind_and_flags & fp_chirality_flag != 0;
    const kind = kind_and_flags & ~@as(u32, fp_chirality_flag);
    const t = std.enums.fromInt(FingerprintType, kind) orelse {
        setError("unknown fingerprint type {d}", .{kind});
        return -1;
    };
    const n_bytes = fingerprintBytes(t, n_bits);
    if (n_bytes == 0) {
        setError("fingerprint size must be between 1 and {d} bits", .{max_fp_bits});
        return -1;
    }
    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    const a = arena.allocator();
    fingerprintInto(a, handle, t, chirality, param, n_bits, n_bytes) catch |err| {
        if (error_len == 0) {
            if (err == error.OutOfMemory) oom() else setError("fingerprint failed: {s}", .{@errorName(err)});
        }
        return -1;
    };
    return done();
}

fn fingerprintInto(a: Allocator, mol: *Mol, t: FingerprintType, chirality: bool, param: u32, n_bits: u32, n_bytes: usize) !void {
    var words: []u64 = undefined;
    if (t == .maccs) {
        const keys = try (try maccs_generator.get()).bits(a, mol);
        words = @constCast(&keys.words);
        return storeBits(words, n_bytes);
    }
    words = try a.alloc(u64, fp.wordCount(n_bits));
    switch (t) {
        .morgan => try fp.morganBits(a, mol, .{ .radius = param, .include_chirality = chirality }, n_bits, words),
        .feature_morgan => {
            const patterns = try feature_patterns.get();
            try fp.morganBits(a, mol, .{
                .radius = param,
                .features = true,
                .feature_patterns = patterns,
                .include_chirality = chirality,
            }, n_bits, words);
        },
        .atom_pair => try fp.atom_pair.bits(a, mol, .{ .include_chirality = chirality }, n_bits, words),
        .torsion => try fp.torsion.bits(a, mol, .{ .include_chirality = chirality }, n_bits, words),
        .rdkit => {
            if (param == 0) {
                setError("path length must be at least 1", .{});
                return error.Invalid;
            }
            try fp.rdkit.bits(a, mol, .{ .max_path = param }, n_bits, words);
        },
        .pattern => try (try pattern_generator.get()).bits(a, mol, n_bits, words),
        .maccs => unreachable,
    }
    try storeBits(words, n_bytes);
}

fn storeBits(words: []const u64, n_bytes: usize) !void {
    try result.ensureTotalCapacity(gpa, n_bytes);
    for (0..n_bytes) |i| result.appendAssumeCapacity(@truncate(words[i / 8] >> @intCast(8 * (i % 8))));
}

/// The pattern-fingerprint screen of a query (bits a molecule must have to
/// match it), as raw bytes.
export fn zchem_query_screen(query: *const Query, n_bits: u32) i32 {
    resetResult();
    if (!full) {
        unavailable("fingerprints");
        return -1;
    }
    return queryScreen(query, n_bits);
}

fn queryScreen(query: *const Query, n_bits: u32) i32 {
    const n_bytes = fingerprintBytes(.pattern, n_bits);
    if (n_bytes == 0) {
        setError("fingerprint size must be between 1 and {d} bits", .{max_fp_bits});
        return -1;
    }
    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    const a = arena.allocator();
    (blk: {
        const generator = pattern_generator.get() catch |e| break :blk e;
        const words = a.alloc(u64, fp.wordCount(n_bits)) catch |e| break :blk e;
        fp.pattern.QueryScreen.bits(generator, a, query, n_bits, words, null) catch |e| break :blk e;
        storeBits(words, n_bytes) catch |e| break :blk e;
    }) catch {
        oom();
        return -1;
    };
    return done();
}

const BitCounts = struct { a: u64 = 0, b: u64 = 0, both: u64 = 0 };

fn bitCounts(a: [*]const u8, b: [*]const u8, len: usize) BitCounts {
    var counts: BitCounts = .{};
    for (a[0..len], b[0..len]) |x, y| {
        counts.a += @popCount(x);
        counts.b += @popCount(y);
        counts.both += @popCount(x & y);
    }
    return counts;
}

export fn zchem_tanimoto(a: [*]const u8, b: [*]const u8, len: usize) f64 {
    const c = bitCounts(a, b, len);
    const either = c.a + c.b - c.both;
    if (either == 0) return 0;
    return @as(f64, @floatFromInt(c.both)) / @as(f64, @floatFromInt(either));
}

export fn zchem_dice(a: [*]const u8, b: [*]const u8, len: usize) f64 {
    const c = bitCounts(a, b, len);
    if (c.a + c.b == 0) return 0;
    return 2.0 * @as(f64, @floatFromInt(c.both)) / @as(f64, @floatFromInt(c.a + c.b));
}

export fn zchem_bits_subset(sub: [*]const u8, super: [*]const u8, len: usize) i32 {
    for (sub[0..len], super[0..len]) |x, y| {
        if (x & ~y != 0) return 0;
    }
    return 1;
}

// ---------------------------------------------------------------------------
// Standardization.

fn standardizeError(err: anyerror) void {
    switch (err) {
        error.OutOfMemory => oom(),
        else => setError("molecule cannot be standardized: {s}", .{@errorName(err)}),
    }
}

const StandardizeOp = enum(u32) {
    cleanup = 0,
    disconnect_metals = 1,
    reionize = 2,
    remove_fragments = 3,
    canonical_tautomer = 4,
    fragment_parent = 5,
    charge_parent = 6,
    isotope_parent = 7,
    stereo_parent = 8,
    tautomer_parent = 9,
    super_parent = 10,
    uncharge = 11,
    uncharge_force = 12,
    normalize = 13,
    largest_fragment = 14,
    murcko_scaffold = 15,
    generic_scaffold = 16,
};
const standardize_skip_cleanup: u32 = 0x100;

/// One step of RDKit's `rdMolStandardize`, a parent, or a related
/// transformation (see `StandardizeOp`), as a new molecule.
export fn zchem_mol_standardize(handle: *const Mol, which: u32) ?*Mol {
    clearError();
    if (!full) {
        unavailable("standardization");
        return null;
    }
    return standardize(handle, which);
}

fn standardize(handle: *const Mol, which: u32) ?*Mol {
    const op = std.enums.fromInt(StandardizeOp, which & 0xff) orelse {
        setError("unknown standardization {d}", .{which & 0xff});
        return null;
    };
    const skip = which & standardize_skip_cleanup != 0;
    const models = pipeline.get() catch {
        oom();
        return null;
    };
    const st = &models.standardizer;
    const mol = (switch (op) {
        .cleanup => st.cleanup(gpa, handle),
        .disconnect_metals => st.metal_disconnector.disconnect(gpa, handle),
        .reionize => st.reionizer.reionize(gpa, handle, .{}),
        .remove_fragments => models.remover.remove(gpa, handle),
        .canonical_tautomer => st.tautomer_enumerator.canonicalize(gpa, handle),
        .fragment_parent => st.parent(gpa, handle, .fragment, skip),
        .charge_parent => st.parent(gpa, handle, .charge, skip),
        .isotope_parent => st.parent(gpa, handle, .isotope, skip),
        .stereo_parent => st.parent(gpa, handle, .stereo, skip),
        .tautomer_parent => st.parent(gpa, handle, .tautomer, skip),
        .super_parent => st.parent(gpa, handle, .super, skip),
        .uncharge, .uncharge_force => blk: {
            const model = uncharger.get() catch break :blk error.OutOfMemory;
            break :blk model.uncharge(gpa, handle, .{ .force = op == .uncharge_force });
        },
        .normalize => blk: {
            const model = normalizer.get() catch break :blk error.OutOfMemory;
            break :blk model.normalize(gpa, handle);
        },
        .largest_fragment => zchem.standardize.largestFragment(gpa, handle, .{}),
        .murcko_scaffold, .generic_scaffold => blk: {
            var copy = handle.clone(gpa) catch break :blk error.OutOfMemory;
            defer copy.deinit();
            var scaffold = zchem.scaffold.murckoScaffold(gpa, &copy) catch |e| break :blk e;
            if (op == .murcko_scaffold) break :blk scaffold;
            defer scaffold.deinit();
            break :blk zchem.scaffold.genericScaffold(gpa, &scaffold);
        },
    }) catch |err| {
        standardizeError(err);
        return null;
    };
    return wrapMol(mol);
}

/// The connected components as molecules: their handles, as u32 values, in
/// the result (4 bytes each). Returns the count.
export fn zchem_mol_fragments(handle: *const Mol) i32 {
    resetResult();
    if (!full) {
        unavailable("standardization");
        return -1;
    }
    const frags = zchem.standardize.fragments(gpa, handle) catch {
        oom();
        return -1;
    };
    defer gpa.free(frags);
    return storeMols(frags);
}

/// Wraps molecules and stores their handles in the result; the count.
fn storeMols(mols: []Mol) i32 {
    for (mols, 0..) |m, i| {
        const h = wrapMol(m) orelse {
            for (mols[i + 1 ..]) |*rest| rest.deinit();
            freeStoredHandles();
            return -1;
        };
        result.appendSlice(gpa, std.mem.asBytes(&@as(u32, @intFromPtr(h)))) catch {
            zchem_mol_free(h);
            for (mols[i + 1 ..]) |*rest| rest.deinit();
            freeStoredHandles();
            oom();
            return -1;
        };
    }
    return @intCast(mols.len);
}

fn freeStoredHandles() void {
    var i: usize = 0;
    while (i + 4 <= result.items.len) : (i += 4) {
        const addr = std.mem.readInt(u32, result.items[i..][0..4], .little);
        zchem_mol_free(@ptrFromInt(addr));
    }
    result.clearRetainingCapacity();
}

/// The tautomers of RDKit's `TautomerEnumerator`, as handles in the result
/// (4 bytes each); `zchem_last_flag` tells when a limit cut the enumeration
/// short. Returns the count.
export fn zchem_mol_tautomers(handle: *const Mol) i32 {
    resetResult();
    last_flag = 0;
    if (!full) {
        unavailable("standardization");
        return -1;
    }
    const models = pipeline.get() catch {
        oom();
        return -1;
    };
    var found = models.standardizer.tautomer_enumerator.enumerate(gpa, handle) catch |err| {
        standardizeError(err);
        return -1;
    };
    defer found.deinit();
    last_flag = @intFromBool(found.status != .completed);
    var n: i32 = 0;
    for (found.tautomers) |*t| {
        const copy = t.clone(gpa) catch {
            freeStoredHandles();
            oom();
            return -1;
        };
        var one = [_]Mol{copy};
        if (storeMols(&one) < 0) {
            freeStoredHandles();
            return -1;
        }
        n += 1;
    }
    return n;
}

export fn zchem_mol_remove_stereo(handle: *Mol) i32 {
    clearError();
    zchem.standardize.removeStereo(handle) catch {
        oom();
        return -1;
    };
    return 0;
}

export fn zchem_mol_remove_isotopes(handle: *Mol) i32 {
    clearError();
    zchem.standardize.removeIsotopes(gpa, handle) catch |err| {
        standardizeError(err);
        return -1;
    };
    return 0;
}

// ---------------------------------------------------------------------------
// 3D.

/// A 3D conformer as a new molecule with explicit hydrogens. Options:
/// `seed`, `conformers`, `no_optimize`. The UFF energy is in
/// `zchem_last_energy` (NaN without optimization).
export fn zchem_mol_embed(handle: *const Mol, opt_ptr: ?[*]const u8, opt_len: usize) ?*Mol {
    clearError();
    last_energy = std.math.nan(f64);
    if (!full) {
        unavailable("3D embedding");
        return null;
    }
    return embed(handle, opts(opt_ptr, opt_len));
}

fn embed(handle: *const Mol, o: Opts) ?*Mol {
    var info: zchem.embed.Diagnostic = .{};
    const mol = zchem.embed.embed(gpa, handle, .{
        .seed = o.int(u64, "seed") orelse 42,
        .conformers = @max(o.int(u32, "conformers") orelse 1, 1),
        .optimize = !o.flag("no_optimize"),
        .diagnostic = &info,
    }) catch |err| {
        switch (err) {
            error.OutOfMemory => oom(),
            error.EmbedFailed => setError("no 3D conformer found in {d} attempts", .{info.attempts}),
        }
        return null;
    };
    last_energy = if (info.optimized) info.energy else std.math.nan(f64);
    return wrapMol(mol);
}

fn uffError(err: zchem.forcefield.uff.Error) void {
    switch (err) {
        error.OutOfMemory => oom(),
        error.NoCoordinates => setError("the molecule has no 3D coordinates", .{}),
        error.UnsupportedBond => setError("UFF has no parameters for a zero-order bond", .{}),
    }
}

/// The UFF energy of the 3D coordinates, in `zchem_last_energy`; 0 or -1.
export fn zchem_mol_uff_energy(handle: *Mol) i32 {
    clearError();
    last_energy = std.math.nan(f64);
    if (!full) {
        unavailable("force fields");
        return -1;
    }
    if (!handle.coords_3d) {
        uffError(error.NoCoordinates);
        return -1;
    }
    last_energy = zchem.forcefield.uff.energy(gpa, handle, .{}) catch |err| {
        uffError(err);
        return -1;
    };
    return 0;
}

/// Optimizes the 3D coordinates with UFF: 0 converged, 1 not converged, -1
/// failed. The final energy is in `zchem_last_energy`.
export fn zchem_mol_uff_optimize(handle: *Mol, max_iterations: u32) i32 {
    clearError();
    last_energy = std.math.nan(f64);
    if (!full) {
        unavailable("force fields");
        return -1;
    }
    if (!handle.coords_3d) {
        uffError(error.NoCoordinates);
        return -1;
    }
    const finished = zchem.forcefield.uff.optimize(gpa, handle, .{ .max_iterations = max_iterations }) catch |err| {
        uffError(err);
        return -1;
    };
    last_energy = finished.energy;
    return if (finished.converged) 0 else 1;
}
