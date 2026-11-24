//! `zchem scaffold-tree`, `zchem rings` and `zchem ifg`: scaffold trees, ring
//! analysis and functional groups from the command line.

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");

const scaffold_tree = zchem.scaffold_tree;

pub const usage_text =
    \\Usage:
    \\  zchem scaffold-tree [--tree] [--rule7] [--smiles-dialect D] [FILE.smi]
    \\  zchem rings [--pucker] [--smiles-dialect D] [FILE]
    \\  zchem ifg [--table] [--smiles-dialect D] [FILE.smi]
    \\
    \\Input is one SMILES per line, the text after it is the name ("-" or no
    \\file: standard input). Lines that do not parse are reported on standard
    \\error and left out (exit status 2).
    \\
    \\scaffold-tree writes one line per molecule with a ring, tab-separated:
    \\name, number of levels, the scaffolds from the molecule's Murcko scaffold
    \\down to a single ring (space-separated canonical SMILES) and the rule that
    \\chose each step (space-separated: last, or the number of the rule of
    \\Schuffenhauer et al. 2007). With --tree it writes the scaffold tree of
    \\the whole file instead: one line per scaffold with id, parent id (-1 for
    \\a single ring), number of rings, the rule that chose the parent, the
    \\number of molecules whose chain contains it, the number whose scaffold
    \\it is, and its SMILES. --rule7 applies the paper's rule 7, which
    \\ScaffoldGraph leaves out.
    \\
    \\rings writes one line per ring system: molecule name, system number,
    \\number of rings, kind (monocyclic, spiro, fused, fused-spiro, bridged),
    \\atoms, ring-fusion atoms, ring-fusion bonds, largest ring, aromatic
    \\(every ring), heteroaromatic (an aromatic ring with a hetero atom),
    \\hetero atoms and the SMILES of the system. With --pucker the input is an
    \\SD file with 3D coordinates and the output one line per ring: molecule
    \\name, ring number, size, Cremer-Pople amplitude Q, theta (6-rings, else
    \\-), phi, q2, phi2 (angles in degrees, amplitudes in angstrom), plane RMS
    \\deviation, conformation and its notation.
    \\
    \\ifg writes one line per functional group (Ertl 2017): molecule name,
    \\the atom indices (space-separated), the atoms as SMILES and the group
    \\with its carbon environment ("type"). With --table the groups of the
    \\whole file are counted instead: type, atoms, number of occurrences, sorted
    \\by count.
    \\
;

const Args = struct {
    args: []const []const u8,
    next: usize = 0,
    stderr: *Io.Writer,
    command: []const u8,

    const Error = error{Usage} || Io.Writer.Error;

    fn fail(self: *Args, comptime fmt: []const u8, values: anytype) Error {
        try self.stderr.print("zchem {s}: " ++ fmt ++ "\n", .{self.command} ++ values);
        return error.Usage;
    }

    fn value(self: *Args, option: []const u8) Error![]const u8 {
        if (self.next >= self.args.len) return self.fail("{s} needs a value", .{option});
        defer self.next += 1;
        return self.args[self.next];
    }

    fn dialect(self: *Args, option: []const u8) Error!zchem.smiles_parser.Dialect {
        const text = try self.value(option);
        return std.meta.stringToEnum(zchem.smiles_parser.Dialect, text) orelse
            self.fail("unknown SMILES dialect '{s}' (opensmiles or rdkit)", .{text});
    }
};

fn helpRequested(args: []const []const u8) bool {
    for (args) |a| if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) return true;
    return false;
}

fn readInput(init: std.process.Init, path: ?[]const u8, a: *Args) ![]u8 {
    const io = init.io;
    if (path) |p| if (!std.mem.eql(u8, p, "-")) {
        return Io.Dir.cwd().readFileAlloc(io, p, init.gpa, .unlimited) catch |err|
            return a.fail("cannot read '{s}': {t}", .{ p, err });
    };
    var buf: [64 * 1024]u8 = undefined;
    var reader = Io.File.stdin().readerStreaming(io, &buf);
    return reader.interface.allocRemaining(init.gpa, .unlimited);
}

const Line = struct { smiles: []const u8, name: []const u8 };

fn splitLine(raw: []const u8) ?Line {
    const line = std.mem.trim(u8, raw, " \t\r");
    if (line.len == 0 or line[0] == '#') return null;
    const end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
    return .{ .smiles = line[0..end], .name = std.mem.trim(u8, line[end..], " \t") };
}

/// The name column: the name given, or the line number.
fn writeName(out: *Io.Writer, name: []const u8, number: usize) !void {
    if (name.len > 0) try out.writeAll(name) else try out.print("{d}", .{number});
}

pub fn run(init: std.process.Init, command: []const u8, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    if (helpRequested(args)) {
        try stdout.writeAll(usage_text);
        return 0;
    }
    var a: Args = .{ .args = args, .stderr = stderr, .command = command };
    const result = if (std.mem.eql(u8, command, "scaffold-tree"))
        scaffoldTreeCommand(init, &a, stdout)
    else if (std.mem.eql(u8, command, "rings"))
        ringsCommand(init, &a, stdout)
    else
        ifgCommand(init, &a, stdout);
    return result catch |err| switch (err) {
        error.Usage => 1,
        else => err,
    };
}

fn ruleCode(rule: scaffold_tree.Rule) []const u8 {
    return switch (rule) {
        .none => "-",
        .last_remaining => "last",
        else => scaffold_tree.Rule.name(rule)["original rule ".len..],
    };
}

fn scaffoldTreeCommand(init: std.process.Init, a: *Args, out: *Io.Writer) !u8 {
    const gpa = init.gpa;
    var path: ?[]const u8 = null;
    var tree_mode = false;
    var options: scaffold_tree.Options = .{};
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--tree")) {
            tree_mode = true;
        } else if (std.mem.eql(u8, arg, "--rule7")) {
            options.rule7 = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try a.dialect(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            path = arg;
        }
    }
    const text = try readInput(init, path, a);
    defer gpa.free(text);

    var failures: usize = 0;
    var whole = scaffold_tree.ScaffoldTree.init(gpa, options);
    defer whole.deinit();
    var number: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        const line = splitLine(raw) orelse continue;
        number += 1;
        var mol = zchem.parseSmiles(gpa, line.smiles, .{ .smiles_dialect = dialect }) catch |err| {
            failures += 1;
            try a.stderr.print("molecule {d}: {t}: {s}\n", .{ number, err, line.smiles });
            continue;
        };
        defer mol.deinit();
        if (tree_mode) {
            _ = whole.add(&mol) catch |err| {
                failures += 1;
                try a.stderr.print("molecule {d}: {t}: {s}\n", .{ number, err, line.smiles });
            };
            continue;
        }
        const chain = scaffold_tree.treeWith(gpa, &mol, options) catch |err| {
            failures += 1;
            try a.stderr.print("molecule {d}: {t}: {s}\n", .{ number, err, line.smiles });
            continue;
        };
        defer scaffold_tree.freeScaffolds(gpa, chain);
        if (chain.len == 0) continue;
        try writeName(out, line.name, number);
        try out.print("\t{d}\t", .{chain.len});
        for (chain, 0..) |s, i| {
            if (i > 0) try out.writeByte(' ');
            try out.writeAll(s.smiles);
        }
        try out.writeByte('\t');
        if (chain.len == 1) try out.writeByte('-');
        for (chain[1..], 0..) |s, i| {
            if (i > 0) try out.writeByte(' ');
            try out.writeAll(ruleCode(s.rule));
        }
        try out.writeByte('\n');
    }
    if (tree_mode) {
        try out.writeAll("id\tparent\trings\trule\tmolecules\tdirect\tsmiles\n");
        for (whole.nodes.items, 0..) |n, i| {
            const parent: i64 = if (n.parent) |p| p else -1;
            try out.print("{d}\t{d}\t{d}\t{s}\t{d}\t{d}\t{s}\n", .{ i, parent, n.n_rings, ruleCode(n.rule), n.n_molecules, n.n_direct, n.smiles });
        }
    }
    return if (failures > 0) 2 else 0;
}

fn isSdPath(path: ?[]const u8) bool {
    const p = path orelse return false;
    return std.ascii.endsWithIgnoreCase(p, ".sdf") or std.ascii.endsWithIgnoreCase(p, ".sd") or
        std.ascii.endsWithIgnoreCase(p, ".mol");
}

fn writeAtomList(out: *Io.Writer, atoms: []const zchem.AtomIdx) !void {
    for (atoms, 0..) |x, i| {
        if (i > 0) try out.writeByte(' ');
        try out.print("{d}", .{x});
    }
}

fn writeOptional(out: *Io.Writer, value: ?f64, comptime fmt: []const u8) !void {
    if (value) |v| try out.print(fmt, .{v}) else try out.writeByte('-');
}

fn ringsCommand(init: std.process.Init, a: *Args, out: *Io.Writer) !u8 {
    const gpa = init.gpa;
    const io = init.io;
    var path: ?[]const u8 = null;
    var with_pucker = false;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--pucker")) {
            with_pucker = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try a.dialect(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            path = arg;
        }
    }
    if (with_pucker) {
        try out.writeAll("name\tring\tsize\tatoms\tQ\ttheta\tphi\tq2\tphi2\trms\tconformation\tnotation\n");
    } else {
        try out.writeAll("name\tsystem\trings\tkind\tatoms\tfusion_atoms\tfusion_bonds\tlargest_ring\taromatic\theteroaromatic\thetero_atoms\tsmiles\n");
    }
    var failures: usize = 0;

    if (with_pucker or isSdPath(path)) {
        var file: Io.File = .stdin();
        var close_file = false;
        if (path) |p| if (!std.mem.eql(u8, p, "-")) {
            file = Io.Dir.cwd().openFile(io, p, .{}) catch |err| return a.fail("cannot open '{s}': {t}", .{ p, err });
            close_file = true;
        };
        defer if (close_file) file.close(io);
        const buffer = try gpa.alloc(u8, 1024 * 1024);
        defer gpa.free(buffer);
        var reader = file.readerStreaming(io, buffer);
        var sd = zchem.SdfReader.init(gpa, &reader.interface, .{});
        defer sd.deinit();
        var number: usize = 0;
        while (true) {
            var record = sd.next() catch |err| switch (err) {
                error.ReadFailed, error.StreamTooLong => return a.fail("cannot read the file: {t}", .{err}),
                else => {
                    number += 1;
                    failures += 1;
                    try a.stderr.print("record {d}: {t}\n", .{ number, err });
                    continue;
                },
            } orelse break;
            defer record.deinit();
            number += 1;
            try ringRows(gpa, out, a.stderr, &record.mol, record.name, number, with_pucker, &failures);
        }
        return if (failures > 0) 2 else 0;
    }

    const text = try readInput(init, path, a);
    defer gpa.free(text);
    var number: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        const line = splitLine(raw) orelse continue;
        number += 1;
        var mol = zchem.parseSmiles(gpa, line.smiles, .{ .smiles_dialect = dialect }) catch |err| {
            failures += 1;
            try a.stderr.print("molecule {d}: {t}: {s}\n", .{ number, err, line.smiles });
            continue;
        };
        defer mol.deinit();
        try ringRows(gpa, out, a.stderr, &mol, line.name, number, false, &failures);
    }
    return if (failures > 0) 2 else 0;
}

fn ringRows(gpa: Allocator, out: *Io.Writer, stderr: *Io.Writer, mol: *zchem.Mol, name: []const u8, number: usize, with_pucker: bool, failures: *usize) !void {
    const ra = zchem.ring_analysis;
    if (with_pucker) {
        const coords = mol.coords orelse {
            failures.* += 1;
            try stderr.print("molecule {d}: no coordinates\n", .{number});
            return;
        };
        if (!mol.coords_3d) {
            failures.* += 1;
            try stderr.print("molecule {d}: the coordinates are 2D\n", .{number});
            return;
        }
        const info = try mol.ringInfo();
        for (info.atom_rings, 0..) |ring, ri| {
            const p = ra.pucker(coords, ring) catch continue;
            try writeName(out, name, number);
            try out.print("\t{d}\t{d}\t", .{ ri, ring.len });
            try writeAtomList(out, ring);
            try out.print("\t{d:.4}\t", .{p.q_total});
            try writeOptional(out, p.theta, "{d:.2}");
            try out.writeByte('\t');
            try writeOptional(out, p.phi, "{d:.2}");
            try out.writeByte('\t');
            const m2 = p.mode(2);
            try writeOptional(out, if (m2) |m| m.q else null, "{d:.4}");
            try out.writeByte('\t');
            try writeOptional(out, if (m2) |m| m.phi else null, "{d:.2}");
            try out.print("\t{d:.4}\t{s}\t{s}\n", .{ p.plane_rms, p.label.kind.name(), p.label.notation() });
        }
        return;
    }
    const systems = try ra.ringSystems(gpa, mol);
    defer ra.freeRingSystems(gpa, systems);
    for (systems, 0..) |s, i| {
        const text = ra.systemSmiles(gpa, mol, s, .{}) catch |err| {
            failures.* += 1;
            try stderr.print("molecule {d}: {t}\n", .{ number, err });
            continue;
        };
        defer gpa.free(text);
        try writeName(out, name, number);
        try out.print("\t{d}\t{d}\t{s}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{d}\t{s}\n", .{
            i,
            s.rings.len,
            s.kind.name(),
            s.atoms.len,
            s.n_fusion_atoms,
            s.n_fusion_bonds,
            s.largest_ring,
            @intFromBool(s.aromatic),
            @intFromBool(s.heteroaromatic),
            s.n_hetero_atoms,
            text,
        });
    }
}

fn ifgCommand(init: std.process.Init, a: *Args, out: *Io.Writer) !u8 {
    const gpa = init.gpa;
    var path: ?[]const u8 = null;
    var table_mode = false;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--table")) {
            table_mode = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try a.dialect(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            path = arg;
        }
    }
    const text = try readInput(init, path, a);
    defer gpa.free(text);
    var finder = try zchem.functional_groups.Finder.init(gpa);
    defer finder.deinit();
    var table = zchem.functional_groups.Table.init(gpa);
    defer table.deinit();
    var failures: usize = 0;
    var number: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        const line = splitLine(raw) orelse continue;
        number += 1;
        var mol = zchem.parseSmiles(gpa, line.smiles, .{ .smiles_dialect = dialect }) catch |err| {
            failures += 1;
            try a.stderr.print("molecule {d}: {t}: {s}\n", .{ number, err, line.smiles });
            continue;
        };
        defer mol.deinit();
        const groups = try finder.identify(gpa, &mol);
        defer zchem.functional_groups.freeGroups(gpa, groups);
        if (table_mode) {
            try table.add(groups);
            continue;
        }
        for (groups) |g| {
            try writeName(out, line.name, number);
            try out.writeByte('\t');
            try writeAtomList(out, g.atoms);
            try out.print("\t{s}\t{s}\n", .{ g.atoms_smiles, g.type });
        }
    }
    if (table_mode) {
        const rows = try table.sorted(gpa);
        defer gpa.free(rows);
        try out.writeAll("type\tatoms\tcount\tmolecules\n");
        for (rows) |r| try out.print("{s}\t{s}\t{d}\t{d}\n", .{ r.type, r.atoms_smiles, r.count, r.n_molecules });
    }
    return if (failures > 0) 2 else 0;
}
