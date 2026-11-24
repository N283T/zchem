//! `zchem pharm3d` and `zchem featmap`: 3D pharmacophore matching and
//! feature-map scoring on SD files.

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");

const pharm3d = zchem.pharm3d;
const featmap = zchem.featmap;

pub const usage_text =
    \\Usage:
    \\  zchem pharm3d match --features FAMILIES [options] FILE.sdf
    \\  zchem featmap score (--ref REF.sdf | --map FILE.fm) [options] FILE.sdf
    \\  zchem featmap write --ref REF.sdf [options]
    \\
    \\pharm3d match looks for the pharmacophore in each record of an SD file
    \\(its coordinates are the conformer) and writes one line per record:
    \\record number, name, number of matches and the matches, separated by
    \\vertical bars. A match lists, for each pharmacophore feature in order,
    \\Family@atoms (the atoms of the molecule feature, comma separated),
    \\separated by spaces. No two features of a match share an atom.
    \\  --features LIST     Comma separated families (Donor, Acceptor,
    \\                      Aromatic, ...), one per pharmacophore feature
    \\  --bounds LIST       Distance bounds in angstroms, as I-J:LOW-HIGH
    \\                      (zero-based feature numbers), comma separated;
    \\                      pairs not listed are unconstrained
    \\  --bounds2d LIST     The same for bond-count distances (integers)
    \\  --use-2d            Apply the --bounds2d limits
    \\  --no-3d             Ignore the 3D distances (records need no
    \\                      coordinates)
    \\  --limit N           At most N matches per record
    \\  --fdef FILE         Feature definitions (default: RDKit's
    \\                      BaseFeatures.fdef)
    \\
    \\featmap score builds a feature map from the features of every record of
    \\the reference file (or reads one in RDKit's text format) and writes the
    \\score of each record's features as placed: record number, name, score.
    \\  --ref FILE          Reference molecules (their features, weighted
    \\                      --weight, are the map's points)
    \\  --map FILE          A feature map in the text format
    \\  --mode M            all (default), closest or best
    \\  --radius R          Cutoff radius of every family (default 2.5)
    \\  --width W           Profile width (default 1.0)
    \\  --profile P         gaussian (default), triangle or box
    \\  --weight W          Weight of the points built from --ref (default 1)
    \\  --family NAME       Only features of these families (comma
    \\                      separated) take part
    \\  --fdef FILE         Feature definitions
    \\
    \\featmap write prints the map built from --ref (or read from --map) in
    \\the text format.
    \\
    \\featmap merge --map FILE [--map2 FILE] --metric distance|overlap
    \\writes a map after RDKit's MergeFeatPoints (one map) or CombineFeatMaps
    \\(two maps; their points are merged by weighted average).
    \\  --metric M          distance or overlap
    \\  --tol T             Distance (or minimum score) for merging
    \\                      (default 1.5). As in RDKit, the squared
    \\                      distance is compared with T itself, so with
    \\                      --metric distance points merge only when
    \\                      closer than min(T, sqrt(T))
    \\  --method M          weighted_average (default), average or use_larger
    \\
;

const Args = struct {
    args: []const []const u8,
    next: usize = 0,
    stderr: *Io.Writer,
    name: []const u8,

    const Error = error{Usage} || Io.Writer.Error;

    fn fail(self: *Args, comptime fmt: []const u8, values: anytype) Error {
        try self.stderr.print("zchem {s}: " ++ fmt ++ "\n", .{self.name} ++ values);
        return error.Usage;
    }

    fn value(self: *Args, option: []const u8) Error![]const u8 {
        if (self.next >= self.args.len) return self.fail("{s} needs a value", .{option});
        defer self.next += 1;
        return self.args[self.next];
    }

    fn int(self: *Args, comptime T: type, option: []const u8) Error!T {
        const text = try self.value(option);
        return std.fmt.parseInt(T, text, 10) catch self.fail("invalid value '{s}' for {s}", .{ text, option });
    }

    fn float(self: *Args, option: []const u8) Error!f64 {
        const text = try self.value(option);
        return std.fmt.parseFloat(f64, text) catch self.fail("invalid value '{s}' for {s}", .{ text, option });
    }
};

/// `zchem pharm3d ...`
pub fn runPharm3d(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    return dispatch(init, "pharm3d", "match", args, stdout, stderr);
}

/// `zchem featmap ...`
pub fn runFeatmap(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    return dispatch(init, "featmap", "score", args, stdout, stderr);
}

fn dispatch(init: std.process.Init, name: []const u8, default_command: []const u8, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    _ = default_command;
    if (args.len == 0) {
        try stderr.writeAll(usage_text);
        return 1;
    }
    for (args) |a| if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
        try stdout.writeAll(usage_text);
        return 0;
    };
    const command = args[0];
    var a: Args = .{ .args = args[1..], .stderr = stderr, .name = name };
    const result = if (std.mem.eql(u8, name, "pharm3d") and std.mem.eql(u8, command, "match"))
        match(init, &a, stdout)
    else if (std.mem.eql(u8, name, "featmap") and std.mem.eql(u8, command, "score"))
        score(init, &a, stdout)
    else if (std.mem.eql(u8, name, "featmap") and std.mem.eql(u8, command, "write"))
        writeMap(init, &a, stdout)
    else if (std.mem.eql(u8, name, "featmap") and std.mem.eql(u8, command, "merge"))
        mergeMaps(init, &a, stdout)
    else {
        try stderr.print("zchem {s}: unknown command '{s}'\n\n", .{ name, command });
        try stderr.writeAll(usage_text);
        return 1;
    };
    return result catch |err| switch (err) {
        error.Usage => 1,
        else => err,
    };
}

fn loadFactory(init: std.process.Init, a: *Args, fdef_path: ?[]const u8) !zchem.features.Factory {
    const gpa = init.gpa;
    const path = fdef_path orelse return zchem.features.Factory.initBase(gpa);
    const text = Io.Dir.cwd().readFileAlloc(init.io, path, gpa, .unlimited) catch |err|
        return a.fail("cannot read '{s}': {t}", .{ path, err });
    defer gpa.free(text);
    var diag: zchem.features.Diagnostic = .{};
    return zchem.features.Factory.init(gpa, text, &diag) catch |err| switch (err) {
        error.OutOfMemory => return err,
        error.InvalidDefinition => return a.fail("{s}:{d}: {s}: {s}", .{ path, diag.line, diag.message, diag.text() }),
    };
}

/// Calls `visit` for every record of an SD file (`-` is standard input).
/// Records that cannot be read are reported on standard error.
fn forEachRecord(init: std.process.Init, a: *Args, path: []const u8, context: anytype, comptime visit: anytype) !void {
    const io = init.io;
    const gpa = init.gpa;
    var file: Io.File = .stdin();
    var close_file = false;
    if (!std.mem.eql(u8, path, "-")) {
        file = Io.Dir.cwd().openFile(io, path, .{}) catch |err| return a.fail("cannot open '{s}': {t}", .{ path, err });
        close_file = true;
    }
    defer if (close_file) file.close(io);
    const read_buffer = try gpa.alloc(u8, 4 * 1024 * 1024);
    defer gpa.free(read_buffer);
    var reader = file.readerStreaming(io, read_buffer);
    var sdf = zchem.sdf.Reader.init(gpa, &reader.interface, .{});
    defer sdf.deinit();
    while (true) {
        var record = sdf.next() catch |err| switch (err) {
            error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return a.fail("{s}: {t}", .{ path, err }),
            else => {
                try a.stderr.print("zchem {s}: {s}: record {d}: {t}\n", .{ a.name, path, sdf.record_no, err });
                context.bad += 1;
                continue;
            },
        } orelse break;
        defer record.deinit();
        try visit(context, sdf.record_no, &record);
    }
}

fn splitList(arena: Allocator, text: []const u8) ![]const []const u8 {
    var out: std.ArrayList([]const u8) = .empty;
    var it = std.mem.splitScalar(u8, text, ',');
    while (it.next()) |piece| {
        const t = std.mem.trim(u8, piece, " ");
        if (t.len > 0) try out.append(arena, t);
    }
    return out.items;
}

const Bound = struct { i: usize, j: usize, lo: f64, hi: f64 };

/// `I-J:LOW-HIGH,...`
fn parseBounds(a: *Args, arena: Allocator, text: []const u8, n: usize) ![]const Bound {
    var out: std.ArrayList(Bound) = .empty;
    for (try splitList(arena, text)) |item| {
        const colon = std.mem.indexOfScalar(u8, item, ':') orelse return a.fail("bad bound '{s}' (I-J:LOW-HIGH)", .{item});
        const pair = item[0..colon];
        const range = item[colon + 1 ..];
        const d1 = std.mem.indexOfScalar(u8, pair, '-') orelse return a.fail("bad bound '{s}' (I-J:LOW-HIGH)", .{item});
        const d2 = std.mem.indexOfScalar(u8, range, '-') orelse return a.fail("bad bound '{s}' (I-J:LOW-HIGH)", .{item});
        const i = std.fmt.parseInt(usize, pair[0..d1], 10) catch return a.fail("bad bound '{s}'", .{item});
        const j = std.fmt.parseInt(usize, pair[d1 + 1 ..], 10) catch return a.fail("bad bound '{s}'", .{item});
        const lo = std.fmt.parseFloat(f64, range[0..d2]) catch return a.fail("bad bound '{s}'", .{item});
        const hi = std.fmt.parseFloat(f64, range[d2 + 1 ..]) catch return a.fail("bad bound '{s}'", .{item});
        if (i >= n or j >= n or i == j) return a.fail("bound '{s}': feature numbers must differ and be below {d}", .{ item, n });
        try out.append(arena, .{ .i = i, .j = j, .lo = lo, .hi = hi });
    }
    return out.items;
}

const MatchContext = struct {
    gpa: Allocator,
    out: *Io.Writer,
    factory: *const zchem.features.Factory,
    pharmacophore: *const pharm3d.Pharmacophore,
    options: pharm3d.MatchOptions,
    stderr: *Io.Writer,
    bad: usize = 0,
};

fn matchRecord(ctx: *MatchContext, number: usize, record: *zchem.sdf.Record) !void {
    var list = try ctx.factory.features(ctx.gpa, &record.mol, .{});
    defer list.deinit();
    if (ctx.options.check_3d and record.mol.coords == null) {
        try ctx.stderr.print("zchem pharm3d: record {d}: no coordinates\n", .{number});
        ctx.bad += 1;
        return;
    }
    var matches = try pharm3d.getAllPharmacophoreMatches(ctx.gpa, &record.mol, list.items, ctx.pharmacophore, ctx.options);
    defer matches.deinit();
    try ctx.out.print("{d}\t{s}\t{d}\t", .{ number, record.name, matches.items.len });
    for (matches.items, 0..) |m, mi| {
        if (mi > 0) try ctx.out.writeByte('|');
        for (m, 0..) |fi, k| {
            if (k > 0) try ctx.out.writeByte(' ');
            const f = list.items[fi];
            try ctx.out.print("{s}@", .{f.family});
            for (f.atoms, 0..) |atom, ai| try ctx.out.print("{s}{d}", .{ if (ai > 0) "," else "", atom });
        }
    }
    try ctx.out.writeByte('\n');
}

fn match(init: std.process.Init, a: *Args, stdout: *Io.Writer) !u8 {
    var arena_state = std.heap.ArenaAllocator.init(init.gpa);
    defer arena_state.deinit();
    const arena = arena_state.allocator();
    var families_text: ?[]const u8 = null;
    var bounds_text: ?[]const u8 = null;
    var bounds2d_text: ?[]const u8 = null;
    var fdef: ?[]const u8 = null;
    var input: ?[]const u8 = null;
    var options: pharm3d.MatchOptions = .{};
    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--features")) {
            families_text = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--bounds")) {
            bounds_text = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--bounds2d")) {
            bounds2d_text = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--use-2d")) {
            options.use_2d_limits = true;
        } else if (std.mem.eql(u8, arg, "--no-3d")) {
            options.check_3d = false;
        } else if (std.mem.eql(u8, arg, "--limit")) {
            options.limit = try a.int(usize, arg);
        } else if (std.mem.eql(u8, arg, "--fdef")) {
            fdef = try a.value(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            if (input != null) return a.fail("more than one input file", .{});
            input = arg;
        }
    }
    const families = try splitList(arena, families_text orelse return a.fail("missing --features", .{}));
    if (families.len == 0) return a.fail("--features lists no family", .{});
    const path = input orelse return a.fail("missing input file", .{});

    var factory = try loadFactory(init, a, fdef);
    defer factory.deinit();
    for (families) |fam| {
        for (factory.definitions) |d| {
            if (std.mem.eql(u8, d.family, fam)) break;
        } else return a.fail("no feature of family '{s}' is defined", .{fam});
    }
    const specs = try arena.alloc(pharm3d.Feature, families.len);
    for (families, specs) |fam, *s| s.* = .{ .family = fam, .pos = .{ 0, 0, 0 } };
    var p = try pharm3d.Pharmacophore.initUnbounded(init.gpa, specs);
    defer p.deinit();
    if (bounds_text) |t| for (try parseBounds(a, arena, t, families.len)) |b| {
        try p.setLowerBound(b.i, b.j, b.lo);
        try p.setUpperBound(b.i, b.j, b.hi);
    };
    if (bounds2d_text) |t| for (try parseBounds(a, arena, t, families.len)) |b| {
        try p.setLowerBound2D(b.i, b.j, @intFromFloat(b.lo));
        try p.setUpperBound2D(b.i, b.j, @intFromFloat(b.hi));
    };

    try stdout.writeAll("record\tname\tmatches\tassignments\n");
    var ctx: MatchContext = .{ .gpa = init.gpa, .out = stdout, .factory = &factory, .pharmacophore = &p, .options = options, .stderr = a.stderr };
    try forEachRecord(init, a, path, &ctx, matchRecord);
    return if (ctx.bad > 0) 2 else 0;
}

// ---------------------------------------------------------------------------

const MapSettings = struct {
    ref: ?[]const u8 = null,
    map_file: ?[]const u8 = null,
    fdef: ?[]const u8 = null,
    mode: featmap.ScoreMode = .all,
    params: featmap.Params = .{},
    weight: f64 = 1.0,
    families: ?[]const []const u8 = null,
    map2_file: ?[]const u8 = null,
    merge: featmap.MergeOptions = .{},
};

fn familyWanted(s: *const MapSettings, family: []const u8) bool {
    const list = s.families orelse return true;
    for (list) |f| if (std.mem.eql(u8, f, family)) return true;
    return false;
}

const BuildContext = struct {
    gpa: Allocator,
    factory: *const zchem.features.Factory,
    settings: *const MapSettings,
    map: *featmap.FeatMap,
    bad: usize = 0,
};

fn addRecordToMap(ctx: *BuildContext, _: usize, record: *zchem.sdf.Record) !void {
    if (record.mol.coords == null) {
        ctx.bad += 1;
        return;
    }
    var list = try ctx.factory.features(ctx.gpa, &record.mol, .{});
    defer list.deinit();
    for (list.items) |f| {
        if (!familyWanted(ctx.settings, f.family)) continue;
        try ctx.map.addFeature(f, ctx.settings.weight);
    }
}

fn parseMapSettings(a: *Args, arena: Allocator, input: *?[]const u8) !MapSettings {
    var s: MapSettings = .{};
    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--ref")) {
            s.ref = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--map")) {
            s.map_file = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--map2")) {
            s.map2_file = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--metric")) {
            const t = try a.value(arg);
            s.merge.metric = if (std.mem.eql(u8, t, "distance")) .distance else if (std.mem.eql(u8, t, "overlap")) .overlap else return a.fail("unknown metric '{s}' (distance or overlap)", .{t});
        } else if (std.mem.eql(u8, arg, "--tol")) {
            s.merge.tol = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--method")) {
            const t = try a.value(arg);
            s.merge.method = std.meta.stringToEnum(featmap.MergeMethod, t) orelse return a.fail("unknown method '{s}'", .{t});
        } else if (std.mem.eql(u8, arg, "--fdef")) {
            s.fdef = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--mode")) {
            const t = try a.value(arg);
            s.mode = std.meta.stringToEnum(featmap.ScoreMode, t) orelse return a.fail("unknown mode '{s}' (all, closest or best)", .{t});
        } else if (std.mem.eql(u8, arg, "--radius")) {
            s.params.radius = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--width")) {
            s.params.width = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--profile")) {
            const t = try a.value(arg);
            s.params.profile = std.meta.stringToEnum(featmap.Profile, t) orelse return a.fail("unknown profile '{s}' (gaussian, triangle or box)", .{t});
        } else if (std.mem.eql(u8, arg, "--weight")) {
            s.weight = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--family")) {
            s.families = try splitList(arena, try a.value(arg));
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            if (input.* != null) return a.fail("more than one input file", .{});
            input.* = arg;
        }
    }
    return s;
}

/// The map of the settings: from the text file, or from the reference
/// molecules with the same parameters for every family of the factory.
fn buildMap(init: std.process.Init, a: *Args, s: *const MapSettings, factory: *const zchem.features.Factory) !featmap.FeatMap {
    const gpa = init.gpa;
    var fm = featmap.FeatMap.init(gpa);
    errdefer fm.deinit();
    if (s.map_file) |path| {
        if (s.ref != null) return a.fail("--ref and --map are exclusive", .{});
        const text = Io.Dir.cwd().readFileAlloc(init.io, path, gpa, .unlimited) catch |err|
            return a.fail("cannot read '{s}': {t}", .{ path, err });
        defer gpa.free(text);
        fm.deinit();
        var diag: featmap.ParseDiagnostic = .{};
        fm = featmap.parse(gpa, text, &diag) catch |err| switch (err) {
            error.InvalidFeatMap => return a.fail("{s}:{d}: {s}", .{ path, diag.line, diag.message }),
            else => |e| return e,
        };
        return fm;
    }
    const ref = s.ref orelse return a.fail("needs --ref or --map", .{});
    fm.score_mode = s.mode;
    for (factory.definitions) |d| try fm.setParams(d.family, s.params);
    var ctx: BuildContext = .{ .gpa = gpa, .factory = factory, .settings = s, .map = &fm };
    try forEachRecord(init, a, ref, &ctx, addRecordToMap);
    if (ctx.bad > 0) try a.stderr.print("zchem {s}: {d} reference records skipped\n", .{ a.name, ctx.bad });
    return fm;
}

const ScoreContext = struct {
    gpa: Allocator,
    out: *Io.Writer,
    factory: *const zchem.features.Factory,
    settings: *const MapSettings,
    map: *const featmap.FeatMap,
    stderr: *Io.Writer,
    bad: usize = 0,
};

fn scoreRecord(ctx: *ScoreContext, number: usize, record: *zchem.sdf.Record) !void {
    if (record.mol.coords == null) {
        try ctx.stderr.print("zchem featmap: record {d}: no coordinates\n", .{number});
        ctx.bad += 1;
        return;
    }
    var list = try ctx.factory.features(ctx.gpa, &record.mol, .{});
    defer list.deinit();
    var probe: std.ArrayList(featmap.Point) = .empty;
    defer probe.deinit(ctx.gpa);
    for (list.items) |f| {
        if (!familyWanted(ctx.settings, f.family)) continue;
        try probe.append(ctx.gpa, featmap.pointFromFeature(f, 0).?);
    }
    var result = try ctx.map.scoreFeats(ctx.gpa, probe.items);
    defer result.deinit();
    try ctx.out.print("{d}\t{s}\t{d:.6}\n", .{ number, record.name, result.total });
}

fn score(init: std.process.Init, a: *Args, stdout: *Io.Writer) !u8 {
    var arena_state = std.heap.ArenaAllocator.init(init.gpa);
    defer arena_state.deinit();
    var input: ?[]const u8 = null;
    const settings = try parseMapSettings(a, arena_state.allocator(), &input);
    const path = input orelse return a.fail("missing input file", .{});
    var factory = try loadFactory(init, a, settings.fdef);
    defer factory.deinit();
    var fm = try buildMap(init, a, &settings, &factory);
    defer fm.deinit();
    if (settings.map_file != null) {
        // A map from a file keeps its own modes.
    }
    try stdout.writeAll("record\tname\tscore\n");
    var ctx: ScoreContext = .{ .gpa = init.gpa, .out = stdout, .factory = &factory, .settings = &settings, .map = &fm, .stderr = a.stderr };
    forEachRecord(init, a, path, &ctx, scoreRecord) catch |err| switch (err) {
        error.UnknownFamily => return a.fail("a feature family has no parameters in the map", .{}),
        else => return err,
    };
    return if (ctx.bad > 0) 2 else 0;
}

fn writeMap(init: std.process.Init, a: *Args, stdout: *Io.Writer) !u8 {
    var arena_state = std.heap.ArenaAllocator.init(init.gpa);
    defer arena_state.deinit();
    var input: ?[]const u8 = null;
    const settings = try parseMapSettings(a, arena_state.allocator(), &input);
    if (input != null) return a.fail("unexpected argument '{s}'", .{input.?});
    var factory = try loadFactory(init, a, settings.fdef);
    defer factory.deinit();
    var fm = try buildMap(init, a, &settings, &factory);
    defer fm.deinit();
    try featmap.write(&fm, stdout);
    return 0;
}

fn readMapFile(init: std.process.Init, a: *Args, path: []const u8) !featmap.FeatMap {
    const gpa = init.gpa;
    const text = Io.Dir.cwd().readFileAlloc(init.io, path, gpa, .unlimited) catch |err|
        return a.fail("cannot read '{s}': {t}", .{ path, err });
    defer gpa.free(text);
    var diag: featmap.ParseDiagnostic = .{};
    return featmap.parse(gpa, text, &diag) catch |err| switch (err) {
        error.InvalidFeatMap => return a.fail("{s}:{d}: {s}", .{ path, diag.line, diag.message }),
        else => |e| return e,
    };
}

fn mergeMaps(init: std.process.Init, a: *Args, stdout: *Io.Writer) !u8 {
    var arena_state = std.heap.ArenaAllocator.init(init.gpa);
    defer arena_state.deinit();
    var input: ?[]const u8 = null;
    const settings = try parseMapSettings(a, arena_state.allocator(), &input);
    if (input != null) return a.fail("unexpected argument '{s}'", .{input.?});
    const path = settings.map_file orelse return a.fail("needs --map", .{});
    if (settings.merge.metric == .no_merge) return a.fail("needs --metric", .{});
    var fm = try readMapFile(init, a, path);
    defer fm.deinit();
    if (settings.map2_file) |path2| {
        var fm2 = try readMapFile(init, a, path2);
        defer fm2.deinit();
        var o = settings.merge;
        o.method = .weighted_average;
        var combined = try featmap.combineFeatMaps(init.gpa, &fm, &fm2, o);
        defer combined.deinit();
        try featmap.write(&combined, stdout);
    } else {
        _ = try featmap.mergeFeatPoints(init.gpa, &fm, settings.merge);
        try featmap.write(&fm, stdout);
    }
    return 0;
}
