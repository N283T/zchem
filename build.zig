const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    const library = b.addModule("zchem", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
    });

    const exe = b.addExecutable(.{
        .name = "zchem",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{.{ .name = "zchem", .module = library }},
        }),
    });
    b.installArtifact(exe);

    const run = b.addRunArtifact(exe);
    run.step.dependOn(b.getInstallStep());
    if (b.args) |args| run.addArgs(args);
    b.step("run", "Run zchem").dependOn(&run.step);

    const tests = b.addTest(.{ .root_module = library });
    b.step("test", "Run library tests").dependOn(&b.addRunArtifact(tests).step);

    addPgExtension(b, library, target, optimize);
    addCLibrary(b, target, optimize);
    addWasm(b, optimize);
}

/// `zig build lib`: `libzchem` as a static and a shared library with the C
/// interface of `include/zchem.h`. `zig build test-c` runs `capi/test.c`
/// against the static one.
fn addCLibrary(b: *std.Build, target: std.Build.ResolvedTarget, optimize: std.builtin.OptimizeMode) void {
    const step = b.step("lib", "Build libzchem (C interface) and install it with include/zchem.h");
    var static: ?*std.Build.Step.Compile = null;
    for ([_]std.builtin.LinkMode{ .static, .dynamic }) |linkage| {
        const lib = b.addLibrary(.{
            .name = "zchem",
            .linkage = linkage,
            .root_module = b.createModule(.{
                .root_source_file = b.path("src/c_api.zig"),
                .target = target,
                .optimize = optimize,
                .link_libc = true,
                // A static library may end up in a shared one.
                .pic = true,
            }),
        });
        step.dependOn(&b.addInstallArtifact(lib, .{}).step);
        if (linkage == .static) static = lib;
    }
    step.dependOn(&b.addInstallHeaderFile(b.path("include/zchem.h"), "zchem.h").step);

    const test_module = b.createModule(.{ .target = target, .optimize = optimize, .link_libc = true });
    test_module.addCSourceFile(.{ .file = b.path("capi/test.c"), .flags = &.{ "-std=c99", "-Wall", "-Wextra", "-Werror" } });
    test_module.addIncludePath(b.path("include"));
    test_module.linkLibrary(static.?);
    const test_exe = b.addExecutable(.{ .name = "zchem-c-test", .root_module = test_module });
    b.step("test-c", "Run the tests of the C interface").dependOn(&b.addRunArtifact(test_exe).step);
}

/// `zig build pg -Dpg-config=/path/to/pg_config`: the PostgreSQL extension
/// (see `pg/README.md`), built against the server that `pg_config` belongs
/// to. The files end up in `zig-out/pg`, laid out like an installation:
/// `lib/zchem.{so,dylib}` and `share/extension/zchem.control`, `zchem--*.sql`.
fn addPgExtension(
    b: *std.Build,
    library: *std.Build.Module,
    target: std.Build.ResolvedTarget,
    optimize: std.builtin.OptimizeMode,
) void {
    const step = b.step("pg", "Build the PostgreSQL extension (needs -Dpg-config)");
    const pg_config = b.option([]const u8, "pg-config", "pg_config of the PostgreSQL to build the extension for") orelse {
        step.dependOn(&b.addFail("the pg step needs -Dpg-config=/path/to/pg_config").step);
        return;
    };
    const include_dir = std.mem.trim(u8, b.run(&.{ pg_config, "--includedir-server" }), " \r\n");

    const module = b.createModule(.{
        .root_source_file = b.path("pg/src/glue.zig"),
        .target = target,
        .optimize = optimize,
        .link_libc = true,
        .imports = &.{.{ .name = "zchem", .module = library }},
    });
    module.addIncludePath(.{ .cwd_relative = include_dir });
    if (target.result.os.tag == .linux) module.addIncludePath(b.path("pg/src/compat"));
    module.addCSourceFile(.{
        .file = b.path("pg/src/zchem_pg.c"),
        .flags = &.{ "-std=gnu11", "-fno-strict-aliasing", "-fwrapv", "-Wall", "-Wmissing-prototypes" },
    });

    const lib = b.addLibrary(.{ .name = "zchem", .linkage = .dynamic, .root_module = module });
    // The server's own symbols are resolved when it loads the module.
    lib.linker_allow_shlib_undefined = true;

    // PostgreSQL loads `zchem` plus the platform's suffix, without `lib`.
    const suffix = if (target.result.os.tag.isDarwin()) ".dylib" else target.result.dynamicLibSuffix();
    const install_lib = b.addInstallFileWithDir(lib.getEmittedBin(), .{ .custom = "pg/lib" }, b.fmt("zchem{s}", .{suffix}));
    step.dependOn(&install_lib.step);
    step.dependOn(&b.addInstallFileWithDir(b.path("pg/zchem.control"), .{ .custom = "pg/share/extension" }, "zchem.control").step);
    step.dependOn(&b.addInstallFileWithDir(b.path("pg/sql/zchem--0.1.sql"), .{ .custom = "pg/share/extension" }, "zchem--0.1.sql").step);
}

/// `zig build wasm`: `zig-out/wasm/zchem.wasm`, the library for browsers and
/// Node (`src/wasm_api.zig`, wrapped by `web/zchem.js`). Built for
/// `wasm32-freestanding`, `ReleaseSmall` unless `-Doptimize` says otherwise.
/// `-Dwasm-profile=small` leaves out the RDKit descriptor list,
/// fingerprints, standardization and 3D embedding; `-Dwasm-mordred` adds
/// mordred's 2D descriptors. `zig build test-wasm` runs `web/test.mjs` with
/// Node against the build.
fn addWasm(b: *std.Build, optimize: std.builtin.OptimizeMode) void {
    const Profile = enum { full, small };
    const profile = b.option(Profile, "wasm-profile", "Features of the wasm build: full (default) or small") orelse .full;
    const mordred = b.option(bool, "wasm-mordred", "Include mordred's 2D descriptors in the wasm build") orelse false;
    const wasm_optimize: std.builtin.OptimizeMode = if (b.user_input_options.contains("optimize")) optimize else .ReleaseSmall;
    const wasm_target = b.resolveTargetQuery(.{ .cpu_arch = .wasm32, .os_tag = .freestanding });

    const options = b.addOptions();
    options.addOption(bool, "full", profile == .full);
    options.addOption(bool, "mordred", mordred);

    const exe = b.addExecutable(.{
        .name = "zchem",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/wasm_api.zig"),
            .target = wasm_target,
            .optimize = wasm_optimize,
            .single_threaded = true,
            .imports = &.{.{ .name = "wasm_options", .module = options.createModule() }},
        }),
    });
    exe.entry = .disabled;
    exe.rdynamic = true;
    // Deep recursion (canonical ranking, ring perception) needs more than
    // the default 1 MiB of stack.
    exe.stack_size = 8 * 1024 * 1024;
    const install = b.addInstallArtifact(exe, .{ .dest_dir = .{ .override = .{ .custom = "wasm" } } });
    const step = b.step("wasm", "Build zig-out/wasm/zchem.wasm (WebAssembly for browsers and Node)");
    step.dependOn(&install.step);

    const test_step = b.step("test-wasm", "Build the wasm module and run web/test.mjs with Node");
    const node = b.findProgram(&.{"node"}, &.{}) catch {
        test_step.dependOn(&b.addSystemCommand(&.{ "echo", "test-wasm: node is not on PATH, skipping the wasm tests" }).step);
        return;
    };
    const run = b.addSystemCommand(&.{ node, "web/test.mjs" });
    run.step.dependOn(&install.step);
    run.step.dependOn(b.getInstallStep());
    test_step.dependOn(&run.step);
}
