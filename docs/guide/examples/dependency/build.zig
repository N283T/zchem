const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // region: build
    const zchem = b.dependency("zchem", .{ .target = target, .optimize = optimize });
    const exe = b.addExecutable(.{
        .name = "guide-app",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{.{ .name = "zchem", .module = zchem.module("zchem") }},
        }),
    });
    // endregion
    b.installArtifact(exe);

    const run = b.addRunArtifact(exe);
    b.step("run", "Run the example").dependOn(&run.step);
}
