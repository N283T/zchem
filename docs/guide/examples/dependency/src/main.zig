const std = @import("std");
const zchem = @import("zchem");

pub fn main() !void {
    const allocator = std.heap.page_allocator;
    var mol = try zchem.parseSmiles(allocator, "OC(=O)[C@H](C)N", .{});
    defer mol.deinit();
    const smiles = try zchem.writeSmiles(allocator, &mol, .{});
    defer allocator.free(smiles);
    std.debug.print("{s}\n", .{smiles});
}
