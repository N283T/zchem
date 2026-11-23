//! mordred's 2D molecular descriptors (mordred 1.2 and its maintained fork
//! mordredcommunity, BSD-3-Clause; see THIRD_PARTY_NOTICES.md).
//!
//! Every descriptor carries the name mordred prints for it (`nAcid`,
//! `SpMax_A`, `ATS0dv`, ...) and `Calculator.calc` returns the values in
//! mordred's order (`Calculator(descriptors, ignore_3D=True)`), one
//! `Value` per name: a number, or missing where mordred returns a `Missing`
//! or `Error` object or NaN, with the reason.
//!
//! ```zig
//! var calc = try zchem.mordred.Calculator.init(gpa);
//! defer calc.deinit();
//! const values = try calc.calcAll(gpa, &mol);
//! defer gpa.free(values);
//! for (zchem.mordred.names, values) |name, v| ...
//! ```
//!
//! The families live under `mordred/`, one file per mordred module or a
//! few grouped; `mordred/context.zig` holds the per-molecule views (with
//! and without explicit hydrogens, Kekulized or not) and caches they share.
//! Differences from mordred are listed in `docs/mordred-differences.md`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Mol = @import("mol.zig").Mol;

pub const context = @import("mordred/context.zig");
pub const properties = @import("mordred/properties.zig");
pub const Value = context.Value;
pub const Reason = context.Reason;
pub const Family = context.Family;
pub const Shared = context.Shared;

const simple = @import("mordred/simple.zig");
const moe = @import("mordred/moe.zig");
const graph_indices = @import("mordred/graph_indices.zig");
const paths = @import("mordred/paths.zig");
const information = @import("mordred/information.zig");
const autocorrelation = @import("mordred/autocorrelation.zig");
const estate = @import("mordred/estate.zig");
const eta = @import("mordred/eta.zig");
const matrices = @import("mordred/matrices.zig");

/// The families zchem implements, in mordred's order (module names sorted).
pub const families = [_]Family{
    graph_indices.abc_index,
    simple.acid_base,
    matrices.adjacency_matrix,
    simple.aromatic,
    simple.atom_count,
    autocorrelation.autocorrelation,
    matrices.bcut,
    graph_indices.balaban_j,
    matrices.barysz_matrix,
    graph_indices.bertz_ct,
    simple.bond_count,
    simple.cpsa,
    simple.carbon_types,
    paths.chi,
    simple.constitutional,
    matrices.detour_matrix,
    matrices.distance_matrix,
    estate.estate,
    graph_indices.eccentric_connectivity,
    eta.eta,
    simple.fragment_complexity,
    simple.framework,
    simple.hydrogen_bond,
    information.information_content,
    paths.kappa_shape_index,
    simple.lipinski,
    simple.log_s,
    simple.mc_gowan_volume,
    moe.moe_type,
    graph_indices.molecular_distance_edge,
    paths.molecular_id,
    paths.path_count,
    simple.polarizability,
    simple.ring_count,
    simple.rotatable_bond,
    simple.slogp,
    simple.topo_psa,
    graph_indices.topological_charge,
    graph_indices.topological_index,
    simple.vdw_volume_abc,
    graph_indices.vertex_adjacency_information,
    graph_indices.walk_count,
    simple.weight,
    graph_indices.wiener_index,
    graph_indices.zagreb_index,
};

/// Descriptor names, in the order of the values.
pub const names: []const []const u8 = blk: {
    var out: []const []const u8 = &.{};
    for (families) |f| out = out ++ f.names;
    break :blk out;
};

/// Holds the compiled patterns and tables; build one and reuse it for every
/// molecule.
pub const Calculator = struct {
    shared: Shared,

    pub fn init(allocator: Allocator) Allocator.Error!Calculator {
        return .{ .shared = try Shared.init(allocator) };
    }

    pub fn deinit(self: *Calculator) void {
        self.shared.deinit();
    }

    /// Fills `out` (one entry per name) for a sanitized molecule. Scratch
    /// memory comes from an arena over `allocator` and is released before
    /// returning.
    pub fn calc(self: *const Calculator, allocator: Allocator, mol: *Mol, out: []Value) Allocator.Error!void {
        std.debug.assert(out.len == names.len);
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        var ctx = try context.Context.init(arena.allocator(), &self.shared, mol);
        var k: usize = 0;
        inline for (families) |f| {
            try f.compute(&ctx, out[k..][0..f.names.len]);
            k += f.names.len;
        }
    }

    /// `calc` into a new slice owned by the caller.
    pub fn calcAll(self: *const Calculator, allocator: Allocator, mol: *Mol) Allocator.Error![]Value {
        const out = try allocator.alloc(Value, names.len);
        errdefer allocator.free(out);
        try self.calc(allocator, mol, out);
        return out;
    }
};

/// All descriptors of one molecule, with a calculator built for the call.
/// For many molecules keep a `Calculator` instead.
pub fn calcAll(allocator: Allocator, mol: *Mol) Allocator.Error![]Value {
    var calculator = try Calculator.init(allocator);
    defer calculator.deinit();
    return calculator.calcAll(allocator, mol);
}

/// Index of a descriptor by its mordred name.
pub fn indexOf(name: []const u8) ?usize {
    for (names, 0..) |n, i| {
        if (std.mem.eql(u8, n, name)) return i;
    }
    return null;
}

test {
    _ = properties;
    _ = @import("mordred/eigen.zig");
    _ = @import("mordred/tests.zig");
}
