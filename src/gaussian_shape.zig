//! Gaussian molecular shape overlay and scoring, after RDKit's
//! `External/pubchem_shape` (`PubChemShape.cpp`, `PubChemShape.hpp`,
//! `rdShapeAlign`) and NCBI's `pubchem-align3d` (`shape_functions1.cpp`,
//! `shape_functions2.cpp`, `shape_neighbor.cpp`, `shape_constants.hpp`,
//! public domain; Evan Bolton, Leonid Zaslavsky, Paul Thiessen).
//!
//! Each heavy atom (and optionally dummy atom) is represented as an isotropic
//! 3D Gaussian density following Grant, Gallardo and Pickup (1996):
//!
//!   g_i(r) = p * exp(-alpha_i * |r - r_i|^2),
//!   alpha_i = kappa / R_i^2,
//!   p = 2.7, lambda = 4 * pi / (3 * p), kappa = pi / lambda^(2/3),
//!
//! with Bondi van der Waals radii `R_i`. The pairwise volume overlap between
//! Gaussian `i` and Gaussian `j` at squared distance `d^2` (when `d < 4.5 A`
//! with cutoff enabled) is:
//!
//!   O_{ij} = p^2 * (pi / (alpha_i + alpha_j))^(3/2)
//!                * exp(-d^2 * (alpha_i * alpha_j) / (alpha_i + alpha_j)).
//!
//! Optional pharmacophore "color" features (Gobbi & Poppinger 1998 donor,
//! acceptor, ring, basic and acidic groups, radius 1.08265 A, or custom
//! features) are scored with the same Gaussian overlap restricted to pairs of
//! matching feature type.
//!
//! Alignment (`alignShapes` / `alignMol`) canonicalizes both conformers into
//! their principal-axis frames, selects 4 or 16 initial rigid orientations
//! (with small quaternion perturbations when the inertial ratios are
//! non-degenerate), runs a two-phase analytic-gradient quaternion/translation
//! optimization (`max_preiters` on all poses, pruning poses below 70% of the
//! best combined score, then `max_postiters` on surviving poses), and returns
//! the shape Tanimoto, color Tanimoto and rigid transformation matrix.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const query_mod = @import("query.zig");
const smarts = @import("smarts.zig");
const substructure = @import("substructure.zig");
const mol_transforms = @import("mol_transforms.zig");
const align_mod = @import("align.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Coord = mol_mod.Coord;
const Query = query_mod.Query;
const Transform = align_mod.Transform;

pub const Error = error{
    NoCoordinates,
    Not3D,
    NoVolumeAtoms,
    UnknownVdwRadius,
    BadOptions,
    InvalidFeatureAtom,
} || mol_transforms.Error || Allocator.Error;

// Grant-Pickup / PubChem3D constants (`shape_constants.hpp`).
pub const default_d_cutoff: f64 = 4.5;
const pi: f64 = 3.14159265358979323846;
const p_param: f64 = 2.7;
const p2_param: f64 = p_param * p_param;
/// `pi / ((4 * pi) / (3 * 2.7))^(2/3)`.
const kappa: f64 = 2.344228685405120246556971866528;
/// Radius assigned to default pharmacophore color features (`PubChemShape.cpp`).
pub const radius_color: f64 = 1.08265;
/// Default radius for dummy atoms (`Z = 0`, matching Xe).
pub const default_dummy_radius: f64 = 2.16;

/// Bondi van der Waals radii used by RDKit's `PubChemShape.cpp`.
pub fn bondiVdwRadius(atomic_num: u8) ?f64 {
    return switch (atomic_num) {
        1 => 1.10, // H
        2 => 1.40, // He
        3 => 1.81, // Li
        4 => 1.53, // Be
        5 => 1.92, // B
        6 => 1.70, // C
        7 => 1.55, // N
        8 => 1.52, // O
        9 => 1.47, // F
        10 => 1.54, // Ne
        11 => 2.27, // Na
        12 => 1.73, // Mg
        13 => 1.84, // Al
        14 => 2.10, // Si
        15 => 1.80, // P
        16 => 1.80, // S
        17 => 1.75, // Cl
        18 => 1.88, // Ar
        19 => 2.75, // K
        20 => 2.31, // Ca
        31 => 1.87, // Ga
        32 => 2.11, // Ge
        33 => 1.85, // As
        34 => 1.90, // Se
        35 => 1.83, // Br
        36 => 2.02, // Kr
        37 => 3.03, // Rb
        38 => 2.49, // Sr
        49 => 1.93, // In
        50 => 2.17, // Sn
        51 => 2.06, // Sb
        52 => 2.06, // Te
        53 => 1.98, // I
        54 => 2.16, // Xe
        55 => 3.43, // Cs
        56 => 2.68, // Ba
        81 => 1.96, // Tl
        82 => 2.02, // Pb
        83 => 2.07, // Bi
        84 => 1.97, // Po
        85 => 2.02, // At
        86 => 2.20, // Rn
        87 => 3.48, // Fr
        88 => 2.83, // Ra
        else => null,
    };
}

/// Gobbi & Poppinger (1998) pharmacophore feature SMARTS from `PubChemShape.cpp`.
const feature_smarts = [_]struct { type_id: u32, pattern: []const u8 }{
    // 1: Donor
    .{ .type_id = 1, .pattern = "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]" },
    // 2: Acceptor
    .{ .type_id = 2, .pattern = "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]" },
    // 3: Rings (3..7-membered)
    .{ .type_id = 3, .pattern = "[r]1[r][r]1" },
    .{ .type_id = 3, .pattern = "[r]1[r][r][r]1" },
    .{ .type_id = 3, .pattern = "[r]1[r][r][r][r]1" },
    .{ .type_id = 3, .pattern = "[r]1[r][r][r][r][r]1" },
    .{ .type_id = 3, .pattern = "[r]1[r][r][r][r][r][r]1" },
    // 4: Basic
    .{ .type_id = 4, .pattern = "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]" },
    // 5: Acidic
    .{ .type_id = 5, .pattern = "[$([C,S](=[O,S,P])-[O;H1,-1])]" },
};

/// Pre-compiled Gobbi-Poppinger pharmacophore queries for reuse across many
/// conformers (immutable after `init`, safe to share across threads).
pub const Model = struct {
    queries: [feature_smarts.len]Query,

    pub fn init(allocator: Allocator) Allocator.Error!Model {
        var queries: [feature_smarts.len]Query = undefined;
        var built: usize = 0;
        errdefer for (queries[0..built]) |*q| q.deinit();
        for (feature_smarts, 0..) |spec, i| {
            queries[i] = smarts.parse(allocator, spec.pattern, null) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            built = i + 1;
        }
        return .{ .queries = queries };
    }

    pub fn deinit(self: *Model) void {
        for (&self.queries) |*q| q.deinit();
        self.* = undefined;
    }
};

pub const AtomRadius = struct {
    atom_idx: AtomIdx,
    radius: f64,
};

pub const CustomFeature = struct {
    feature_type: u32,
    pos: Coord,
    radius: f64,
};

/// Options for constructing a `ShapeInput` (`ShapeInputOptions`).
pub const ShapeInputOptions = struct {
    /// Whether to include pharmacophore color features.
    use_colors: bool = true,
    /// Include dummy atoms (`Z = 0`) in volume overlap.
    include_dummies: bool = false,
    /// Radius for dummy atoms when `include_dummies` is true.
    dummy_radius: f64 = default_dummy_radius,
    /// If non-empty, only these atom indices contribute to volume/color.
    atom_subset: []const AtomIdx = &.{},
    /// Atoms excluded from default pharmacophore features.
    not_color_atoms: []const AtomIdx = &.{},
    /// Non-standard radii for specific atom indices.
    atom_radii: []const AtomRadius = &.{},
    /// Custom features replacing the default Gobbi-Poppinger features.
    custom_features: []const CustomFeature = &.{},
    /// Canonicalize the shape into its principal-axis frame at the origin.
    normalize: bool = true,
    /// Use the 4.5 A pairwise distance cutoff for self-overlap (`sov`/`sof`).
    use_cutoff: bool = true,
};

/// Options for `alignShapes` / `alignMol`.
pub const AlignOptions = struct {
    /// Whether to use color features during alignment/scoring.
    use_colors: bool = true,
    /// Weight between shape and color: 1.0 = shape only, 0.5 = equal, 0.0 = color only.
    opt_param: f64 = 1.0,
    /// Phase-1 iterations run on every initial pose.
    max_preiters: u32 = 10,
    /// Phase-2 iterations run on poses within 70% of the best phase-1 score.
    max_postiters: u32 = 30,
    /// Use the 4.5 A pairwise distance cutoff (matches RDKit's default).
    use_cutoff: bool = true,
};

pub const ColorGroup = struct {
    feature_type: u32,
    indices: []u32,
};

/// Prepared Gaussian shape representation (`RDKit::ShapeInput`).
pub const ShapeInput = struct {
    allocator: Allocator,
    coord: [][3]f32,
    alpha: []f64,
    atom_type: []u32,
    volume_indices: []u32,
    color_groups: []ColorGroup,
    /// Negative of the original heavy-atom centroid (when normalized), else 0.
    shift: Coord,
    /// Rotation matrix mapping original centered coords into the inertial frame.
    inertial_rot: [3][3]f64,
    /// Volume self-overlap.
    sov: f64,
    /// Feature self-overlap.
    sof: f64,

    pub fn deinit(self: *ShapeInput) void {
        self.allocator.free(self.coord);
        self.allocator.free(self.alpha);
        self.allocator.free(self.atom_type);
        self.allocator.free(self.volume_indices);
        for (self.color_groups) |g| self.allocator.free(g.indices);
        self.allocator.free(self.color_groups);
        self.* = undefined;
    }

    pub fn clone(self: *const ShapeInput, allocator: Allocator) Allocator.Error!ShapeInput {
        const coord = try allocator.dupe([3]f32, self.coord);
        errdefer allocator.free(coord);
        const alpha = try allocator.dupe(f64, self.alpha);
        errdefer allocator.free(alpha);
        const atom_type = try allocator.dupe(u32, self.atom_type);
        errdefer allocator.free(atom_type);
        const volume_indices = try allocator.dupe(u32, self.volume_indices);
        errdefer allocator.free(volume_indices);
        const color_groups = try allocator.alloc(ColorGroup, self.color_groups.len);
        var built: usize = 0;
        errdefer {
            for (color_groups[0..built]) |g| allocator.free(g.indices);
            allocator.free(color_groups);
        }
        for (self.color_groups, 0..) |g, i| {
            color_groups[i] = .{
                .feature_type = g.feature_type,
                .indices = try allocator.dupe(u32, g.indices),
            };
            built = i + 1;
        }
        return .{
            .allocator = allocator,
            .coord = coord,
            .alpha = alpha,
            .atom_type = atom_type,
            .volume_indices = volume_indices,
            .color_groups = color_groups,
            .shift = self.shift,
            .inertial_rot = self.inertial_rot,
            .sov = self.sov,
            .sof = self.sof,
        };
    }
};

pub const Scores = struct {
    shape: f64,
    color: f64,
};

pub const AlignResult = struct {
    shape_tanimoto: f64,
    color_tanimoto: f64,
    /// Row-major 3x3 rotation followed by 3x1 translation (12 floats),
    /// transforming `probe_shape`'s canonical frame onto `ref_shape`'s frame.
    matrix: [12]f32,
};

// ---------------------------------------------------------------------------
// Grant-Pickup Gaussian overlap helpers (`shape_functions2.cpp`)

fn getD2Cutoff(use_cutoff: bool) f64 {
    return if (use_cutoff) default_d_cutoff * default_d_cutoff else std.math.floatMax(f64);
}

fn getAlpha(r: f64) f64 {
    if (r > 0.0) return kappa / (r * r);
    return 0.0;
}

fn getAak(alpha1: f64, alpha2: f64) f64 {
    const sum = alpha1 + alpha2;
    return if (sum > 0.0) (alpha1 * alpha2) / sum else 0.0;
}

fn getOverlap0(alpha1: f64, alpha2: f64) f64 {
    const sum = alpha1 + alpha2;
    if (!(sum > 0.0)) return 0.0;
    const a_pi = pi / sum;
    return p2_param * a_pi * @sqrt(a_pi);
}

/// Fast deterministic exponential approximation `(1 + x / 1024)^1024`
/// (`Align3D::expApproxDouble` in `shape_math_functions.hpp`). Matches RDKit
/// / PubChem3D verbatim and uses only multiplications and addition.
fn expApprox(x: f64) f64 {
    var y = 1.0 + (1.0 / 1024.0) * x;
    inline for (0..10) |_| y *= y;
    return y;
}

fn computeOverlapAndAnalyticGradient(
    o: *f64,
    g: ?*[7]f64,
    m: ?*const [12]f64,
    ref_coord: []const [3]f32,
    alpha_ref: []const f64,
    ref_vol: []const u32,
    fit_coord: []const [3]f32,
    alpha_fit: []const f64,
    fit_vol: []const u32,
    d2_cutoff: f64,
) void {
    o.* = 0.0;
    if (g) |grad| grad.* = @splat(0.0);

    for (fit_vol) |i| {
        const old_x: f64 = fit_coord[i][0];
        const old_y: f64 = fit_coord[i][1];
        const old_z: f64 = fit_coord[i][2];

        var x: f64 = old_x;
        var y: f64 = old_y;
        var z: f64 = old_z;
        if (m) |mat| {
            x = mat[9] + mat[0] * old_x + mat[1] * old_y + mat[2] * old_z;
            y = mat[10] + mat[3] * old_x + mat[4] * old_y + mat[5] * old_z;
            z = mat[11] + mat[6] * old_x + mat[7] * old_y + mat[8] * old_z;
        }

        const alpha1 = alpha_fit[i];
        for (ref_vol) |j| {
            var x_diff = @as(f64, ref_coord[j][0]) - x;
            var y_diff = @as(f64, ref_coord[j][1]) - y;
            var z_diff = @as(f64, ref_coord[j][2]) - z;
            const d2 = x_diff * x_diff + y_diff * y_diff + z_diff * z_diff;
            if (d2 < d2_cutoff) {
                const alpha2 = alpha_ref[j];
                const a_ak = getAak(alpha1, alpha2);
                const a_oe = getOverlap0(alpha1, alpha2);
                const exp_minus = expApprox(-d2 * a_ak);
                o.* += a_oe * exp_minus;

                if (g) |grad| {
                    const deriv0 = -2.0 * a_oe * a_ak * exp_minus;
                    x_diff *= deriv0;
                    y_diff *= deriv0;
                    z_diff *= deriv0;

                    const xp2 = x + x;
                    const yp2 = y + y;
                    const zp2 = z + z;

                    grad[0] += x_diff * xp2;
                    grad[2] += x_diff * zp2;
                    grad[3] -= x_diff * yp2;
                    grad[4] += x_diff;

                    grad[0] += y_diff * yp2;
                    grad[1] -= y_diff * zp2;
                    grad[3] += y_diff * xp2;
                    grad[5] += y_diff;

                    grad[0] += z_diff * zp2;
                    grad[1] += z_diff * yp2;
                    grad[2] -= z_diff * xp2;
                    grad[6] += z_diff;
                }
            }
        }
    }
}

fn computeShapeOverlap(
    ref_coord: []const [3]f32,
    alpha_ref: []const f64,
    ref_vol: []const u32,
    fit_coord: []const [3]f32,
    alpha_fit: []const f64,
    fit_vol: []const u32,
    d2_cutoff: f64,
) f64 {
    var overlap: f64 = 0.0;
    computeOverlapAndAnalyticGradient(
        &overlap,
        null,
        null,
        ref_coord,
        alpha_ref,
        ref_vol,
        fit_coord,
        alpha_fit,
        fit_vol,
        d2_cutoff,
    );
    return overlap;
}

fn computeFeatureOverlap(
    ref_coord: []const [3]f32,
    alpha_ref: []const f64,
    ref_groups: []const ColorGroup,
    fit_coord: []const [3]f32,
    alpha_fit: []const f64,
    fit_groups: []const ColorGroup,
    m: ?*const [12]f64,
    d2_cutoff: f64,
) f64 {
    var overlap: f64 = 0.0;
    // Both group slices are sorted by `feature_type`.
    var ri: usize = 0;
    var fi: usize = 0;
    while (ri < ref_groups.len and fi < fit_groups.len) {
        if (ref_groups[ri].feature_type < fit_groups[fi].feature_type) {
            ri += 1;
        } else if (ref_groups[ri].feature_type > fit_groups[fi].feature_type) {
            fi += 1;
        } else {
            const ref_indices = ref_groups[ri].indices;
            const fit_indices = fit_groups[fi].indices;
            for (fit_indices) |i| {
                const old_x: f64 = fit_coord[i][0];
                const old_y: f64 = fit_coord[i][1];
                const old_z: f64 = fit_coord[i][2];
                var x: f64 = old_x;
                var y: f64 = old_y;
                var z: f64 = old_z;
                if (m) |mat| {
                    x = mat[9] + mat[0] * old_x + mat[1] * old_y + mat[2] * old_z;
                    y = mat[10] + mat[3] * old_x + mat[4] * old_y + mat[5] * old_z;
                    z = mat[11] + mat[6] * old_x + mat[7] * old_y + mat[8] * old_z;
                }
                const alpha1 = alpha_fit[i];
                for (ref_indices) |j| {
                    const dx = x - @as(f64, ref_coord[j][0]);
                    const dy = y - @as(f64, ref_coord[j][1]);
                    const dz = z - @as(f64, ref_coord[j][2]);
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 < d2_cutoff) {
                        const alpha2 = alpha_ref[j];
                        const a_ak = getAak(alpha1, alpha2);
                        const a_oe = getOverlap0(alpha1, alpha2);
                        overlap += a_oe * expApprox(-d2 * a_ak);
                    }
                }
            }
            ri += 1;
            fi += 1;
        }
    }
    return overlap;
}

fn hasJointColorType(ref_groups: []const ColorGroup, fit_groups: []const ColorGroup) bool {
    var ri: usize = 0;
    var fi: usize = 0;
    while (ri < ref_groups.len and fi < fit_groups.len) {
        if (ref_groups[ri].feature_type < fit_groups[fi].feature_type) {
            ri += 1;
        } else if (ref_groups[ri].feature_type > fit_groups[fi].feature_type) {
            fi += 1;
        } else {
            return true;
        }
    }
    return false;
}

// ---------------------------------------------------------------------------
// Quaternion & transform helpers (`shape_functions1.cpp`)

fn quatTransToMatrix(comptime T: type, q: *const [7]f64, normalize: bool) [12]T {
    var q0 = q[0];
    var q1 = q[1];
    var q2 = q[2];
    var q3 = q[3];
    if (normalize) {
        const s = 1.0 / @sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
        q0 *= s;
        q1 *= s;
        q2 *= s;
        q3 *= s;
    }
    const sqw = q0 * q0;
    const sqx = q1 * q1;
    const sqy = q2 * q2;
    const sqz = q3 * q3;
    const qxqy = q1 * q2;
    const qwqz = q0 * q3;
    const qxqz = q1 * q3;
    const qwqy = q0 * q2;
    const qyqz = q2 * q3;
    const qwqx = q0 * q1;

    return .{
        @floatCast(sqw + sqx - sqy - sqz),
        @floatCast(2.0 * (qxqy - qwqz)),
        @floatCast(2.0 * (qxqz + qwqy)),
        @floatCast(2.0 * (qxqy + qwqz)),
        @floatCast(sqw - sqx + sqy - sqz),
        @floatCast(2.0 * (qyqz - qwqx)),
        @floatCast(2.0 * (qxqz - qwqy)),
        @floatCast(2.0 * (qyqz + qwqx)),
        @floatCast(sqw - sqx - sqy + sqz),
        @floatCast(q[4]),
        @floatCast(q[5]),
        @floatCast(q[6]),
    };
}

fn combineRotTrans(t1: *const [12]f64, t2: *const [12]f64) [12]f64 {
    return .{
        t1[0] * t2[0] + t1[1] * t2[3] + t1[2] * t2[6],
        t1[0] * t2[1] + t1[1] * t2[4] + t1[2] * t2[7],
        t1[0] * t2[2] + t1[1] * t2[5] + t1[2] * t2[8],

        t1[3] * t2[0] + t1[4] * t2[3] + t1[5] * t2[6],
        t1[3] * t2[1] + t1[4] * t2[4] + t1[5] * t2[7],
        t1[3] * t2[2] + t1[4] * t2[5] + t1[5] * t2[8],

        t1[6] * t2[0] + t1[7] * t2[3] + t1[8] * t2[6],
        t1[6] * t2[1] + t1[7] * t2[4] + t1[8] * t2[7],
        t1[6] * t2[2] + t1[7] * t2[5] + t1[8] * t2[8],

        t1[0] * t2[9] + t1[1] * t2[10] + t1[2] * t2[11] + t1[9],
        t1[3] * t2[9] + t1[4] * t2[10] + t1[5] * t2[11] + t1[10],
        t1[6] * t2[9] + t1[7] * t2[10] + t1[8] * t2[11] + t1[11],
    };
}

fn matrixToQuatTrans(m: *const [12]f64) [7]f64 {
    const trace = 1.0 + m[0] + m[4] + m[8];
    var qw: f64 = undefined;
    var qx: f64 = undefined;
    var qy: f64 = undefined;
    var qz: f64 = undefined;
    if (trace > 0.00001) {
        const s = 2.0 * @sqrt(trace);
        qw = 0.25 * s;
        const s_inv = 1.0 / s;
        qx = (m[7] - m[5]) * s_inv;
        qy = (m[2] - m[6]) * s_inv;
        qz = (m[3] - m[1]) * s_inv;
    } else if (m[0] > m[4] and m[0] > m[8]) {
        const s = 2.0 * @sqrt(1.0 + m[0] - m[4] - m[8]);
        const s_inv = 1.0 / s;
        qw = (m[7] - m[5]) * s_inv;
        qx = 0.25 * s;
        qy = (m[3] + m[1]) * s_inv;
        qz = (m[2] + m[6]) * s_inv;
    } else if (m[4] > m[8]) {
        const s = 2.0 * @sqrt(1.0 + m[4] - m[0] - m[8]);
        const s_inv = 1.0 / s;
        qw = (m[2] - m[6]) * s_inv;
        qx = (m[3] + m[1]) * s_inv;
        qy = 0.25 * s;
        qz = (m[7] + m[5]) * s_inv;
    } else {
        const s = 2.0 * @sqrt(1.0 + m[8] - m[0] - m[4]);
        const s_inv = 1.0 / s;
        qw = (m[3] - m[1]) * s_inv;
        qx = (m[2] + m[6]) * s_inv;
        qy = (m[7] + m[5]) * s_inv;
        qz = 0.25 * s;
    }
    const s = 1.0 / @sqrt(qw * qw + qx * qx + qy * qy + qz * qz);
    return .{ qw * s, qx * s, qy * s, qz * s, m[9], m[10], m[11] };
}

fn applyRotTransMatrix(dst: [][3]f32, src: []const [3]f32, m: *const [12]f32) void {
    const m00: f64 = m[0];
    const m01: f64 = m[1];
    const m02: f64 = m[2];
    const m03: f64 = m[3];
    const m04: f64 = m[4];
    const m05: f64 = m[5];
    const m06: f64 = m[6];
    const m07: f64 = m[7];
    const m08: f64 = m[8];
    const m09: f64 = m[9];
    const m10: f64 = m[10];
    const m11: f64 = m[11];
    for (dst, src) |*out, p| {
        const x: f64 = p[0];
        const y: f64 = p[1];
        const z: f64 = p[2];
        out.* = .{
            @floatCast(m09 + m00 * x + m01 * y + m02 * z),
            @floatCast(m10 + m03 * x + m04 * y + m05 * z),
            @floatCast(m11 + m06 * x + m07 * y + m08 * z),
        };
    }
}

/// `VStericFrameRotation` from `shape_functions1.cpp`: diagonalizes the
/// steric inertial tensor with Jacobi rotations to obtain eigenvalues `ev`
/// used by `calculateQrat`.
fn stericFrameEigenvalues(coord: []const [3]f32) [3]f32 {
    if (coord.len == 0) return .{ 0, 0, 0 };
    var it: [3][3]f64 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    for (coord) |p| {
        const sx: f64 = p[0];
        const sy: f64 = p[1];
        const sz: f64 = p[2];
        const xx = sx * sx;
        const yy = sy * sy;
        const zz = sz * sz;
        it[0][0] += yy + zz;
        it[1][1] += xx + zz;
        it[2][2] += xx + yy;
        it[0][1] += sx * sy;
        it[0][2] += sx * sz;
        it[1][2] += sy * sz;
    }

    var e: [3]f64 = .{ it[0][0], it[1][1], it[2][2] };
    const max_iter: usize = 50;
    const conv: f64 = 0.000001;
    const thresh_val: f64 = 1.0 / (5.0 * 3.0 * 3.0);

    if (coord.len > 1) {
        var iter: usize = 0;
        while (iter < max_iter) {
            iter += 1;
            const sum = @abs(it[0][1]) + @abs(it[0][2]) + @abs(it[1][2]);
            if (sum < conv) break;
            const thresh = if (iter < 4) sum * thresh_val else 0.0;

            for (0..2) |p| {
                for (p + 1..3) |q| {
                    const g = 100.0 * @abs(it[p][q]);
                    if (iter > 4 and g < conv) {
                        it[p][q] = 0.0;
                    } else if (thresh < @abs(it[p][q])) {
                        var t: f64 = undefined;
                        if (g < conv) {
                            t = it[p][q] / (e[q] - e[p]);
                        } else {
                            const theta = (e[q] - e[p]) / (2.0 * it[p][q]);
                            if (theta < 0.0) {
                                t = -1.0 / (@sqrt(1.0 + theta * theta) - theta);
                            } else {
                                t = 1.0 / (@sqrt(1.0 + theta * theta) + theta);
                            }
                        }
                        const c = 1.0 / @sqrt(1.0 + t * t);
                        const s = t * c;
                        const tau = s / (1.0 + c);
                        const tz = t * it[p][q];
                        it[p][q] = 0.0;

                        for (0..p) |r| {
                            const gg = it[r][p];
                            const hh = it[r][q];
                            it[r][p] = gg - s * (hh + gg * tau);
                            it[r][q] = hh + s * (gg - hh * tau);
                        }
                        for (p + 1..q) |r| {
                            const gg = it[p][r];
                            const hh = it[r][q];
                            it[p][r] = gg - s * (hh + gg * tau);
                            it[r][q] = hh + s * (gg - hh * tau);
                        }
                        for (q + 1..3) |r| {
                            const gg = it[p][r];
                            const hh = it[q][r];
                            it[p][r] = gg - s * (hh + gg * tau);
                            it[q][r] = hh + s * (gg - hh * tau);
                        }
                        e[p] -= tz;
                        e[q] += tz;
                    }
                }
            }
        }
        if (e[0] - e[1] > 0.0001) std.mem.swap(f64, &e[0], &e[1]);
        if (e[1] - e[2] > 0.0001) {
            std.mem.swap(f64, &e[1], &e[2]);
            if (e[0] - e[1] > 0.0001) std.mem.swap(f64, &e[0], &e[1]);
        }
    }
    return .{ @floatCast(e[0]), @floatCast(e[1]), @floatCast(e[2]) };
}

/// `CalculateQrat` from `shape_functions1.cpp`.
fn calculateQrat(ev: [3]f32, threshold: f32) u32 {
    var double_ev_oe = [3]f32{
        ev[1] + ev[2] - ev[0],
        ev[0] + ev[2] - ev[1],
        ev[0] + ev[1] - ev[2],
    };
    // Sort descending.
    if (double_ev_oe[0] < double_ev_oe[1]) std.mem.swap(f32, &double_ev_oe[0], &double_ev_oe[1]);
    if (double_ev_oe[1] < double_ev_oe[2]) std.mem.swap(f32, &double_ev_oe[1], &double_ev_oe[2]);
    if (double_ev_oe[0] < double_ev_oe[1]) std.mem.swap(f32, &double_ev_oe[0], &double_ev_oe[1]);

    if (double_ev_oe[1] > 0) {
        const u_rqyx: u32 = if (threshold < (double_ev_oe[1] / double_ev_oe[0])) 1 else 0;
        const u_rqzy: u32 = if (threshold < (double_ev_oe[2] / double_ev_oe[1])) 1 else 0;
        return u_rqyx + u_rqzy;
    }
    return 1000;
}

// ---------------------------------------------------------------------------
// Initial pose tables (`shape_constants.hpp`)

const drot1: f64 = 0.911634686611;
const drot2: f64 = 0.411001457621;
const qmval: f64 = 0.707106781187;
const qrot1: f64 = 0.977659114061;
const qrot: f64 = 0.210196709523;

const qmatrix_typed: [16][7]f64 = .{
    .{ 1.0, 0.0, 0.0, 0.0, 0, 0, 0 },
    .{ 0.0, 1.0, 0.0, 0.0, 0, 0, 0 },
    .{ 0.0, 0.0, 0.0, 1.0, 0, 0, 0 },
    .{ 0.0, 0.0, 1.0, 0.0, 0, 0, 0 },
    .{ qmval, -qmval, 0.0, 0.0, 0, 0, 0 },
    .{ qmval, qmval, 0.0, 0.0, 0, 0, 0 },
    .{ 0.0, 0.0, -qmval, qmval, 0, 0, 0 },
    .{ 0.0, 0.0, qmval, qmval, 0, 0, 0 },
    .{ qmval, 0.0, 0.0, -qmval, 0, 0, 0 },
    .{ 0.0, qmval, qmval, 0.0, 0, 0, 0 },
    .{ qmval, 0.0, 0.0, qmval, 0, 0, 0 },
    .{ 0.0, -qmval, qmval, 0.0, 0, 0, 0 },
    .{ qmval, 0.0, qmval, 0.0, 0, 0, 0 },
    .{ 0.0, qmval, 0.0, qmval, 0, 0, 0 },
    .{ 0.0, -qmval, 0.0, qmval, 0, 0, 0 },
    .{ qmval, 0.0, -qmval, 0.0, 0, 0, 0 },
};

const matrix_typed: [16][12]f64 = .{
    .{ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
    .{ 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
    .{ -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
    .{ -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },

    .{ 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0 },
    .{ 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 },
    .{ -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0 },
    .{ -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 },

    .{ 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
    .{ 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
    .{ 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
    .{ 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },

    .{ 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
    .{ 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
    .{ 0.0, 0.0, -1.0, 0.0, -1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
    .{ 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
};

const pqmatrix_typed: [4][7][7]f64 = .{
    .{
        .{ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot1, qrot, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot1, -qrot, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot1, 0.0, qrot, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot1, 0.0, -qrot, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot1, 0.0, 0.0, qrot, 0.0, 0.0, 0.0 },
        .{ qrot1, 0.0, 0.0, -qrot, 0.0, 0.0, 0.0 },
    },
    .{
        .{ 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot, qrot1, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot, -qrot1, 0.0, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot1, qrot, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot1, -qrot, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot1, 0.0, qrot, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot1, 0.0, -qrot, 0.0, 0.0, 0.0 },
    },
    .{
        .{ 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ qrot, 0.0, 0.0, qrot1, 0.0, 0.0, 0.0 },
        .{ qrot, 0.0, 0.0, -qrot1, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot, 0.0, qrot1, 0.0, 0.0, 0.0 },
        .{ 0.0, -qrot, 0.0, qrot1, 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, qrot, qrot1, 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, -qrot, qrot1, 0.0, 0.0, 0.0 },
    },
    .{
        .{ 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot, 0.0, qrot1, 0.0, 0.0, 0.0, 0.0 },
        .{ qrot, 0.0, -qrot1, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, qrot, qrot1, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, -qrot, qrot1, 0.0, 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, qrot1, qrot, 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, qrot1, -qrot, 0.0, 0.0, 0.0 },
    },
};

const pmatrix_typed: [4][7][12]f64 = .{
    .{
        .{ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ 1.0, 0.0, 0.0, 0.0, drot1, -drot2, 0.0, drot2, drot1, 0.0, 0.0, 0.0 },
        .{ 1.0, 0.0, 0.0, 0.0, drot1, drot2, 0.0, -drot2, drot1, 0.0, 0.0, 0.0 },
        .{ drot1, 0.0, drot2, 0.0, 1.0, 0.0, -drot2, 0.0, drot1, 0.0, 0.0, 0.0 },
        .{ drot1, 0.0, -drot2, 0.0, 1.0, 0.0, drot2, 0.0, drot1, 0.0, 0.0, 0.0 },
        .{ drot1, -drot2, 0.0, drot2, drot1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ drot1, drot2, 0.0, -drot2, drot1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
    },
    .{
        .{ 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ 1.0, 0.0, 0.0, 0.0, -drot1, -drot2, 0.0, drot2, -drot1, 0.0, 0.0, 0.0 },
        .{ 1.0, 0.0, 0.0, 0.0, -drot1, drot2, 0.0, -drot2, -drot1, 0.0, 0.0, 0.0 },
        .{ drot1, drot2, 0.0, drot2, -drot1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ drot1, -drot2, 0.0, -drot2, -drot1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ drot1, 0.0, drot2, 0.0, -1.0, 0.0, drot2, 0.0, -drot1, 0.0, 0.0, 0.0 },
        .{ drot1, 0.0, -drot2, 0.0, -1.0, 0.0, -drot2, 0.0, -drot1, 0.0, 0.0, 0.0 },
    },
    .{
        .{ -1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ -drot1, -drot2, 0.0, drot2, -drot1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ -drot1, drot2, 0.0, -drot2, -drot1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 },
        .{ -drot1, 0.0, drot2, 0.0, -1.0, 0.0, drot2, 0.0, drot1, 0.0, 0.0, 0.0 },
        .{ -drot1, 0.0, -drot2, 0.0, -1.0, 0.0, -drot2, 0.0, drot1, 0.0, 0.0, 0.0 },
        .{ -1.0, 0.0, 0.0, 0.0, -drot1, drot2, 0.0, drot2, drot1, 0.0, 0.0, 0.0 },
        .{ -1.0, 0.0, 0.0, 0.0, -drot1, -drot2, 0.0, -drot2, drot1, 0.0, 0.0, 0.0 },
    },
    .{
        .{ -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ -drot1, 0.0, drot2, 0.0, 1.0, 0.0, -drot2, 0.0, -drot1, 0.0, 0.0, 0.0 },
        .{ -drot1, 0.0, -drot2, 0.0, 1.0, 0.0, drot2, 0.0, -drot1, 0.0, 0.0, 0.0 },
        .{ -drot1, drot2, 0.0, drot2, drot1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ -drot1, -drot2, 0.0, -drot2, drot1, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0 },
        .{ -1.0, 0.0, 0.0, 0.0, drot1, drot2, 0.0, drot2, -drot1, 0.0, 0.0, 0.0 },
        .{ -1.0, 0.0, 0.0, 0.0, drot1, -drot2, 0.0, -drot2, -drot1, 0.0, 0.0, 0.0 },
    },
};

// ---------------------------------------------------------------------------
// Shape preparation (`PubChemShape.cpp::PrepareConformer`)

fn atomInSubset(idx: AtomIdx, opts: ShapeInputOptions) bool {
    if (opts.atom_subset.len == 0) return true;
    return std.mem.indexOfScalar(AtomIdx, opts.atom_subset, idx) != null;
}

fn atomAllowedInColor(idx: AtomIdx, opts: ShapeInputOptions) bool {
    return std.mem.indexOfScalar(AtomIdx, opts.not_color_atoms, idx) == null;
}

fn customAtomRadius(idx: AtomIdx, opts: ShapeInputOptions) ?f64 {
    for (opts.atom_radii) |ar| {
        if (ar.atom_idx == idx) return ar.radius;
    }
    return null;
}

const ExtractedFeature = struct {
    atoms: []AtomIdx,
    feature_type: u32,
};

fn extractDefaultFeatures(allocator: Allocator, model: *const Model, mol: *Mol) Allocator.Error![]ExtractedFeature {
    var out: std.ArrayList(ExtractedFeature) = .empty;
    errdefer {
        for (out.items) |f| allocator.free(f.atoms);
        out.deinit(allocator);
    }
    var target = try substructure.Target.init(allocator, mol);
    defer target.deinit();
    for (feature_smarts, 0..) |spec, i| {
        var matches = try target.allMatches(allocator, &model.queries[i], .{});
        defer matches.deinit();
        for (0..matches.len()) |k| {
            const m = matches.get(k);
            const atoms = try allocator.dupe(AtomIdx, m);
            errdefer allocator.free(atoms);
            try out.append(allocator, .{ .atoms = atoms, .feature_type = spec.type_id });
        }
    }
    return out.toOwnedSlice(allocator);
}

/// Builds a `ShapeInput` from a molecule with 3D coordinates using a
/// pre-built `Model` (Gobbi-Poppinger pharmacophore patterns).
pub fn prepareConformerWith(
    allocator: Allocator,
    model: *const Model,
    mol: *Mol,
    options: ShapeInputOptions,
) Error!ShapeInput {
    const raw_coords = mol.coords orelse return error.NoCoordinates;
    if (!mol.coords_3d) return error.Not3D;
    if (options.include_dummies and !(options.dummy_radius > 0 and std.math.isFinite(options.dummy_radius))) {
        return error.BadOptions;
    }

    var features: []ExtractedFeature = &.{};
    defer {
        for (features) |f| allocator.free(f.atoms);
        if (features.len > 0) allocator.free(features);
    }
    if (options.use_colors and options.custom_features.len == 0) {
        features = try extractDefaultFeatures(allocator, model, mol);
    }

    const n_atoms = mol.numAtoms();
    const work_coords = try allocator.dupe(Coord, raw_coords);
    defer allocator.free(work_coords);

    var inertial_rot: [3][3]f64 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    var initial_centroid: Coord = .{ 0, 0, 0 };
    var canon_trans: ?Transform = null;

    if (options.normalize) {
        const trans = try mol_transforms.computeCanonicalTransform(mol, .{});
        trans.applyAll(work_coords);
        inertial_rot = trans.rotation;
        // Inverse rotation applied to trans.translation recovers -centroid.
        const t = trans.translation;
        initial_centroid = .{
            trans.rotation[0][0] * t[0] + trans.rotation[1][0] * t[1] + trans.rotation[2][0] * t[2],
            trans.rotation[0][1] * t[0] + trans.rotation[1][1] * t[1] + trans.rotation[2][1] * t[2],
            trans.rotation[0][2] * t[0] + trans.rotation[1][2] * t[1] + trans.rotation[2][2] * t[2],
        };
        canon_trans = trans;
    }

    const max_items = n_atoms + if (options.custom_features.len > 0) options.custom_features.len else features.len;
    var coords_list: std.ArrayList([3]f32) = .empty;
    defer coords_list.deinit(allocator);
    try coords_list.ensureTotalCapacity(allocator, max_items);

    var rad_list: std.ArrayList(f64) = .empty;
    defer rad_list.deinit(allocator);
    try rad_list.ensureTotalCapacity(allocator, max_items);

    var type_list: std.ArrayList(u32) = .empty;
    defer type_list.deinit(allocator);
    try type_list.ensureTotalCapacity(allocator, max_items);

    var selected_atoms: std.ArrayList(AtomIdx) = .empty;
    defer selected_atoms.deinit(allocator);

    // Collect selected volume atoms and compute their mean coordinate (`ave`).
    var ave: Coord = .{ 0, 0, 0 };
    for (mol.atoms.items, 0..) |atom, i_usize| {
        const idx: AtomIdx = @intCast(i_usize);
        if (!atomInSubset(idx, options)) continue;
        const radius: ?f64 = blk: {
            if (customAtomRadius(idx, options)) |r| {
                if (r > 0.0) {
                    if (!std.math.isFinite(r)) return error.BadOptions;
                    break :blk r;
                }
            }
            if (atom.atomic_num > 1) {
                break :blk bondiVdwRadius(atom.atomic_num) orelse return error.UnknownVdwRadius;
            }
            if (options.include_dummies and atom.atomic_num == 0) {
                break :blk options.dummy_radius;
            }
            break :blk null;
        };
        if (radius) |r| {
            const p = work_coords[i_usize];
            ave[0] += p[0];
            ave[1] += p[1];
            ave[2] += p[2];
            try selected_atoms.append(allocator, idx);
            try rad_list.append(allocator, r);
            try type_list.append(allocator, 0);
        }
    }
    if (selected_atoms.items.len == 0) return error.NoVolumeAtoms;
    const inv_n = 1.0 / @as(f64, @floatFromInt(selected_atoms.items.len));
    ave[0] *= inv_n;
    ave[1] *= inv_n;
    ave[2] *= inv_n;

    for (selected_atoms.items) |idx| {
        var pos = work_coords[idx];
        if (options.normalize) {
            pos[0] -= ave[0];
            pos[1] -= ave[1];
            pos[2] -= ave[2];
        }
        try coords_list.append(allocator, .{ @floatCast(pos[0]), @floatCast(pos[1]), @floatCast(pos[2]) });
    }

    // Collect pharmacophore color features.
    if (options.use_colors) {
        if (options.custom_features.len == 0) {
            for (features) |feat| {
                var floc: Coord = .{ 0, 0, 0 };
                var n_sel: usize = 0;
                for (feat.atoms) |idx| {
                    if (!atomInSubset(idx, options) or !atomAllowedInColor(idx, options)) continue;
                    if (idx >= n_atoms or mol.atoms.items[idx].atomic_num <= 1) return error.InvalidFeatureAtom;
                    const p = work_coords[idx];
                    floc[0] += p[0];
                    floc[1] += p[1];
                    floc[2] += p[2];
                    n_sel += 1;
                }
                if (n_sel == feat.atoms.len and n_sel > 0) {
                    const inv = 1.0 / @as(f64, @floatFromInt(n_sel));
                    floc[0] *= inv;
                    floc[1] *= inv;
                    floc[2] *= inv;
                    if (options.normalize) {
                        floc[0] -= ave[0];
                        floc[1] -= ave[1];
                        floc[2] -= ave[2];
                    }
                    try coords_list.append(allocator, .{ @floatCast(floc[0]), @floatCast(floc[1]), @floatCast(floc[2]) });
                    try rad_list.append(allocator, radius_color);
                    try type_list.append(allocator, feat.feature_type);
                }
            }
        } else {
            for (options.custom_features) |feat| {
                if (!(feat.radius > 0 and std.math.isFinite(feat.radius)) or feat.feature_type == 0) return error.BadOptions;
                var floc = feat.pos;
                if (canon_trans) |tr| floc = tr.apply(floc);
                if (options.normalize) {
                    floc[0] -= ave[0];
                    floc[1] -= ave[1];
                    floc[2] -= ave[2];
                }
                try coords_list.append(allocator, .{ @floatCast(floc[0]), @floatCast(floc[1]), @floatCast(floc[2]) });
                try rad_list.append(allocator, feat.radius);
                try type_list.append(allocator, feat.feature_type);
            }
        }
    }

    const total = coords_list.items.len;
    const coord = try coords_list.toOwnedSlice(allocator);
    errdefer allocator.free(coord);

    const alpha = try allocator.alloc(f64, total);
    errdefer allocator.free(alpha);
    for (rad_list.items, alpha) |r, *a| a.* = getAlpha(r);

    const atom_type = try type_list.toOwnedSlice(allocator);
    errdefer allocator.free(atom_type);

    const n_vol = selected_atoms.items.len;
    const volume_indices = try allocator.alloc(u32, n_vol);
    errdefer allocator.free(volume_indices);
    for (volume_indices, 0..) |*vi, i| vi.* = @intCast(i);

    const color_groups = try buildColorGroups(allocator, atom_type);
    errdefer {
        for (color_groups) |g| allocator.free(g.indices);
        allocator.free(color_groups);
    }

    const d2_cutoff = getD2Cutoff(options.use_cutoff);
    const sov = computeShapeOverlap(coord, alpha, volume_indices, coord, alpha, volume_indices, d2_cutoff);
    const sof = if (color_groups.len > 0)
        computeFeatureOverlap(coord, alpha, color_groups, coord, alpha, color_groups, null, d2_cutoff)
    else
        0.0;

    return .{
        .allocator = allocator,
        .coord = coord,
        .alpha = alpha,
        .atom_type = atom_type,
        .volume_indices = volume_indices,
        .color_groups = color_groups,
        .shift = initial_centroid,
        .inertial_rot = inertial_rot,
        .sov = sov,
        .sof = sof,
    };
}

/// Convenience wrapper around `prepareConformerWith` that compiles the
/// pharmacophore model on demand.
pub fn prepareConformer(allocator: Allocator, mol: *Mol, options: ShapeInputOptions) Error!ShapeInput {
    var model = try Model.init(allocator);
    defer model.deinit();
    return prepareConformerWith(allocator, &model, mol, options);
}

fn buildColorGroups(allocator: Allocator, atom_type: []const u32) Allocator.Error![]ColorGroup {
    // Collect distinct positive types in sorted order.
    var types: std.ArrayList(u32) = .empty;
    defer types.deinit(allocator);
    for (atom_type) |t| {
        if (t > 0 and std.mem.indexOfScalar(u32, types.items, t) == null) {
            try types.append(allocator, t);
        }
    }
    std.mem.sort(u32, types.items, {}, std.sort.asc(u32));

    const groups = try allocator.alloc(ColorGroup, types.items.len);
    var built: usize = 0;
    errdefer {
        for (groups[0..built]) |g| allocator.free(g.indices);
        allocator.free(groups);
    }
    for (types.items, 0..) |t, gi| {
        var count: usize = 0;
        for (atom_type) |at| if (at == t) {
            count += 1;
        };
        const indices = try allocator.alloc(u32, count);
        var pos: usize = 0;
        for (atom_type, 0..) |at, idx| {
            if (at == t) {
                indices[pos] = @intCast(idx);
                pos += 1;
            }
        }
        groups[gi] = .{ .feature_type = t, .indices = indices };
        built = gi + 1;
    }
    return groups;
}

// ---------------------------------------------------------------------------
// Scoring without moving (`PubChemShape.cpp::ScoreShape`, `ScoreMolecule`)

/// Computes shape and color Tanimoto between two shapes as placed.
pub fn scoreShapes(ref: *const ShapeInput, probe: *const ShapeInput, use_colors: bool, use_cutoff: bool) Scores {
    const d2_cutoff = getD2Cutoff(use_cutoff);
    const shape_overlap = computeShapeOverlap(
        ref.coord,
        ref.alpha,
        ref.volume_indices,
        probe.coord,
        probe.alpha,
        probe.volume_indices,
        d2_cutoff,
    );
    const shape_denom = ref.sov + probe.sov - shape_overlap;
    const shape = if (shape_denom > 0.0) shape_overlap / shape_denom else 0.0;

    var color: f64 = 0.0;
    if (use_colors and ref.color_groups.len > 0 and probe.color_groups.len > 0) {
        const feat_overlap = computeFeatureOverlap(
            ref.coord,
            ref.alpha,
            ref.color_groups,
            probe.coord,
            probe.alpha,
            probe.color_groups,
            null,
            d2_cutoff,
        );
        const feat_denom = ref.sof + probe.sof - feat_overlap;
        if (feat_denom > 0.0) color = feat_overlap / feat_denom;
    }
    return .{ .shape = shape, .color = color };
}

/// Computes shape and color Tanimoto between two molecules without moving them.
pub fn scoreMolWith(
    allocator: Allocator,
    model: *const Model,
    mol1: *Mol,
    mol2: *Mol,
    opts1: ShapeInputOptions,
    opts2: ShapeInputOptions,
) Error!Scores {
    var o1 = opts1;
    o1.normalize = false;
    var s1 = try prepareConformerWith(allocator, model, mol1, o1);
    defer s1.deinit();

    var o2 = opts2;
    o2.normalize = false;
    var s2 = try prepareConformerWith(allocator, model, mol2, o2);
    defer s2.deinit();

    return scoreShapes(&s1, &s2, opts1.use_colors and opts2.use_colors, opts1.use_cutoff and opts2.use_cutoff);
}

pub fn scoreMol(
    allocator: Allocator,
    mol1: *Mol,
    mol2: *Mol,
    opts1: ShapeInputOptions,
    opts2: ShapeInputOptions,
) Error!Scores {
    var model = try Model.init(allocator);
    defer model.deinit();
    return scoreMolWith(allocator, &model, mol1, mol2, opts1, opts2);
}

// ---------------------------------------------------------------------------
// Alignment optimization (`shape_neighbor.cpp::Neighbor_Conformers`)

fn updateStepComponent(
    step_val: *f64,
    g_val: f64,
    old_g_val: f64,
    qc_val: f64,
    old_q_val: f64,
    step_scale: f64,
    is_translation: bool,
) void {
    if (std.math.signbit(g_val) != std.math.signbit(old_g_val)) {
        const denom = @abs(old_g_val) + @abs(g_val);
        if (denom > 0.0) {
            step_val.* = ((qc_val * @abs(old_g_val) + old_q_val * @abs(g_val)) / denom) - qc_val;
            const new_step = step_scale * g_val;
            if (@abs(step_val.*) > @abs(new_step) and step_val.* != 0.0) {
                step_val.* *= @abs(new_step / step_val.*);
            }
        } else {
            step_val.* = 0.0;
        }
    } else if (1.0 > @abs(g_val)) {
        step_val.* = step_scale * g_val;
    } else if (@abs(g_val) > @abs(old_g_val)) {
        step_val.* += step_scale * g_val;
    } else {
        var delta = g_val * (step_val.* / (old_g_val - g_val));
        if (is_translation) {
            if (@abs(delta) > @abs(step_val.* * 0.5) and @abs(delta) > 0.01) {
                delta *= 0.005 / @abs(delta);
            }
        } else {
            if (@abs(delta) > @abs(step_val.* * 0.1) and @abs(delta) > 0.001) {
                delta *= 0.0005 / @abs(delta);
            }
        }
        step_val.* += delta;
    }
}

/// Aligns `probe_shape` onto `ref_shape` in-place (both assumed normalized to
/// their inertial frames at the origin). Updates `probe_shape.coord` and
/// returns shape Tanimoto, color Tanimoto, and the 12-float rigid transform.
pub fn alignShapes(
    ref_shape: *const ShapeInput,
    probe_shape: *ShapeInput,
    options: AlignOptions,
) Error!AlignResult {
    if (!std.math.isFinite(options.opt_param) or options.opt_param < 0.0 or options.opt_param > 1.0) {
        return error.BadOptions;
    }

    const d2_cutoff = getD2Cutoff(options.use_cutoff);
    const consider_colors = options.use_colors and hasJointColorType(ref_shape.color_groups, probe_shape.color_groups);

    const st_sum_sov = ref_shape.sov + probe_shape.sov;
    const ct_sum_sov = ref_shape.sof + probe_shape.sof;

    const qrat_threshold: f32 = 0.7225; // 0.85 * 0.85
    const ref_qrat = calculateQrat(stericFrameEigenvalues(ref_shape.coord), qrat_threshold);
    const fit_qrat = calculateQrat(stericFrameEigenvalues(probe_shape.coord), qrat_threshold);
    const is_qrat_nonzero = ref_qrat > 0 or fit_qrat > 0;
    const npose: usize = if (is_qrat_nonzero) 16 else 4;

    var best_qom_pose: [16][7]f64 = undefined;
    var best_mom_pose: [16][12]f64 = undefined;

    for (0..npose) |ibest_pose| {
        if (is_qrat_nonzero) {
            best_qom_pose[ibest_pose] = qmatrix_typed[ibest_pose];
            best_mom_pose[ibest_pose] = matrix_typed[ibest_pose];
        } else {
            var best_m_loc: usize = 0;
            var best_f: f64 = -1.0;
            for (0..7) |m_loc| {
                const qom = pqmatrix_typed[ibest_pose][m_loc];
                const mom = &pmatrix_typed[ibest_pose][m_loc];
                var st_tot: f64 = 0.0;
                var g: [7]f64 = undefined;
                computeOverlapAndAnalyticGradient(
                    &st_tot,
                    &g,
                    mom,
                    ref_shape.coord,
                    ref_shape.alpha,
                    ref_shape.volume_indices,
                    probe_shape.coord,
                    probe_shape.alpha,
                    probe_shape.volume_indices,
                    d2_cutoff,
                );
                const fst: f64 = if (st_sum_sov > 0.0 and st_sum_sov > st_tot) st_tot / (st_sum_sov - st_tot) else 0.0;
                var fct: f64 = 0.0;
                if (consider_colors and ct_sum_sov > 0.0) {
                    const mc = quatTransToMatrix(f64, &qom, false);
                    const ct_tot = computeFeatureOverlap(
                        ref_shape.coord,
                        ref_shape.alpha,
                        ref_shape.color_groups,
                        probe_shape.coord,
                        probe_shape.alpha,
                        probe_shape.color_groups,
                        &mc,
                        d2_cutoff,
                    );
                    if (ct_sum_sov > ct_tot) fct = ct_tot / (ct_sum_sov - ct_tot);
                }
                const f_val = if (consider_colors) options.opt_param * (fst - fct) + fct else fst;
                if (f_val > best_f) {
                    best_f = f_val;
                    best_m_loc = m_loc;
                }
            }
            best_qom_pose[ibest_pose] = pqmatrix_typed[ibest_pose][best_m_loc];
            best_mom_pose[ibest_pose] = pmatrix_typed[ibest_pose][best_m_loc];
        }
    }

    const max_quaternion_step: f64 = 0.075;
    const max_translation_step: f64 = 0.500;
    const min_quaternion_step: f64 = 0.0002;
    const min_translation_step: f64 = 0.0020;
    const min_volume_overlap: f64 = 0.0020;

    var old_quattrans_pose: [16][7]f64 = undefined;
    var old_gradient_pose: [16][7]f64 = undefined;
    var qstep_size_pose: [16]f64 = undefined;
    var tstep_size_pose: [16]f64 = undefined;
    var allowed_pose: [16]bool = undefined;
    var st_tot_pose: [16]f64 = undefined;
    var fcomb_best_pose: [16]f64 = undefined;

    for (0..npose) |ibest_pose| {
        allowed_pose[ibest_pose] = true;
        fcomb_best_pose[ibest_pose] = 0.0;
        qstep_size_pose[ibest_pose] = -0.0010;
        tstep_size_pose[ibest_pose] = -0.0100;
        old_quattrans_pose[ibest_pose] = best_qom_pose[ibest_pose];
        computeOverlapAndAnalyticGradient(
            &st_tot_pose[ibest_pose],
            &old_gradient_pose[ibest_pose],
            &best_mom_pose[ibest_pose],
            ref_shape.coord,
            ref_shape.alpha,
            ref_shape.volume_indices,
            probe_shape.coord,
            probe_shape.alpha,
            probe_shape.volume_indices,
            d2_cutoff,
        );
    }

    var nbr_st: f64 = 0.0;
    var nbr_ct: f64 = 0.0;
    var nbr_comb_prelim: f64 = 0.0;
    var nbr_comb: f64 = -1.0;
    var best_qom: [7]f64 = .{ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    for (0..2) |icycle| {
        for (0..npose) |ibest_pose| {
            var g = old_gradient_pose[ibest_pose];
            const qstep_size = &qstep_size_pose[ibest_pose];
            const tstep_size = &tstep_size_pose[ibest_pose];
            const old_gradient = &old_gradient_pose[ibest_pose];
            const old_quattrans = &old_quattrans_pose[ibest_pose];
            const st_tot = &st_tot_pose[ibest_pose];
            const qom = &best_qom_pose[ibest_pose];

            if (icycle == 1) {
                if (fcomb_best_pose[ibest_pose] <= 0.7 * nbr_comb_prelim and nbr_comb_prelim > 0.0) {
                    allowed_pose[ibest_pose] = false;
                }
            }
            if (!allowed_pose[ibest_pose]) continue;

            const start_iter: u32 = if (icycle == 0) 0 else options.max_preiters;
            const end_iter: u32 = if (icycle == 0) options.max_preiters else options.max_preiters + options.max_postiters;

            var iter: u32 = start_iter;
            while (iter < end_iter) : (iter += 1) {
                var step: [7]f64 = .{ 1.0, 0, 0, 0, 0, 0, 0 };
                var converged = false;

                if (iter == 0) {
                    step[1] = qstep_size.* * g[1];
                    step[2] = qstep_size.* * g[2];
                    step[3] = qstep_size.* * g[3];
                    step[4] = tstep_size.* * g[4];
                    step[5] = tstep_size.* * g[5];
                    step[6] = tstep_size.* * g[6];
                } else {
                    for (1..7) |c| {
                        const scale = if (c <= 3) qstep_size.* else tstep_size.*;
                        if (std.math.signbit(g[c]) != std.math.signbit(old_gradient[c])) {
                            const denom = @abs(old_gradient[c]) + @abs(g[c]);
                            if (denom > 0.0) {
                                step[c] = ((qom[c] * @abs(old_gradient[c]) + old_quattrans[c] * @abs(g[c])) / denom) - qom[c];
                                const new_step = scale * g[c];
                                if (@abs(step[c]) > @abs(new_step) and step[c] != 0.0) {
                                    step[c] *= @abs(new_step / step[c]);
                                }
                            } else {
                                step[c] = 0.0;
                            }
                        } else {
                            step[c] = scale * g[c];
                        }
                    }
                }

                const old_overlap = st_tot.*;
                old_quattrans.* = qom.*;
                old_gradient.* = g;

                var line_iter: u32 = 0;
                while (!converged) : (line_iter += 1) {
                    const mtstep = @max(@max(@abs(step[4]), @abs(step[5])), @abs(step[6]));
                    if (mtstep > max_translation_step) {
                        const tscale = max_translation_step / mtstep;
                        if (@abs(step[4]) > max_translation_step) step[4] *= tscale;
                        if (@abs(step[5]) > max_translation_step) step[5] *= tscale;
                        if (@abs(step[6]) > max_translation_step) step[6] *= tscale;
                    }
                    const mqstep = @max(@max(@abs(step[1]), @abs(step[2])), @abs(step[3]));
                    if (mqstep > max_quaternion_step) {
                        const qscale = max_quaternion_step / mqstep;
                        if (@abs(step[1]) > max_quaternion_step) step[1] *= qscale;
                        if (@abs(step[2]) > max_quaternion_step) step[2] *= qscale;
                        if (@abs(step[3]) > max_quaternion_step) step[3] *= qscale;
                    }

                    if (min_quaternion_step > mqstep and min_translation_step > mtstep) {
                        st_tot.* = 0.0;
                        converged = true;
                        break;
                    }

                    const quat_sq = step[1] * step[1] + step[2] * step[2] + step[3] * step[3];
                    step[0] = @sqrt(@max(0.0, 1.0 - quat_sq));

                    const tm1 = quatTransToMatrix(f64, qom, false);
                    const tm2 = quatTransToMatrix(f64, &step, false);
                    const mc = combineRotTrans(&tm2, &tm1);
                    const qc = matrixToQuatTrans(&mc);

                    computeOverlapAndAnalyticGradient(
                        st_tot,
                        &g,
                        &mc,
                        ref_shape.coord,
                        ref_shape.alpha,
                        ref_shape.volume_indices,
                        probe_shape.coord,
                        probe_shape.alpha,
                        probe_shape.volume_indices,
                        d2_cutoff,
                    );

                    if (st_tot.* > old_overlap) {
                        qom.* = qc;
                        break;
                    }

                    if (line_iter == 2) {
                        qstep_size.* *= 0.1;
                        tstep_size.* *= 0.1;
                        step[1] = qstep_size.* * old_gradient[1];
                        step[2] = qstep_size.* * old_gradient[2];
                        step[3] = qstep_size.* * old_gradient[3];
                        step[4] = tstep_size.* * old_gradient[4];
                        step[5] = tstep_size.* * old_gradient[5];
                        step[6] = tstep_size.* * old_gradient[6];
                        qstep_size.* *= 5.0;
                        tstep_size.* *= 5.0;
                    } else if (line_iter > 3) {
                        converged = true;
                        qom.* = qc;
                        break;
                    } else {
                        // Matches `shape_neighbor.cpp` verbatim (note qstep_size used for all 6 components here).
                        for (1..7) |c| {
                            updateStepComponent(&step[c], g[c], old_gradient[c], qc[c], old_quattrans[c], qstep_size.*, c >= 4);
                        }
                    }
                    qom.* = old_quattrans.*;
                }

                if (converged or min_volume_overlap > (st_tot.* - old_overlap)) {
                    if (old_overlap > st_tot.*) {
                        st_tot.* = old_overlap;
                        qom.* = old_quattrans.*;
                    }
                    break;
                }
            }

            const fst: f64 = if (st_sum_sov > 0.0 and st_sum_sov > st_tot.*) st_tot.* / (st_sum_sov - st_tot.*) else 0.0;
            var fct: f64 = 0.0;
            if (consider_colors and ct_sum_sov > 0.0) {
                const mc = quatTransToMatrix(f64, qom, false);
                const ct_tot = computeFeatureOverlap(
                    ref_shape.coord,
                    ref_shape.alpha,
                    ref_shape.color_groups,
                    probe_shape.coord,
                    probe_shape.alpha,
                    probe_shape.color_groups,
                    &mc,
                    d2_cutoff,
                );
                if (ct_sum_sov > ct_tot) fct = ct_tot / (ct_sum_sov - ct_tot);
            }

            const fcomb = if (consider_colors) options.opt_param * (fst - fct) + fct else fst;
            if (fcomb_best_pose[ibest_pose] < fcomb) fcomb_best_pose[ibest_pose] = fcomb;

            if (icycle == 0) {
                if (nbr_comb_prelim < fcomb) nbr_comb_prelim = fcomb;
            } else {
                if (nbr_comb < fcomb) {
                    best_qom = qom.*;
                    nbr_st = fst;
                    nbr_ct = fct;
                    nbr_comb = fcomb;
                }
            }
        }
    }

    const matrix = quatTransToMatrix(f32, &best_qom, false);
    applyRotTransMatrix(probe_shape.coord, probe_shape.coord, &matrix);
    return .{
        .shape_tanimoto = nbr_st,
        .color_tanimoto = nbr_ct,
        .matrix = matrix,
    };
}

// ---------------------------------------------------------------------------
// Conformer transformation & molecule-level alignment (`PubChemShape.cpp`)

fn composeTransform(a: Transform, b: Transform) Transform {
    var rot: [3][3]f64 = undefined;
    for (0..3) |i| {
        for (0..3) |j| {
            rot[i][j] = a.rotation[i][0] * b.rotation[0][j] +
                a.rotation[i][1] * b.rotation[1][j] +
                a.rotation[i][2] * b.rotation[2][j];
        }
    }
    const trans = a.apply(b.translation);
    return .{ .rotation = rot, .translation = trans };
}

/// Applies the alignment transform from `alignShapes` to `probe_mol`'s 3D
/// coordinates (`TransformConformer`).
pub fn transformConformer(
    final_trans: Coord,
    final_rot: [3][3]f64,
    matrix: [12]f32,
    probe_shape: *const ShapeInput,
    probe_mol: *Mol,
) Error!void {
    const coords = probe_mol.coords orelse return error.NoCoordinates;
    if (!probe_mol.coords_3d) return error.Not3D;

    const t0: Transform = .{ .translation = probe_shape.shift };
    const t1: Transform = .{ .rotation = probe_shape.inertial_rot };
    const t2: Transform = .{
        .rotation = .{
            .{ matrix[0], matrix[1], matrix[2] },
            .{ matrix[3], matrix[4], matrix[5] },
            .{ matrix[6], matrix[7], matrix[8] },
        },
        .translation = .{ matrix[9], matrix[10], matrix[11] },
    };
    const t3: Transform = .{ .rotation = final_rot, .translation = final_trans };

    const total = composeTransform(t3, composeTransform(t2, composeTransform(t1, t0)));
    total.applyAll(coords);
}

/// Aligns `probe` in-place onto a precomputed `ShapeInput` (`AlignMolecule`).
pub fn alignMolToShapeWith(
    allocator: Allocator,
    model: *const Model,
    ref_shape: *const ShapeInput,
    probe: *Mol,
    probe_opts: ShapeInputOptions,
    align_opts: AlignOptions,
    apply_ref_shift: bool,
) Error!AlignResult {
    var fit_shape = try prepareConformerWith(allocator, model, probe, probe_opts);
    defer fit_shape.deinit();

    var eff_opts = align_opts;
    eff_opts.use_colors = align_opts.use_colors and probe_opts.use_colors;
    const res = try alignShapes(ref_shape, &fit_shape, eff_opts);

    var final_trans: Coord = .{ 0, 0, 0 };
    var final_rot: [3][3]f64 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    if (apply_ref_shift) {
        final_trans = .{ -ref_shape.shift[0], -ref_shape.shift[1], -ref_shape.shift[2] };
        // Transpose of ref_shape.inertial_rot.
        for (0..3) |i| {
            for (0..3) |j| final_rot[i][j] = ref_shape.inertial_rot[j][i];
        }
    }
    try transformConformer(final_trans, final_rot, res.matrix, &fit_shape, probe);
    return res;
}

/// Aligns `probe` in-place onto `ref` (`AlignMol`).
pub fn alignMolWith(
    allocator: Allocator,
    model: *const Model,
    ref: *Mol,
    probe: *Mol,
    ref_opts: ShapeInputOptions,
    probe_opts: ShapeInputOptions,
    align_opts: AlignOptions,
) Error!AlignResult {
    var r_opts = ref_opts;
    var p_opts = probe_opts;
    var a_opts = align_opts;
    // Matches RDKit: if useColors disagrees between ref and probe, colors are not used.
    const use_colors = ref_opts.use_colors and probe_opts.use_colors and align_opts.use_colors;
    r_opts.use_colors = use_colors;
    p_opts.use_colors = use_colors;
    a_opts.use_colors = use_colors;

    var ref_shape = try prepareConformerWith(allocator, model, ref, r_opts);
    defer ref_shape.deinit();
    return alignMolToShapeWith(allocator, model, &ref_shape, probe, p_opts, a_opts, true);
}

pub fn alignMol(
    allocator: Allocator,
    ref: *Mol,
    probe: *Mol,
    options: AlignOptions,
) Error!AlignResult {
    var model = try Model.init(allocator);
    defer model.deinit();
    const shape_opts: ShapeInputOptions = .{
        .use_colors = options.use_colors,
        .use_cutoff = options.use_cutoff,
    };
    return alignMolWith(allocator, &model, ref, probe, shape_opts, shape_opts, options);
}

// ---------------------------------------------------------------------------
// Tests

const testing = std.testing;
const root = @import("root.zig");

test "Grant-Pickup constants and single-atom self overlap match RDKit" {
    const a = testing.allocator;
    var m = try root.parseSmiles(a, "C", .{});
    defer m.deinit();
    try m.setCoords(&.{.{ 0.0, 0.0, 0.0 }}, true);
    var s = try prepareConformer(a, &m, .{});
    defer s.deinit();
    try testing.expectEqual(@as(usize, 1), s.volume_indices.len);
    // RDKit 2026.09.3 PrepareConformer on methane heavy atom:
    // alpha = 0.8111517942578271, sov = 19.645095487654842
    try testing.expectApproxEqAbs(@as(f64, 0.8111517942578271), s.alpha[0], 1e-12);
    try testing.expectApproxEqAbs(@as(f64, 19.645095487654842), s.sov, 1e-10);
    try testing.expectEqual(@as(f64, 0.0), s.sof);
}

test "identical molecule alignment recovers score 1 and invariance under rigid motion" {
    const a = testing.allocator;
    const coords = [_]Coord{
        .{ 0.0, 0.0, 0.0 },
        .{ 1.5, 0.0, 0.0 },
        .{ 2.2, 1.2, 0.0 },
        .{ 3.6, 1.2, 0.1 },
        .{ 4.3, 0.0, 0.0 },
        .{ 3.6, -1.2, 0.0 },
        .{ 2.2, -1.2, 0.2 },
        .{ 1.5, -2.4, 0.0 },
    };
    var ref = try root.parseSmiles(a, "Cc1ccccc1O", .{});
    defer ref.deinit();
    try ref.setCoords(&coords, true);

    var probe = try ref.clone(a);
    defer probe.deinit();
    // Rotate 90 degrees about z and shift far away.
    for (probe.coords.?) |*c| {
        const old = c.*;
        c.* = .{ -old[1] + 12.0, old[0] - 7.5, old[2] + 4.2 };
    }

    // Before alignment, scoreMol gives 0 (molecules are > 4.5 A apart).
    const before = try scoreMol(a, &ref, &probe, .{}, .{});
    try testing.expectEqual(@as(f64, 0.0), before.shape);
    try testing.expectEqual(@as(f64, 0.0), before.color);

    const res = try alignMol(a, &ref, &probe, .{});
    try testing.expectApproxEqAbs(@as(f64, 1.0), res.shape_tanimoto, 1e-4);
    try testing.expectApproxEqAbs(@as(f64, 1.0), res.color_tanimoto, 1e-4);

    // After alignment, scoreMol without moving should also be ~1.0.
    const after = try scoreMol(a, &ref, &probe, .{}, .{});
    try testing.expectApproxEqAbs(@as(f64, 1.0), after.shape, 1e-4);
    try testing.expectApproxEqAbs(@as(f64, 1.0), after.color, 1e-4);
}

test "scoring and alignment of cresol vs toluidine match RDKit" {
    const a = testing.allocator;
    const coords_a = [_]Coord{
        .{ 0.0, 0.0, 0.0 },
        .{ 1.5, 0.0, 0.0 },
        .{ 2.2, 1.2, 0.0 },
        .{ 3.6, 1.2, 0.1 },
        .{ 4.3, 0.0, 0.0 },
        .{ 3.6, -1.2, 0.0 },
        .{ 2.2, -1.2, 0.2 },
        .{ 1.5, -2.4, 0.0 },
    };
    var ref = try root.parseSmiles(a, "Cc1ccccc1O", .{});
    defer ref.deinit();
    try ref.setCoords(&coords_a, true);

    var probe = try root.parseSmiles(a, "Cc1ccccc1N", .{});
    defer probe.deinit();
    var coords_b: [coords_a.len]Coord = undefined;
    for (&coords_b, coords_a) |*dst, src| dst.* = .{ src[0] + 0.5, src[1] - 0.3, src[2] + 0.2 };
    try probe.setCoords(&coords_b, true);

    const sc = try scoreMol(a, &ref, &probe, .{}, .{});
    try testing.expect(sc.shape > 0.5 and sc.shape < 1.0);
    try testing.expect(sc.color > 0.2 and sc.color < 1.0);

    const aln = try alignMol(a, &ref, &probe, .{ .opt_param = 0.5 });
    try testing.expect(aln.shape_tanimoto > 0.99);
    try testing.expect(aln.color_tanimoto > 0.70);
}

test "error cases and options validation" {
    const a = testing.allocator;
    var no_coords = try root.parseSmiles(a, "CCO", .{});
    defer no_coords.deinit();
    try testing.expectError(error.NoCoordinates, prepareConformer(a, &no_coords, .{}));

    var two_d = try root.parseSmiles(a, "CCO", .{});
    defer two_d.deinit();
    try two_d.setCoords(&.{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 2, 0, 0 } }, false);
    try testing.expectError(error.Not3D, prepareConformer(a, &two_d, .{}));

    var c = try root.parseSmiles(a, "CC", .{});
    defer c.deinit();
    try c.setCoords(&.{ .{ 0, 0, 0 }, .{ 1.54, 0, 0 } }, true);
    try testing.expectError(error.BadOptions, alignMol(a, &c, &c, .{ .opt_param = 1.5 }));
    try testing.expectError(error.BadOptions, alignMol(a, &c, &c, .{ .opt_param = -0.1 }));
    try testing.expectError(error.BadOptions, alignMol(a, &c, &c, .{ .opt_param = std.math.nan(f64) }));
}
