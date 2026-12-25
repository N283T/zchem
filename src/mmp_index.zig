//! Matched molecular pair (MMP) indexing and property delta statistics,
//! in the manner of `mmpdb` (Dalke, Hert & Kramer 2018).
//!
//! Compounds are fragmented with `mmpa.fragmentMol` (1 to 3 acyclic single
//! bonds, default pattern `[#6+0;!$(*=,#[!#6])]!@!=!#[*]` or a caller-chosen
//! cut SMARTS / mmpdb alias). Fragmentations are grouped by their canonical
//! constant part (context), optionally augmented with single-cut hydrogen
//! replacements (`[*:1][H] >> [*:1]R`) when a constant capped with H matches
//! another indexed compound.
//!
//! Every pair of distinct compounds sharing a constant yields a matched
//! molecular pair whose transformation SMIRKS (`from_smiles>>to_smiles`) is
//! canonicalized over the attachment-point symmetries of the LHS, constant
//! and RHS (matching `mmpdb`'s `_get_smirks_order`), so the result does not
//! depend on input atom order.
//!
//! Pairs are indexed by `(from_smiles, to_smiles, radius, env)` where `env`
//! is the canonical neighborhood of the attachment points in the constant at
//! bond radius `r` (`min_radius .. max_radius`). For every numeric property,
//! paired deltas `prop(to) - prop(from)` are aggregated into the 12 mmpdb
//! statistics: `count`, `mean` (`avg`), `std`, `kurtosis`, `skewness`, `min`,
//! `q1`, `median`, `q3`, `max`, `paired_t`, and two-sided Student's t
//! `p_value`. All transcendental math goes through `libm.zig`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const libm = @import("libm.zig");
const mol_mod = @import("mol.zig");
const query_mod = @import("query.zig");
const smarts = @import("smarts.zig");
const mmpa = @import("mmpa.zig");
const rgroup = @import("rgroup.zig");
const canon = @import("canon.zig");
const smiles_writer = @import("smiles_writer.zig");
const hydrogens = @import("hydrogens.zig");
const stereo = @import("stereo.zig");
const valence = @import("valence.zig");
const root = @import("root.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const Query = query_mod.Query;

pub const Error = error{
    BadOptions,
    InvalidSmarts,
} || root.ParseError || Allocator.Error;

/// Named cut SMARTS aliases matching `mmpdb` (`smarts_aliases.py`), plus
/// `"rdkit"` for `mmpa.default_pattern`.
pub fn cutPatternAlias(name: []const u8) ?[]const u8 {
    if (std.mem.eql(u8, name, "rdkit")) return mmpa.default_pattern;
    if (std.mem.eql(u8, name, "mmpdb") or std.mem.eql(u8, name, "default"))
        return "[#6+0;!$(*=,#[!#6])]!@!=!#[!#0;!#1;!$([CH2]);!$([CH3][CH2])]";
    if (std.mem.eql(u8, name, "cut_AlkylChains"))
        return "[#6+0;!$(*=,#[!#6])]!@!=!#[!#0;!#1]";
    if (std.mem.eql(u8, name, "cut_Amides"))
        return "[#6+0]!@!=!#[!#0;!#1;!$([CH2]);!$([CH3][CH2])]";
    if (std.mem.eql(u8, name, "cut_all"))
        return "[#6+0]!@!=!#[!#0;!#1]";
    if (std.mem.eql(u8, name, "exocyclic"))
        return "[R]!@!=!#[!#0;!#1]";
    if (std.mem.eql(u8, name, "exocyclic_NoMethyl"))
        return "[R]!@!=!#[!#0;!#1;!$([CH3])]";
    return null;
}

pub const Options = struct {
    min_cuts: u32 = 1,
    max_cuts: u32 = 3,
    max_cut_bonds: u32 = 20,
    /// Cut SMARTS (null uses `mmpa.default_pattern`).
    pattern: ?*const Query = null,
    /// Minimum heavy atoms in the variable fragment (0 allows `[*:1][H]`).
    min_variable_heavies: u32 = 0,
    /// Maximum heavy atoms in the variable fragment (0 = unlimited).
    max_variable_heavies: u32 = 10,
    /// Minimum ratio `variable_heavies / compound_heavies`.
    min_variable_ratio: f64 = 0.0,
    /// Maximum ratio `variable_heavies / compound_heavies`.
    max_variable_ratio: f64 = 1.0,
    /// Maximum heavy-atom count difference `|heavies(to) - heavies(from)|` (0 = unlimited).
    max_heavies_transf: u32 = 0,
    /// Include single-cut hydrogen replacements (`[*:1][H] >> [*:1]R`).
    include_h_replacements: bool = true,
    /// Emit both `A>>B` and `B>>A` directions (as `mmpdb --symmetric`).
    symmetric: bool = true,
    /// Minimum constant environment bond radius (0 = global transformation).
    min_radius: u32 = 0,
    /// Maximum constant environment bond radius.
    max_radius: u32 = 0,
    /// Minimum number of compound pairs required to retain a rule-environment.
    min_pairs: usize = 1,
};

/// One compound submitted to the MMP indexer.
pub const CompoundInput = struct {
    id: []const u8,
    mol: *Mol,
    /// Property values aligned with `property_names`; null means missing.
    properties: []const ?f64 = &.{},
};

/// One matched molecular pair `(id1 -> id2)`.
pub const Pair = struct {
    compound1: usize,
    compound2: usize,
    id1: []const u8,
    id2: []const u8,
    smiles1: []const u8,
    smiles2: []const u8,
    from_smiles: []const u8,
    to_smiles: []const u8,
    constant_smiles: []const u8,
    num_cuts: u8,
};

/// Aggregate property delta statistics (matching `mmpdb`'s 12 columns).
pub const Stats = struct {
    count: usize,
    mean: f64,
    std_dev: ?f64,
    kurtosis: ?f64,
    skewness: ?f64,
    min: f64,
    q1: f64,
    median: f64,
    q3: f64,
    max: f64,
    paired_t: ?f64,
    p_value: ?f64,
};

pub const PropertyStats = struct {
    property_index: usize,
    property_name: []const u8,
    stats: Stats,
};

/// One indexed transformation rule at a given constant environment radius.
pub const RuleEnv = struct {
    from_smiles: []const u8,
    to_smiles: []const u8,
    radius: u32,
    env: []const u8,
    pair_count: usize,
    property_stats: []PropertyStats,
};

/// Result of `buildIndex`: owns all strings and slices via an internal arena.
pub const Index = struct {
    arena: std.heap.ArenaAllocator,
    property_names: [][]const u8,
    pairs: []Pair,
    rules: []RuleEnv,

    pub fn deinit(self: *Index) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

// ---------------------------------------------------------------------------
// Statistics (exact mmpdb definitions, deterministic math via `libm.zig`)

/// Lanczos approximation of `ln(Gamma(z))` for `z > 0`, accurate to ~1e-14.
fn lgamma(z_in: f64) f64 {
    const coeffs = [_]f64{
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    };
    const z = z_in - 1.0;
    var x = coeffs[0];
    for (coeffs[1..], 1..) |c, i| {
        x += c / (z + @as(f64, @floatFromInt(i)));
    }
    const t = z + 7.5;
    const half_ln_2pi = 0.91893853320467274178;
    return half_ln_2pi + (z + 0.5) * libm.log(t) - t + libm.log(x);
}

/// Continued fraction for regularized incomplete beta `I_x(a, b)` (Numerical
/// Recipes `betacf` / Lentz's method).
fn betacf(a: f64, b: f64, x: f64) f64 {
    const max_iter: usize = 200;
    const eps: f64 = 3.0e-14;
    const fpmin: f64 = 1.0e-300;

    const qab = a + b;
    const qap = a + 1.0;
    const qam = a - 1.0;
    var c: f64 = 1.0;
    var d: f64 = 1.0 - qab * x / qap;
    if (@abs(d) < fpmin) d = fpmin;
    d = 1.0 / d;
    var h: f64 = d;

    for (1..max_iter + 1) |m_usize| {
        const m: f64 = @floatFromInt(m_usize);
        const m2 = 2.0 * m;
        // Even step.
        var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (@abs(d) < fpmin) d = fpmin;
        c = 1.0 + aa / c;
        if (@abs(c) < fpmin) c = fpmin;
        d = 1.0 / d;
        h *= d * c;
        // Odd step.
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (@abs(d) < fpmin) d = fpmin;
        c = 1.0 + aa / c;
        if (@abs(c) < fpmin) c = fpmin;
        d = 1.0 / d;
        const del = d * c;
        h *= del;
        if (@abs(del - 1.0) < eps) break;
    }
    return h;
}

/// Regularized incomplete beta function `I_x(a, b)` for `0 <= x <= 1`, `a, b > 0`.
fn regularizedIncompleteBeta(x: f64, a: f64, b: f64) f64 {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const bt = libm.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * libm.log(x) + b * libm.log(1.0 - x));
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return bt * betacf(a, b, x) / a;
    } else {
        return 1.0 - bt * betacf(b, a, 1.0 - x) / b;
    }
}

/// Two-sided Student's t p-value (`2 * sf(|t|, df)`).
pub fn studentTTwoSidedP(t: f64, df: f64) f64 {
    if (!std.math.isFinite(t)) return 0.0;
    const x = df / (df + t * t);
    return std.math.clamp(regularizedIncompleteBeta(x, 0.5 * df, 0.5), 0.0, 1.0);
}

fn medianSorted(values: []const f64) f64 {
    const n = values.len;
    const half = n / 2;
    if (n % 2 == 1) return values[half];
    return 0.5 * (values[half - 1] + values[half]);
}

/// Quartiles (q1, median, q3) by Method 3, matching `mmpdb`'s `compute_quartiles`.
fn computeQuartilesSorted(values: []const f64) [3]f64 {
    const n = values.len;
    if (n == 1) return .{ values[0], values[0], values[0] };
    const med = medianSorted(values);
    const half = n / 2;
    if (n % 2 == 0) {
        return .{ medianSorted(values[0..half]), med, medianSorted(values[half..]) };
    } else if (n % 4 == 1) {
        const m = (n - 1) / 4;
        const q1 = 0.25 * values[m - 1] + 0.75 * values[m];
        const q3 = 0.75 * values[3 * m] + 0.25 * values[3 * m + 1];
        return .{ q1, med, q3 };
    } else {
        const m = (n - 3) / 4;
        const q1 = 0.75 * values[m] + 0.25 * values[m + 1];
        const q3 = 0.25 * values[3 * m + 1] + 0.75 * values[3 * m + 2];
        return .{ q1, med, q3 };
    }
}

/// Computes mmpdb's 12 aggregate statistics on a non-empty slice of deltas.
/// Sorts a temporary copy (input is not modified).
pub fn computeStats(allocator: Allocator, values: []const f64) Allocator.Error!Stats {
    std.debug.assert(values.len > 0);
    const sorted = try allocator.dupe(f64, values);
    defer allocator.free(sorted);
    std.mem.sort(f64, sorted, {}, std.sort.asc(f64));
    return computeStatsSorted(sorted);
}

fn computeStatsSorted(sorted: []const f64) Stats {
    const n = sorted.len;
    const nf: f64 = @floatFromInt(n);
    var sum: f64 = 0.0;
    for (sorted) |v| sum += v;
    const avg = sum / nf;

    // Online variance & kurtosis matching `mmpdb`'s `online_variance` / `online_kurtosis`.
    var std_dev: ?f64 = null;
    if (n > 1) {
        var k: f64 = 0.0;
        var m: f64 = 0.0;
        var m2: f64 = 0.0;
        for (sorted) |x| {
            k += 1.0;
            const delta = x - m;
            m += delta / k;
            m2 += delta * (x - m);
        }
        std_dev = @sqrt(@max(0.0, m2 / (nf - 1.0)));
    }

    var kurtosis: ?f64 = null;
    if (n > 2) {
        var k: f64 = 0.0;
        var m: f64 = 0.0;
        var m2: f64 = 0.0;
        var m3: f64 = 0.0;
        var m4: f64 = 0.0;
        for (sorted) |x| {
            const k1 = k;
            k += 1.0;
            const delta = x - m;
            const delta_n = delta / k;
            const delta_n2 = delta_n * delta_n;
            const term1 = delta * delta_n * k1;
            m += delta_n;
            m4 += term1 * delta_n2 * (k * k - 3.0 * k + 3.0) + 6.0 * delta_n2 * m2 - 4.0 * delta_n * m3;
            m3 += term1 * delta_n * (k - 2.0) - 3.0 * delta_n * m2;
            m2 += term1;
        }
        if (m2 != 0.0) {
            kurtosis = (nf * m4) / (m2 * m2) - 3.0;
        }
    }

    // Sample skewness matching `mmpdb`.
    var skewness: ?f64 = null;
    if (n > 2) {
        var sum3: f64 = 0.0;
        var sum2: f64 = 0.0;
        for (sorted) |v| {
            const d = v - avg;
            sum2 += d * d;
            sum3 += d * d * d;
        }
        const skew_top = sum3 / nf;
        if (skew_top == 0.0) {
            skewness = 0.0;
        } else {
            const v_sample = sum2 / (nf - 1.0);
            const skew_bot = v_sample * @sqrt(v_sample);
            skewness = if (skew_bot != 0.0) skew_top / skew_bot else 0.0;
        }
    }

    const q = computeQuartilesSorted(sorted);

    // Paired t-statistic & two-sided p-value (capped at 1e8 as in mmpdb).
    var paired_t: ?f64 = null;
    var p_value: ?f64 = null;
    if (n > 1) {
        const s = std_dev.?;
        if (s == 0.0) {
            paired_t = 100000000.0;
            p_value = null;
        } else {
            var t = (avg / s) * @sqrt(nf);
            if (t > 100000000.0) t = 100000000.0;
            paired_t = t;
            var p = studentTTwoSidedP(t, nf - 1.0);
            if (p > 100000000.0) p = 100000000.0;
            p_value = p;
        }
    }

    return .{
        .count = n,
        .mean = avg,
        .std_dev = std_dev,
        .kurtosis = kurtosis,
        .skewness = skewness,
        .min = sorted[0],
        .q1 = q[0],
        .median = q[1],
        .q3 = q[2],
        .max = sorted[n - 1],
        .paired_t = paired_t,
        .p_value = p_value,
    };
}

// ---------------------------------------------------------------------------
// Attachment-point symmetry & canonical SMIRKS (`mmpdb::_get_smirks_order`)

const SymClass = enum {
    s1,
    s11,
    s12,
    s111,
    s112,
    s121,
    s122,
    s123,
};

fn classifySymmetry(ranks: []const u32) SymClass {
    return switch (ranks.len) {
        1 => .s1,
        2 => if (ranks[0] == ranks[1]) .s11 else .s12,
        3 => blk: {
            const e01 = ranks[0] == ranks[1];
            const e02 = ranks[0] == ranks[2];
            const e12 = ranks[1] == ranks[2];
            if (e01 and e12) break :blk .s111;
            if (e01) break :blk .s112;
            if (e02) break :blk .s121;
            if (e12) break :blk .s122;
            break :blk .s123;
        },
        else => unreachable,
    };
}

fn symPerms(sc: SymClass) []const [3]u8 {
    return switch (sc) {
        .s1 => &.{.{ 0, 1, 2 }},
        .s11 => &.{ .{ 0, 1, 2 }, .{ 1, 0, 2 } },
        .s12 => &.{.{ 0, 1, 2 }},
        .s111 => &.{
            .{ 0, 1, 2 }, .{ 0, 2, 1 }, .{ 1, 0, 2 },
            .{ 1, 2, 0 }, .{ 2, 0, 1 }, .{ 2, 1, 0 },
        },
        .s112 => &.{ .{ 0, 1, 2 }, .{ 1, 0, 2 } },
        .s121 => &.{ .{ 0, 1, 2 }, .{ 2, 1, 0 } },
        .s122 => &.{ .{ 0, 1, 2 }, .{ 0, 2, 1 } },
        .s123 => &.{.{ 0, 1, 2 }},
    };
}

fn applyPerm(p: [3]u8, perm: [3]u8, k: usize) [3]u8 {
    var out: [3]u8 = .{ 0, 1, 2 };
    for (0..k) |i| out[i] = p[perm[i]];
    return out;
}

fn invertPerm(order: [3]u8, k: usize) [3]u8 {
    var inv: [3]u8 = .{ 0, 1, 2 };
    for (0..k) |i| inv[order[i]] = @intCast(i);
    return inv;
}

fn lexLess(a: [3]u8, b: [3]u8, k: usize) bool {
    for (0..k) |i| {
        if (a[i] != b[i]) return a[i] < b[i];
    }
    return false;
}

/// Canonical RHS and constant attachment-point orders for a pair of variables
/// sharing a constant (`mmpdb::_get_smirks_order`).
/// `order1[i]` = constant canonical attachment index joined to var1's i-th canonical attachment.
fn canonicalSmirksOrders(
    k: usize,
    sym1: SymClass,
    order1: [3]u8,
    const_sym: SymClass,
    sym2: SymClass,
    order2: [3]u8,
) struct { rhs_order: [3]u8, const_order: [3]u8 } {
    if (k == 1) return .{ .rhs_order = .{ 0, 1, 2 }, .const_order = .{ 0, 1, 2 } };
    const inv1 = invertPerm(order1, k);
    const id: [3]u8 = .{ 0, 1, 2 };
    var best_rhs: [3]u8 = .{ 255, 255, 255 };
    var best_const: [3]u8 = .{ 255, 255, 255 };
    var found = false;

    for (symPerms(sym1)) |s1| {
        const p1 = applyPerm(id, s1, k);
        const p2 = applyPerm(p1, inv1, k);
        for (symPerms(const_sym)) |cs| {
            const p3 = applyPerm(p2, cs, k);
            const p4 = applyPerm(p3, order2, k);
            for (symPerms(sym2)) |s2| {
                const p5 = applyPerm(p4, s2, k);
                if (!found or lexLess(p5, best_rhs, k) or
                    (std.mem.eql(u8, p5[0..k], best_rhs[0..k]) and lexLess(p3, best_const, k)))
                {
                    best_rhs = p5;
                    best_const = p3;
                    found = true;
                }
            }
        }
    }
    return .{ .rhs_order = best_rhs, .const_order = best_const };
}

// ---------------------------------------------------------------------------
// Fragment canonicalization and constant environment extraction

fn countHeavyAtoms(mol: *const Mol) u32 {
    var count: u32 = 0;
    for (mol.atoms.items) |at| {
        if (at.atomic_num > 1 or (at.atomic_num == 1 and at.isotope > 0)) count += 1;
    }
    return count;
}

/// Information about a fragment (variable or constant) after clearing cut map
/// numbers and canonicalizing:
/// - `unlabelled`: canonical SMILES with cut dummies unlabelled
/// - `sym`: attachment-point symmetry class in canonical output order
/// - `orig_maps`: original cut map numbers of the dummies, in canonical output order
/// - `dummy_atoms`: atom indices of the cut dummies in canonical output order
const CanonFrag = struct {
    unlabelled: []u8,
    sym: SymClass,
    num_cuts: u8,
    orig_maps: [3]u32,
    dummy_atoms: [3]AtomIdx,
};

fn canonicalizeFragment(allocator: Allocator, mol: *const Mol, expected_cuts: u8) Allocator.Error!?CanonFrag {
    var copy = try mol.clone(allocator);
    defer copy.deinit();

    var orig_map_by_atom = try allocator.alloc(u32, copy.numAtoms());
    defer allocator.free(orig_map_by_atom);
    @memset(orig_map_by_atom, 0);

    var n_dummies: usize = 0;
    for (copy.atoms.items, 0..) |*at, i| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            orig_map_by_atom[i] = at.atom_map;
            at.atom_map = 0;
            n_dummies += 1;
        }
    }
    if (n_dummies != expected_cuts or n_dummies == 0 or n_dummies > 3) return null;

    const out = try smiles_writer.writeWithOrder(allocator, &copy, .{});
    defer allocator.free(out.atom_order);
    errdefer allocator.free(out.smiles);

    const info = try copy.ringInfo();
    const sym_ranks = try canon.rankAtoms(allocator, &copy, info, .{ .break_ties = false });
    defer allocator.free(sym_ranks);

    var orig_maps: [3]u32 = .{ 0, 0, 0 };
    var dummy_atoms: [3]AtomIdx = .{ 0, 0, 0 };
    var dummy_ranks: [3]u32 = .{ 0, 0, 0 };
    var pos: usize = 0;
    for (out.atom_order) |ai| {
        if (orig_map_by_atom[ai] != 0) {
            if (pos >= 3) return null;
            orig_maps[pos] = orig_map_by_atom[ai];
            dummy_atoms[pos] = ai;
            dummy_ranks[pos] = sym_ranks[ai];
            pos += 1;
        }
    }
    if (pos != expected_cuts) return null;

    return .{
        .unlabelled = out.smiles,
        .sym = classifySymmetry(dummy_ranks[0..pos]),
        .num_cuts = expected_cuts,
        .orig_maps = orig_maps,
        .dummy_atoms = dummy_atoms,
    };
}

/// Writes canonical SMILES of `unlabelled_smiles` with its canonical-order
/// attachment dummies labeled `[*:order[i] + 1]` (or `[*:i+1]` when `order` is
/// identity).
fn writeLabelledSmiles(allocator: Allocator, unlabelled_smiles: []const u8, label_for_canon_pos: [3]u8, k: usize) Error![]u8 {
    var m = try root.parseSmiles(allocator, unlabelled_smiles, .{});
    defer m.deinit();
    const out = try smiles_writer.writeWithOrder(allocator, &m, .{});
    defer allocator.free(out.smiles);
    defer allocator.free(out.atom_order);

    var pos: usize = 0;
    for (out.atom_order) |ai| {
        if (m.atoms.items[ai].atomic_num == 0 and m.atoms.items[ai].atom_map == 0) {
            if (pos < k) {
                m.atoms.items[ai].atom_map = @as(u32, label_for_canon_pos[pos]) + 1;
                pos += 1;
            }
        }
    }
    return smiles_writer.write(allocator, &m, .{});
}

/// Replaces the single `[*:1]` dummy of a 1-cut constant with H and returns the
/// resulting molecule's canonical SMILES (for matching `[*:1][H] >> [*:1]R`).
fn constantWithHSmiles(allocator: Allocator, constant_mol: *const Mol) Error!?[]u8 {
    var copy = try constant_mol.clone(allocator);
    defer copy.deinit();
    var dummy_idx: ?AtomIdx = null;
    for (copy.atoms.items, 0..) |*at, i| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            if (dummy_idx != null) return null;
            dummy_idx = @intCast(i);
            at.atomic_num = 1;
            at.atom_map = 0;
            at.isotope = 0;
            at.explicit_hs = 0;
            at.implicit_hs = 0;
            at.no_implicit = false;
        }
    }
    if (dummy_idx == null) return null;
    _ = try hydrogens.removeHs(&copy);
    valence.update(&copy, false, null) catch return null;
    try stereo.cleanup(allocator, &copy);
    _ = try hydrogens.removeHs(&copy);
    return try smiles_writer.write(allocator, &copy, .{});
}

/// Canonical environment string for a constant SMILES (already labelled with
/// `[*:1]..[*:k]`) at bond radius `radius`.
/// - `radius == 0`: `"[*:1]"` / `"[*:1].[*:2]"` / `"[*:1].[*:2].[*:3]"`.
/// - `radius > 0`: BFS `radius` bonds from the `[*:1]..[*:k]` dummies, keeping
///   the induced subgraph (atoms within `radius` bonds and bonds among them)
///   with attachment labels preserved, written as canonical SMILES.
pub fn constantEnvironment(allocator: Allocator, labelled_const_smiles: []const u8, num_cuts: u8, radius: u32) Error![]u8 {
    if (radius == 0) {
        return switch (num_cuts) {
            1 => try allocator.dupe(u8, "[*:1]"),
            2 => try allocator.dupe(u8, "[*:1].[*:2]"),
            3 => try allocator.dupe(u8, "[*:1].[*:2].[*:3]"),
            else => error.BadOptions,
        };
    }
    var m = try root.parseSmiles(allocator, labelled_const_smiles, .{});
    defer m.deinit();

    const n = m.numAtoms();
    const keep = try allocator.alloc(bool, n);
    defer allocator.free(keep);
    @memset(keep, false);

    var frontier: std.ArrayList(AtomIdx) = .empty;
    defer frontier.deinit(allocator);
    var next_frontier: std.ArrayList(AtomIdx) = .empty;
    defer next_frontier.deinit(allocator);

    for (m.atoms.items, 0..) |at, i| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            keep[i] = true;
            try frontier.append(allocator, @intCast(i));
        }
    }

    var r: u32 = 0;
    while (r < radius) : (r += 1) {
        next_frontier.clearRetainingCapacity();
        for (frontier.items) |u| {
            for (m.bondsOf(u)) |bi| {
                const v = m.neighbor(u, bi);
                if (!keep[v]) {
                    keep[v] = true;
                    try next_frontier.append(allocator, v);
                }
            }
        }
        std.mem.swap(std.ArrayList(AtomIdx), &frontier, &next_frontier);
        if (frontier.items.len == 0) break;
    }

    var edited = try rgroup.extract(allocator, &m, keep, null, &.{});
    defer edited.deinit();
    // Clear aromatic flags on incomplete rings so the subgraph writes cleanly.
    const info = try edited.mol.ringInfo();
    for (edited.mol.atoms.items, 0..) |*at, i| {
        if (at.is_aromatic and !info.isAtomInRing(@intCast(i))) at.is_aromatic = false;
    }
    for (edited.mol.bonds.items, 0..) |*b, i| {
        if (b.is_aromatic and !info.isBondInRing(@intCast(i))) {
            b.is_aromatic = false;
            if (b.order == .aromatic) b.order = .single;
        }
    }
    return try smiles_writer.write(allocator, &edited.mol, .{});
}

// ---------------------------------------------------------------------------
// Index builder

const FragEntry = struct {
    compound_idx: usize,
    var_unlabelled: []const u8,
    var_sym: SymClass,
    attach_order: [3]u8,
    var_heavies: u32,
};

const ConstBucket = struct {
    num_cuts: u8,
    const_sym: SymClass,
    entries: std.ArrayList(FragEntry) = .empty,
};

fn passesVarFilter(var_heavies: u32, total_heavies: u32, opts: Options) bool {
    if (var_heavies < opts.min_variable_heavies) return false;
    if (opts.max_variable_heavies > 0 and var_heavies > opts.max_variable_heavies) return false;
    if (total_heavies > 0) {
        const ratio = @as(f64, @floatFromInt(var_heavies)) / @as(f64, @floatFromInt(total_heavies));
        if (ratio < opts.min_variable_ratio) return false;
        if (ratio > opts.max_variable_ratio) return false;
    }
    return true;
}

/// Builds a matched molecular pair index and aggregates property delta
/// statistics across all transformations and requested environment radii.
pub fn buildIndex(
    allocator: Allocator,
    compounds: []const CompoundInput,
    property_names: []const []const u8,
    options: Options,
) Error!Index {
    if (options.min_cuts < 1 or options.min_cuts > options.max_cuts or options.max_cuts > 3) {
        return error.BadOptions;
    }
    if (options.min_radius > options.max_radius) return error.BadOptions;
    if (!std.math.isFinite(options.min_variable_ratio) or !std.math.isFinite(options.max_variable_ratio) or
        options.min_variable_ratio < 0.0 or options.max_variable_ratio < options.min_variable_ratio)
    {
        return error.BadOptions;
    }

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    errdefer arena_state.deinit();
    const arena = arena_state.allocator();

    // Copy property names into result arena.
    const prop_names_copy = try arena.alloc([]const u8, property_names.len);
    for (property_names, prop_names_copy) |pn, *dst| dst.* = try arena.dupe(u8, pn);

    // Scratch arena for intermediate fragmentation structures.
    var work_arena = std.heap.ArenaAllocator.init(allocator);
    defer work_arena.deinit();
    const wa = work_arena.allocator();

    // Canonical SMILES & heavy atom counts of every compound, plus lookup map
    // for single-cut H-replacements.
    const comp_smiles = try arena.alloc([]const u8, compounds.len);
    const comp_ids = try arena.alloc([]const u8, compounds.len);
    const comp_heavies = try wa.alloc(u32, compounds.len);
    var whole_by_smiles: std.StringHashMapUnmanaged(std.ArrayList(usize)) = .empty;

    for (compounds, 0..) |c, ci| {
        const smi = try smiles_writer.write(arena, c.mol, .{});
        comp_smiles[ci] = smi;
        comp_ids[ci] = try arena.dupe(u8, c.id);
        comp_heavies[ci] = countHeavyAtoms(c.mol);
        const gop = try whole_by_smiles.getOrPut(wa, smi);
        if (!gop.found_existing) gop.value_ptr.* = .empty;
        try gop.value_ptr.append(wa, ci);
    }

    // Compile cut pattern once.
    var own_pattern: ?Query = null;
    defer if (own_pattern) |*p| p.deinit();
    const pattern = options.pattern orelse blk: {
        own_pattern = smarts.parse(allocator, mmpa.default_pattern, null) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => return error.InvalidSmarts,
        };
        break :blk &own_pattern.?;
    };

    var buckets: std.StringHashMapUnmanaged(ConstBucket) = .empty;
    var bucket_keys: std.ArrayList([]const u8) = .empty;
    // Track H-replacement registrations `(const_key, compound_idx)` to avoid duplicates.
    var h_seen: std.StringHashMapUnmanaged(void) = .empty;
    // Track exact `(const_key, compound_idx, var_unlabelled, attach_order)` to avoid duplicate entries.
    var entry_seen: std.StringHashMapUnmanaged(void) = .empty;

    const addBucketEntry = struct {
        fn call(
            a: Allocator,
            bmap: *std.StringHashMapUnmanaged(ConstBucket),
            bkeys: *std.ArrayList([]const u8),
            eseen: *std.StringHashMapUnmanaged(void),
            const_key: []const u8,
            num_cuts: u8,
            const_sym: SymClass,
            entry: FragEntry,
        ) Allocator.Error!void {
            const dedup_key = try std.fmt.allocPrint(a, "{s}\x00{d}\x00{s}\x00{d}{d}{d}", .{
                const_key,             entry.compound_idx,    entry.var_unlabelled,
                entry.attach_order[0], entry.attach_order[1], entry.attach_order[2],
            });
            if (eseen.contains(dedup_key)) return;
            try eseen.put(a, dedup_key, {});

            const gop = try bmap.getOrPut(a, const_key);
            if (!gop.found_existing) {
                const owned_key = try a.dupe(u8, const_key);
                gop.key_ptr.* = owned_key;
                gop.value_ptr.* = .{ .num_cuts = num_cuts, .const_sym = const_sym };
                try bkeys.append(a, owned_key);
            }
            try gop.value_ptr.entries.append(a, entry);
        }
    }.call;

    const mmpa_opts: mmpa.Options = .{
        .min_cuts = options.min_cuts,
        .max_cuts = options.max_cuts,
        .max_cut_bonds = options.max_cut_bonds,
        .pattern = pattern,
    };

    var frag_scratch = std.heap.ArenaAllocator.init(allocator);
    defer frag_scratch.deinit();

    for (compounds, 0..) |c, ci| {
        _ = frag_scratch.reset(.retain_capacity);
        const sa = frag_scratch.allocator();
        var res = try mmpa.fragmentMol(sa, c.mol, mmpa_opts);
        defer res.deinit();

        for (res.items) |frag| {
            if (frag.core == null) {
                // 1-cut: split `chains` into its 2 components.
                var chains_mol = try root.parseSmiles(sa, frag.chains, .{});
                defer chains_mol.deinit();
                const comp = try rgroup.components(sa, &chains_mol);
                var n_comp: u32 = 0;
                for (comp) |cc| n_comp = @max(n_comp, cc + 1);
                if (n_comp != 2) continue;

                var pieces: [2]Mol = undefined;
                const keep = try sa.alloc(bool, chains_mol.numAtoms());
                for (0..2) |pi| {
                    for (comp, keep) |cc, *k| k.* = (cc == pi);
                    var ed = try rgroup.extract(sa, &chains_mol, keep, null, &.{});
                    pieces[pi] = ed.takeMol();
                }
                defer pieces[0].deinit();
                defer pieces[1].deinit();

                const cf0 = (try canonicalizeFragment(sa, &pieces[0], 1)) orelse continue;
                const cf1 = (try canonicalizeFragment(sa, &pieces[1], 1)) orelse continue;
                const h0 = countHeavyAtoms(&pieces[0]);
                const h1 = countHeavyAtoms(&pieces[1]);

                const pairs_1cut = [2]struct {
                    const_cf: CanonFrag,
                    const_mol: *const Mol,
                    var_cf: CanonFrag,
                    var_h: u32,
                }{
                    .{ .const_cf = cf0, .const_mol = &pieces[0], .var_cf = cf1, .var_h = h1 },
                    .{ .const_cf = cf1, .const_mol = &pieces[1], .var_cf = cf0, .var_h = h0 },
                };

                for (pairs_1cut) |side| {
                    if (passesVarFilter(side.var_h, comp_heavies[ci], options)) {
                        try addBucketEntry(wa, &buckets, &bucket_keys, &entry_seen, side.const_cf.unlabelled, 1, .s1, .{
                            .compound_idx = ci,
                            .var_unlabelled = try wa.dupe(u8, side.var_cf.unlabelled),
                            .var_sym = .s1,
                            .attach_order = .{ 0, 1, 2 },
                            .var_heavies = side.var_h,
                        });
                    }
                    // Single-cut H replacement: check if constant capped with H is another indexed compound.
                    if (options.include_h_replacements and options.min_variable_heavies == 0) {
                        if (try constantWithHSmiles(sa, side.const_mol)) |h_smi| {
                            if (whole_by_smiles.get(h_smi)) |matched_compounds| {
                                for (matched_compounds.items) |cj| {
                                    if (!passesVarFilter(0, comp_heavies[cj], options)) continue;
                                    const hkey = try std.fmt.allocPrint(wa, "{s}\x00{d}", .{ side.const_cf.unlabelled, cj });
                                    if (!h_seen.contains(hkey)) {
                                        try h_seen.put(wa, hkey, {});
                                        try addBucketEntry(wa, &buckets, &bucket_keys, &entry_seen, side.const_cf.unlabelled, 1, .s1, .{
                                            .compound_idx = cj,
                                            .var_unlabelled = "[H]*",
                                            .var_sym = .s1,
                                            .attach_order = .{ 0, 1, 2 },
                                            .var_heavies = 0,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                // 2-cut or 3-cut: core is variable, chains is constant.
                var var_mol = try root.parseSmiles(sa, frag.core.?, .{});
                defer var_mol.deinit();
                var const_mol = try root.parseSmiles(sa, frag.chains, .{});
                defer const_mol.deinit();

                var n_cuts: u8 = 0;
                for (var_mol.atoms.items) |at| {
                    if (at.atomic_num == 0 and at.atom_map > 0) n_cuts += 1;
                }
                if (n_cuts < 2 or n_cuts > 3) continue;

                const var_h = countHeavyAtoms(&var_mol);
                if (!passesVarFilter(var_h, comp_heavies[ci], options)) continue;

                const var_cf = (try canonicalizeFragment(sa, &var_mol, n_cuts)) orelse continue;
                const const_cf = (try canonicalizeFragment(sa, &const_mol, n_cuts)) orelse continue;

                // Map each variable canonical dummy position i to the matching constant canonical position.
                var attach_order: [3]u8 = .{ 0, 1, 2 };
                var mapped_ok = true;
                for (0..n_cuts) |vi| {
                    const target_map = var_cf.orig_maps[vi];
                    var found_ci: ?u8 = null;
                    for (0..n_cuts) |ki| {
                        if (const_cf.orig_maps[ki] == target_map) {
                            found_ci = @intCast(ki);
                            break;
                        }
                    }
                    if (found_ci) |fci| {
                        attach_order[vi] = fci;
                    } else {
                        mapped_ok = false;
                        break;
                    }
                }
                if (!mapped_ok) continue;

                try addBucketEntry(wa, &buckets, &bucket_keys, &entry_seen, const_cf.unlabelled, n_cuts, const_cf.sym, .{
                    .compound_idx = ci,
                    .var_unlabelled = try wa.dupe(u8, var_cf.unlabelled),
                    .var_sym = var_cf.sym,
                    .attach_order = attach_order,
                    .var_heavies = var_h,
                });
            }
        }
    }

    // Sort bucket keys deterministically (atom-order independent).
    std.mem.sort([]const u8, bucket_keys.items, {}, struct {
        fn less(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.order(u8, a, b) == .lt;
        }
    }.less);

    // Cache labelled SMILES and constant environments.
    var labelled_cache: std.StringHashMapUnmanaged([]const u8) = .empty;
    var env_cache: std.StringHashMapUnmanaged([]const u8) = .empty;

    const getLabelled = struct {
        fn call(
            cache_a: Allocator,
            out_a: Allocator,
            cache: *std.StringHashMapUnmanaged([]const u8),
            unlabelled: []const u8,
            order: [3]u8,
            k: usize,
        ) Error![]const u8 {
            if (std.mem.eql(u8, unlabelled, "[H]*") and k == 1) return "[*:1][H]";
            const key = try std.fmt.allocPrint(cache_a, "{s}\x00{d}{d}{d}\x00{d}", .{ unlabelled, order[0], order[1], order[2], k });
            if (cache.get(key)) |v| return v;
            const s = try writeLabelledSmiles(out_a, unlabelled, order, k);
            try cache.put(cache_a, key, s);
            return s;
        }
    }.call;

    const getEnv = struct {
        fn call(
            cache_a: Allocator,
            out_a: Allocator,
            cache: *std.StringHashMapUnmanaged([]const u8),
            labelled_const: []const u8,
            num_cuts: u8,
            radius: u32,
        ) Error![]const u8 {
            const key = try std.fmt.allocPrint(cache_a, "{s}\x00{d}", .{ labelled_const, radius });
            if (cache.get(key)) |v| return v;
            const env = try constantEnvironment(out_a, labelled_const, num_cuts, radius);
            try cache.put(cache_a, key, env);
            return env;
        }
    }.call;

    // Rule-environment accumulator: keyed by `from\x00to\x00radius\x00env`.
    const RuleAcc = struct {
        from_smiles: []const u8,
        to_smiles: []const u8,
        radius: u32,
        env: []const u8,
        seen_pairs: std.AutoHashMapUnmanaged(u64, void) = .empty,
        pair_count: usize = 0,
        prop_deltas: []std.ArrayList(f64),
    };
    var rule_map: std.StringHashMapUnmanaged(RuleAcc) = .empty;
    var rule_keys: std.ArrayList([]const u8) = .empty;

    var pairs_out: std.ArrayList(Pair) = .empty;
    var global_pair_seen: std.StringHashMapUnmanaged(void) = .empty;

    const id_order: [3]u8 = .{ 0, 1, 2 };

    const emitDirection = struct {
        fn call(
            wa_in: Allocator,
            arena_in: Allocator,
            compounds_in: []const CompoundInput,
            comp_ids_in: []const []const u8,
            comp_smiles_in: []const []const u8,
            prop_count: usize,
            opts: Options,
            c_key: []const u8,
            b: *const ConstBucket,
            e1: FragEntry,
            e2: FragEntry,
            lcache: *std.StringHashMapUnmanaged([]const u8),
            ecache: *std.StringHashMapUnmanaged([]const u8),
            rmap: *std.StringHashMapUnmanaged(RuleAcc),
            rkeys: *std.ArrayList([]const u8),
            pout: *std.ArrayList(Pair),
            pseen: *std.StringHashMapUnmanaged(void),
        ) Error!void {
            const k: usize = b.num_cuts;
            const orders = canonicalSmirksOrders(k, e1.var_sym, e1.attach_order, b.const_sym, e2.var_sym, e2.attach_order);
            const from_smi = try getLabelled(wa_in, arena_in, lcache, e1.var_unlabelled, id_order, k);
            const to_smi = try getLabelled(wa_in, arena_in, lcache, e2.var_unlabelled, orders.rhs_order, k);
            if (std.mem.eql(u8, from_smi, to_smi)) return;
            if (!opts.symmetric and std.mem.order(u8, from_smi, to_smi) == .gt) return;
            const const_smi = try getLabelled(wa_in, arena_in, lcache, c_key, orders.const_order, k);

            // Emit pair (deduplicated on c1, c2, from, to, const).
            const pkey = try std.fmt.allocPrint(wa_in, "{d}\x00{d}\x00{s}\x00{s}\x00{s}", .{
                e1.compound_idx, e2.compound_idx, from_smi, to_smi, const_smi,
            });
            if (!pseen.contains(pkey)) {
                try pseen.put(wa_in, pkey, {});
                try pout.append(arena_in, .{
                    .compound1 = e1.compound_idx,
                    .compound2 = e2.compound_idx,
                    .id1 = comp_ids_in[e1.compound_idx],
                    .id2 = comp_ids_in[e2.compound_idx],
                    .smiles1 = comp_smiles_in[e1.compound_idx],
                    .smiles2 = comp_smiles_in[e2.compound_idx],
                    .from_smiles = from_smi,
                    .to_smiles = to_smi,
                    .constant_smiles = const_smi,
                    .num_cuts = b.num_cuts,
                });
            }

            // Register compound pair in every requested environment radius.
            const pair_id: u64 = (@as(u64, @intCast(e1.compound_idx)) << 32) | @as(u64, @intCast(e2.compound_idx));
            var r: u32 = opts.min_radius;
            while (r <= opts.max_radius) : (r += 1) {
                const env = try getEnv(wa_in, arena_in, ecache, const_smi, b.num_cuts, r);
                const rkey = try std.fmt.allocPrint(wa_in, "{s}\x00{s}\x00{d}\x00{s}", .{ from_smi, to_smi, r, env });
                const gop = try rmap.getOrPut(wa_in, rkey);
                if (!gop.found_existing) {
                    const deltas = try wa_in.alloc(std.ArrayList(f64), prop_count);
                    for (deltas) |*d| d.* = .empty;
                    gop.value_ptr.* = .{
                        .from_smiles = from_smi,
                        .to_smiles = to_smi,
                        .radius = r,
                        .env = env,
                        .prop_deltas = deltas,
                    };
                    try rkeys.append(wa_in, rkey);
                }
                const acc = gop.value_ptr;
                if (acc.seen_pairs.contains(pair_id)) continue;
                try acc.seen_pairs.put(wa_in, pair_id, {});
                acc.pair_count += 1;

                const p1 = compounds_in[e1.compound_idx].properties;
                const p2 = compounds_in[e2.compound_idx].properties;
                for (0..prop_count) |pi| {
                    if (pi >= p1.len or pi >= p2.len) continue;
                    const v1 = p1[pi] orelse continue;
                    const v2 = p2[pi] orelse continue;
                    if (!std.math.isFinite(v1) or !std.math.isFinite(v2)) continue;
                    try acc.prop_deltas[pi].append(wa_in, v2 - v1);
                }
            }
        }
    }.call;

    for (bucket_keys.items) |ckey| {
        const b = buckets.getPtr(ckey).?;
        const entries = b.entries.items;
        if (entries.len < 2) continue;

        for (0..entries.len) |i| {
            for (i + 1..entries.len) |j| {
                const e1 = entries[i];
                const e2 = entries[j];
                if (e1.compound_idx == e2.compound_idx) continue;
                if (options.max_heavies_transf > 0) {
                    const diff = if (e1.var_heavies > e2.var_heavies) e1.var_heavies - e2.var_heavies else e2.var_heavies - e1.var_heavies;
                    if (diff > options.max_heavies_transf) continue;
                }
                if (options.symmetric) {
                    try emitDirection(wa, arena, compounds, comp_ids, comp_smiles, property_names.len, options, ckey, b, e1, e2, &labelled_cache, &env_cache, &rule_map, &rule_keys, &pairs_out, &global_pair_seen);
                    try emitDirection(wa, arena, compounds, comp_ids, comp_smiles, property_names.len, options, ckey, b, e2, e1, &labelled_cache, &env_cache, &rule_map, &rule_keys, &pairs_out, &global_pair_seen);
                } else {
                    // Canonical direction: emit whichever satisfies `from_smiles <= to_smiles`.
                    try emitDirection(wa, arena, compounds, comp_ids, comp_smiles, property_names.len, options, ckey, b, e1, e2, &labelled_cache, &env_cache, &rule_map, &rule_keys, &pairs_out, &global_pair_seen);
                    try emitDirection(wa, arena, compounds, comp_ids, comp_smiles, property_names.len, options, ckey, b, e2, e1, &labelled_cache, &env_cache, &rule_map, &rule_keys, &pairs_out, &global_pair_seen);
                }
            }
        }
    }

    // Sort pairs deterministically.
    std.mem.sort(Pair, pairs_out.items, {}, struct {
        fn less(_: void, a: Pair, b: Pair) bool {
            var o = std.mem.order(u8, a.from_smiles, b.from_smiles);
            if (o != .eq) return o == .lt;
            o = std.mem.order(u8, a.to_smiles, b.to_smiles);
            if (o != .eq) return o == .lt;
            o = std.mem.order(u8, a.id1, b.id1);
            if (o != .eq) return o == .lt;
            o = std.mem.order(u8, a.id2, b.id2);
            if (o != .eq) return o == .lt;
            return std.mem.order(u8, a.constant_smiles, b.constant_smiles) == .lt;
        }
    }.less);

    // Finalize rule-environments and compute aggregate statistics.
    var rules_out: std.ArrayList(RuleEnv) = .empty;
    for (rule_keys.items) |rkey| {
        const acc = rule_map.getPtr(rkey).?;
        if (acc.pair_count < options.min_pairs) continue;

        var pstats: std.ArrayList(PropertyStats) = .empty;
        for (0..property_names.len) |pi| {
            const deltas = acc.prop_deltas[pi].items;
            if (deltas.len < options.min_pairs) continue;
            std.mem.sort(f64, deltas, {}, std.sort.asc(f64));
            try pstats.append(arena, .{
                .property_index = pi,
                .property_name = prop_names_copy[pi],
                .stats = computeStatsSorted(deltas),
            });
        }
        try rules_out.append(arena, .{
            .from_smiles = acc.from_smiles,
            .to_smiles = acc.to_smiles,
            .radius = acc.radius,
            .env = acc.env,
            .pair_count = acc.pair_count,
            .property_stats = pstats.items,
        });
    }

    // Sort rules deterministically by `(from_smiles, to_smiles, radius, env)`.
    std.mem.sort(RuleEnv, rules_out.items, {}, struct {
        fn less(_: void, a: RuleEnv, b: RuleEnv) bool {
            var o = std.mem.order(u8, a.from_smiles, b.from_smiles);
            if (o != .eq) return o == .lt;
            o = std.mem.order(u8, a.to_smiles, b.to_smiles);
            if (o != .eq) return o == .lt;
            if (a.radius != b.radius) return a.radius < b.radius;
            return std.mem.order(u8, a.env, b.env) == .lt;
        }
    }.less);

    return .{
        .arena = arena_state,
        .property_names = prop_names_copy,
        .pairs = pairs_out.items,
        .rules = rules_out.items,
    };
}

// ---------------------------------------------------------------------------
// Tests

const testing = std.testing;

test "mmpdb aggregate statistics match reference values" {
    const a = testing.allocator;
    // Exact test case from `mmpdb`'s `test_aggregate_values()` on [2.0, 1.0, 3.0, 6.0].
    const st = try computeStats(a, &.{ 2.0, 1.0, 3.0, 6.0 });
    try testing.expectEqual(@as(usize, 4), st.count);
    try testing.expectApproxEqAbs(@as(f64, 3.0), st.mean, 1e-12);
    try testing.expectApproxEqAbs(@as(f64, -1.0), st.kurtosis.?, 1e-12);
    try testing.expectApproxEqAbs(@as(f64, 0.446), st.skewness.?, 1e-3);
    try testing.expectEqual(@as(f64, 1.0), st.min);
    try testing.expectEqual(@as(f64, 1.5), st.q1);
    try testing.expectEqual(@as(f64, 2.5), st.median);
    try testing.expectEqual(@as(f64, 4.5), st.q3);
    try testing.expectEqual(@as(f64, 6.0), st.max);
    try testing.expectApproxEqAbs(@as(f64, 2.7774602993176543), st.paired_t.?, 1e-10);
    try testing.expectApproxEqAbs(@as(f64, 0.06913686926442873), st.p_value.?, 1e-12);

    // Quartile Method-3 checks from mmpdb / Wikipedia.
    const q11 = computeQuartilesSorted(&.{ 6, 7, 15, 36, 39, 40, 41, 42, 43, 47, 49 });
    try testing.expectEqual([3]f64{ 20.25, 40.0, 42.75 }, q11);
    const q6 = computeQuartilesSorted(&.{ 7, 15, 36, 39, 40, 41 });
    try testing.expectEqual([3]f64{ 15.0, 37.5, 40.0 }, q6);
    const q5 = computeQuartilesSorted(&.{ 3, 5, 7, 9, 11 });
    try testing.expectEqual([3]f64{ 4.5, 7.0, 9.5 }, q5);

    // Single value: std, kurtosis, skewness, paired_t, p_value are null.
    const st1 = try computeStats(a, &.{4.2});
    try testing.expectEqual(@as(usize, 1), st1.count);
    try testing.expectEqual(@as(f64, 4.2), st1.mean);
    try testing.expect(st1.std_dev == null);
    try testing.expect(st1.kurtosis == null);
    try testing.expect(st1.skewness == null);
    try testing.expect(st1.paired_t == null);
    try testing.expect(st1.p_value == null);
}

test "MMP indexing finds 1-cut, H-replacement and 2-cut rules with property deltas" {
    const a = testing.allocator;
    const data = [_]struct { id: []const u8, smi: []const u8, logp: f64 }{
        .{ .id = "c1", .smi = "c1ccccc1", .logp = 1.68 },
        .{ .id = "c2", .smi = "Cc1ccccc1", .logp = 1.99 },
        .{ .id = "c3", .smi = "Oc1ccccc1", .logp = 1.39 },
        .{ .id = "c4", .smi = "Fc1ccccc1", .logp = 1.82 },
        .{ .id = "c5", .smi = "Clc1ccccc1", .logp = 2.34 },
        .{ .id = "c6", .smi = "Cc1ccc(O)cc1", .logp = 1.70 },
        .{ .id = "c7", .smi = "Cc1ccc(F)cc1", .logp = 2.13 },
        .{ .id = "c8", .smi = "Cc1ccc(Cl)cc1", .logp = 2.65 },
        .{ .id = "c9", .smi = "Oc1ccc(F)cc1", .logp = 1.53 },
        .{ .id = "c10", .smi = "Oc1ccc(Cl)cc1", .logp = 2.05 },
    };
    var mols: [data.len]Mol = undefined;
    var inputs: [data.len]CompoundInput = undefined;
    var props: [data.len][1]?f64 = undefined;
    var built: usize = 0;
    defer for (mols[0..built]) |*m| m.deinit();
    for (data, 0..) |d, i| {
        mols[i] = try root.parseSmiles(a, d.smi, .{});
        built = i + 1;
        props[i] = .{d.logp};
        inputs[i] = .{ .id = d.id, .mol = &mols[i], .properties = &props[i] };
    }

    var idx = try buildIndex(a, &inputs, &.{"logP"}, .{ .max_radius = 1 });
    defer idx.deinit();

    // Find `[*:1]F >> [*:1]Cl` at radius 0 (3 pairs: c4->c5, c7->c8, c9->c10, delta = +0.52).
    var found_f_cl = false;
    var found_h_me = false;
    for (idx.rules) |rule| {
        if (rule.radius == 0 and std.mem.eql(u8, rule.from_smiles, "[*:1]F") and std.mem.eql(u8, rule.to_smiles, "[*:1]Cl")) {
            found_f_cl = true;
            try testing.expectEqual(@as(usize, 3), rule.pair_count);
            try testing.expectEqual(@as(usize, 1), rule.property_stats.len);
            try testing.expectApproxEqAbs(@as(f64, 0.52), rule.property_stats[0].stats.mean, 1e-9);
        }
        if (rule.radius == 0 and std.mem.eql(u8, rule.from_smiles, "[*:1][H]") and std.mem.eql(u8, rule.to_smiles, "[*:1]C")) {
            found_h_me = true;
            try testing.expectEqual(@as(usize, 4), rule.pair_count);
            try testing.expectApproxEqAbs(@as(f64, 0.31), rule.property_stats[0].stats.mean, 1e-9);
        }
    }
    try testing.expect(found_f_cl);
    try testing.expect(found_h_me);
}

test "MMP indexing is independent of input atom order" {
    const a = testing.allocator;
    const smis_a = [_][]const u8{ "Cc1ccc(O)cc1", "Cc1ccc(F)cc1", "CCc1ccc(O)cc1", "CCc1ccc(F)cc1" };
    const smis_b = [_][]const u8{ "Oc1ccc(C)cc1", "Fc1ccc(C)cc1", "Oc1ccc(CC)cc1", "Fc1ccc(CC)cc1" };
    const vals = [_]f64{ 1.7, 2.1, 2.2, 2.6 };

    const run_one = struct {
        fn call(alloc: Allocator, smis: []const []const u8) !Index {
            var mols: [4]Mol = undefined;
            var inputs: [4]CompoundInput = undefined;
            var props: [4][1]?f64 = undefined;
            var built: usize = 0;
            defer for (mols[0..built]) |*m| m.deinit();
            const ids = [_][]const u8{ "m1", "m2", "m3", "m4" };
            for (smis, 0..) |s, i| {
                mols[i] = try root.parseSmiles(alloc, s, .{});
                built = i + 1;
                props[i] = .{vals[i]};
                inputs[i] = .{ .id = ids[i], .mol = &mols[i], .properties = &props[i] };
            }
            return buildIndex(alloc, &inputs, &.{"p"}, .{ .max_radius = 1 });
        }
    }.call;

    var ia = try run_one(a, &smis_a);
    defer ia.deinit();
    var ib = try run_one(a, &smis_b);
    defer ib.deinit();

    try testing.expectEqual(ia.rules.len, ib.rules.len);
    for (ia.rules, ib.rules) |ra, rb| {
        try testing.expectEqualStrings(ra.from_smiles, rb.from_smiles);
        try testing.expectEqualStrings(ra.to_smiles, rb.to_smiles);
        try testing.expectEqual(ra.radius, rb.radius);
        try testing.expectEqualStrings(ra.env, rb.env);
        try testing.expectEqual(ra.pair_count, rb.pair_count);
    }
}
