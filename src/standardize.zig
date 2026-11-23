//! Molecule standardization: the part of RDKit's `MolStandardize` that a
//! compound registration needs to turn a drawn or supplied structure into
//! the one it files it under.
//!
//! - `fragments` splits a molecule into its connected components, and
//!   `largestFragment` picks one the way RDKit's `LargestFragmentChooser`
//!   does.
//! - `Uncharger` neutralizes charges by adding and removing hydrogens: a
//!   port of RDKit's `Uncharger` (`MolStandardize/Charge.cpp`).
//! - `fragmentParent` and `chargeParent` combine the two.
//! - `Normalizer` rewrites functional groups into a preferred form with
//!   reaction transforms (`reaction.zig`): RDKit's `Normalizer` with its
//!   default transforms.
//! - `removeStereo`, `removeIsotopes` and `clearAtomMaps` drop one kind of
//!   information each.
//!
//! Everything takes sanitized molecules and gives back sanitized molecules.
//!
//! What is not here: of RDKit's `cleanup`, which its parent functions run
//! first unless told to skip it, `MetalDisconnector` and `Reionizer` are
//! not implemented, and the parents here do not run the normalizer on
//! their own. They correspond to RDKit's with `skipStandardize=True`; see
//! `chargeParent` for the one step that differs even then.
//!
//! Three choices depend on zchem's canonical ranks or canonical SMILES,
//! which are not RDKit's: which sites the uncharger leaves charged when it
//! does not neutralize all of them, which of several fragments of equal
//! size and weight is the largest, and which product the normalizer takes
//! when a transform fits at several places. None of them depends on the
//! input atom order, but RDKit can pick differently; see "Standardization"
//! in `docs/rdkit-differences.md`, which also lists the deliberate
//! differences.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const canon = @import("canon.zig");
const hydrogens = @import("hydrogens.zig");
const query_mod = @import("query.zig");
const reaction = @import("reaction.zig");
const sanitize_mod = @import("sanitize.zig");
const smarts = @import("smarts.zig");
const smiles_writer = @import("smiles_writer.zig");
const stereo = @import("stereo.zig");
const substructure = @import("substructure.zig");
const valence = @import("valence.zig");

const Mol = mol_mod.Mol;
const Atom = mol_mod.Atom;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const Query = query_mod.Query;

/// Changing charges and hydrogen counts ends in a new sanitization, which
/// can fail: the input was not a sanitized molecule, or (rarely) the
/// neutral form has no Kekule structure.
pub const Error = sanitize_mod.SanitizeError;

const none = std.math.maxInt(u32);

// ---------------------------------------------------------------------------
// Fragments

/// The connected components of a molecule. Bonds of every order connect,
/// dative and zero-order bonds included, as in RDKit's `GetMolFrags`.
pub const Components = struct {
    allocator: Allocator,
    /// Component of every atom. Components are numbered in the order of
    /// their lowest atom.
    of: []u32,
    count: u32,

    pub fn find(allocator: Allocator, mol: *const Mol) Allocator.Error!Components {
        const n = mol.numAtoms();
        const of = try allocator.alloc(u32, n);
        errdefer allocator.free(of);
        @memset(of, none);
        const stack = try allocator.alloc(AtomIdx, n);
        defer allocator.free(stack);
        var count: u32 = 0;
        for (0..n) |seed| {
            if (of[seed] != none) continue;
            of[seed] = count;
            stack[0] = @intCast(seed);
            var top: usize = 1;
            while (top > 0) {
                top -= 1;
                const a = stack[top];
                for (mol.bondsOf(a)) |bi| {
                    const nbr = mol.neighbor(a, bi);
                    if (of[nbr] != none) continue;
                    of[nbr] = count;
                    stack[top] = nbr;
                    top += 1;
                }
            }
            count += 1;
        }
        return .{ .allocator = allocator, .of = of, .count = count };
    }

    pub fn deinit(self: *Components) void {
        self.allocator.free(self.of);
        self.* = undefined;
    }
};

/// Copies components into molecules of their own: all of them, component
/// `c` into `outs[c]`, or just `only` into `outs[0]`.
///
/// Atoms keep their relative order, and every atom keeps its bond list in
/// the order it had. A component contains all neighbours of its atoms, so
/// the chirality tags, which are relative to that list, stay valid as they
/// are; so do hydrogen counts, valences and aromaticity.
fn copyComponents(allocator: Allocator, mol: *const Mol, of: []const u32, outs: []Mol, only: ?u32) Allocator.Error!void {
    const n = mol.numAtoms();
    const atom_map = try allocator.alloc(AtomIdx, n);
    defer allocator.free(atom_map);
    const bond_map = try allocator.alloc(BondIdx, mol.numBonds());
    defer allocator.free(bond_map);

    for (mol.atoms.items, 0..) |a, i| {
        if (only) |c| if (of[i] != c) continue;
        atom_map[i] = try outs[if (only == null) of[i] else 0].addAtom(a);
    }
    for (mol.bonds.items, 0..) |b, bi| {
        if (only) |c| if (of[b.begin] != c) continue;
        const out = &outs[if (only == null) of[b.begin] else 0];
        const nb = try out.addBond(atom_map[b.begin], atom_map[b.end], b.order);
        var copy = b;
        copy.begin = atom_map[b.begin];
        copy.end = atom_map[b.end];
        copy.stereo_atoms = if (b.stereo == .none) .{ 0, 0 } else .{ atom_map[b.stereo_atoms[0]], atom_map[b.stereo_atoms[1]] };
        out.bonds.items[nb] = copy;
        bond_map[bi] = nb;
    }
    // `addBond` appended to the bond lists in bond index order, which need
    // not be the order of the lists copied from.
    for (0..n) |i| {
        if (only) |c| if (of[i] != c) continue;
        const out = &outs[if (only == null) of[i] else 0];
        for (mol.bondsOf(@intCast(i)), out.adjacency.items[atom_map[i]].items) |old, *new| new.* = bond_map[old];
    }
    if (mol.coords) |coords| {
        for (outs) |*out| {
            if (out.numAtoms() == 0) continue;
            out.coords = try allocator.alloc(mol_mod.Coord, out.numAtoms());
            out.coords_3d = mol.coords_3d;
        }
        for (coords, 0..) |xyz, i| {
            if (only) |c| if (of[i] != c) continue;
            outs[if (only == null) of[i] else 0].coords.?[atom_map[i]] = xyz;
        }
    }
}

fn copyComponent(allocator: Allocator, mol: *const Mol, of: []const u32, c: u32) Allocator.Error!Mol {
    var out = [1]Mol{Mol.init(allocator)};
    errdefer out[0].deinit();
    try copyComponents(allocator, mol, of, &out, c);
    return out[0];
}

/// Splits a molecule into its connected components, each a molecule owned
/// by `allocator`, in the order of their lowest atom (RDKit:
/// `Chem.GetMolFrags(mol, asMols=True)`). Stereo, isotopes, charges, atom
/// maps and coordinates are kept. Free the result with `freeFragments`.
pub fn fragments(allocator: Allocator, mol: *const Mol) Allocator.Error![]Mol {
    var comps = try Components.find(allocator, mol);
    defer comps.deinit();
    const outs = try allocator.alloc(Mol, comps.count);
    for (outs) |*o| o.* = Mol.init(allocator);
    errdefer freeFragments(allocator, outs);
    try copyComponents(allocator, mol, comps.of, outs, null);
    return outs;
}

pub fn freeFragments(allocator: Allocator, frags: []Mol) void {
    for (frags) |*f| f.deinit();
    allocator.free(frags);
}

/// Options of RDKit's `LargestFragmentChooser`, with its defaults.
pub const LargestFragmentOptions = struct {
    /// A fragment with a carbon atom beats any fragment without one.
    prefer_organic: bool = false,
    /// Compare the number of atoms before the weight
    /// (`largestFragmentChooserUseAtomCount`).
    use_atom_count: bool = true,
    /// Leave hydrogen counts out of the number of atoms and of the weight
    /// (`largestFragmentChooserCountHeavyAtomsOnly`). Off by default, as in
    /// RDKit: `[Cl-]` and `[NH4+]` then differ by four atoms.
    heavy_atoms_only: bool = false,
};

/// The largest fragment of a molecule, as a molecule owned by `allocator`
/// (RDKit: `LargestFragmentChooser.choose`).
///
/// Fragments are compared by, in this order: having a carbon atom (with
/// `prefer_organic`), the number of atoms (hydrogens included unless
/// `heavy_atoms_only`), and a weight that is not the molecular weight but
/// RDKit's stand-in for it: 100 per unit of atomic number, plus the isotope
/// label, minus a tenth of the formal charge, plus the hydrogen count. If
/// that leaves a tie, the fragment whose canonical SMILES sorts first wins.
///
/// Deliberate differences from RDKit: the weight is summed exactly (RDKit
/// adds doubles, so two fragments of the same composition can differ in the
/// last bit depending on atom order), and the SMILES compared are zchem's.
pub fn largestFragment(allocator: Allocator, mol: *const Mol, options: LargestFragmentOptions) Allocator.Error!Mol {
    var comps = try Components.find(allocator, mol);
    defer comps.deinit();
    if (comps.count <= 1) return mol.clone(allocator);

    const Stats = struct { organic: bool = false, atoms: u32 = 0, weight_tenths: i64 = 0 };
    const stats = try allocator.alloc(Stats, comps.count);
    defer allocator.free(stats);
    @memset(stats, .{});
    for (mol.atoms.items, comps.of) |a, c| {
        const s = &stats[c];
        const hs: u32 = if (options.heavy_atoms_only) 0 else a.totalHs();
        s.organic = s.organic or a.atomic_num == 6;
        s.atoms += 1 + hs;
        s.weight_tenths += 1000 * @as(i64, a.atomic_num) + 10 * @as(i64, a.isotope) - a.formal_charge + 10 * @as(i64, hs);
    }

    var best: u32 = 0;
    var best_smiles: ?[]u8 = null;
    defer if (best_smiles) |s| allocator.free(s);
    for (stats[1..], 1..) |s, i| {
        const b = stats[best];
        if (options.prefer_organic and s.organic != b.organic) {
            if (!s.organic) continue;
        } else {
            if (options.use_atom_count and s.atoms != b.atoms) {
                if (s.atoms < b.atoms) continue;
            } else if (s.weight_tenths != b.weight_tenths) {
                if (s.weight_tenths < b.weight_tenths) continue;
            } else {
                // Equal SMILES are the same fragment twice, and either will do.
                if (best_smiles == null) best_smiles = try componentSmiles(allocator, mol, comps.of, best);
                const smiles = try componentSmiles(allocator, mol, comps.of, @intCast(i));
                if (std.mem.order(u8, smiles, best_smiles.?) != .lt) {
                    allocator.free(smiles);
                    continue;
                }
                allocator.free(best_smiles.?);
                best_smiles = smiles;
                best = @intCast(i);
                continue;
            }
        }
        best = @intCast(i);
        if (best_smiles) |old| allocator.free(old);
        best_smiles = null;
    }
    return copyComponent(allocator, mol, comps.of, best);
}

fn componentSmiles(allocator: Allocator, mol: *const Mol, of: []const u32, c: u32) Allocator.Error![]u8 {
    var frag = try copyComponent(allocator, mol, of, c);
    defer frag.deinit();
    return smiles_writer.write(allocator, &frag, .{});
}

// ---------------------------------------------------------------------------
// Charges

/// Brings a molecule whose charges, hydrogen counts, isotopes or atom maps
/// were edited back to what a reader would have produced: the tail of the
/// pipeline every reader ends in.
fn reperceive(allocator: Allocator, mol: *Mol) Error!void {
    try hydrogens.removeHs(mol);
    try sanitize_mod.sanitize(allocator, mol, null);
    try stereo.cleanup(allocator, mol);
    // A hydrogen kept to carry a cis/trans mark that clean-up then removed.
    try hydrogens.removeHs(mol);
}

pub const UnchargeOptions = struct {
    /// Where only some of the charged sites are neutralized, choose them by
    /// canonical rank, so that the result does not depend on the atom order
    /// (`canonicalOrder`). That is the case for anions when some have to
    /// stay to balance positive charges that cannot be removed, and for
    /// cations when fewer protons have to go than there are sites. RDKit
    /// only ranks the anions: its result for `[NH3+]CCC[NH2+]C.F[B-](F)(F)F`
    /// depends on which nitrogen is written first.
    canonical_order: bool = true,
    /// Neutralize every site that can be, even if that leaves a net charge:
    /// the carboxylate of a betaine is protonated although its quaternary
    /// nitrogen stays charged (`force`).
    force: bool = false,
    /// Only add and remove protons. Without it carbocations and cations of
    /// the elements left of carbon are neutralized by adding a hydride, and
    /// anions of those elements by removing one: `[BH4-]` becomes `B`
    /// (`protonationOnly`).
    protonation_only: bool = false,
};

/// Neutralizes charges by adding and removing hydrogens: RDKit's
/// `rdMolStandardize.Uncharger`, with the compiled patterns it needs.
/// Create one and use it for any number of molecules.
///
/// The rules, which are RDKit's:
///
/// - Positive atoms with a hydrogen lose it (`[NH3+]` to `N`), unless they
///   sit next to exactly one negative atom (an N-oxide drawn `[NH+][O-]`).
///   Positive atoms without one (quaternary nitrogen, metal ions) cannot be
///   neutralized.
/// - Negative atoms gain a hydrogen, unless they sit next to a positive
///   atom (nitro groups, N-oxides, ylides). Only charges of -1 are touched:
///   oxide and sulfide ions stay as they are.
/// - Oxygens and sulfurs of acid anions are handled as acids even next to a
///   positive atom, leaving one per positive charge of that atom alone:
///   nitrate `[O-][N+](=O)[O-]` becomes `O[N+](=O)[O-]`.
/// - Unless `force` is set, as many negative charges are left as there are
///   positive charges that cannot be removed, so a zwitterion with a
///   quaternary nitrogen stays one, and positive charges are only removed
///   while the molecule has a net positive charge.
///
/// One consequence of how RDKit counts is kept: when the positive charge
/// that cannot be removed *exceeds* the number of anionic sites
/// (`[Fe+3].CC(=O)[O-]`), every anion is neutralized instead of none.
pub const Uncharger = struct {
    queries: [patterns.len]Query,

    const pos_h = 0;
    const pos_noh = 1;
    const neg = 2;
    const neg_acid = 3;
    const patterns = [_][]const u8{
        "[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]",
        "[+,+2,+3,+4;h0;!$(*~[-])]",
        "[-!$(*~[+,+2,+3,+4])]",
        // Carboxylate, carbonate, sulfi(a)te and their thio analogues;
        // phosphi(a)te and nitrate; hali(a)te and perhalate; tetrazole.
        "[$([O,S;-][C,S;+0]=[O,S])," ++
            "$([O,S;-][N,P;+](=[O,S])[O,S;-])," ++
            "$([O-][Cl,Br,I;+,+2,+3][O-])," ++
            "$([n-]1nnnc1),$([n-]1ncnn1)]",
    };

    pub fn init(allocator: Allocator) Allocator.Error!Uncharger {
        var self: Uncharger = undefined;
        var done: usize = 0;
        errdefer for (self.queries[0..done]) |*q| q.deinit();
        inline for (patterns, 0..) |pattern, i| {
            self.queries[i] = smarts.parse(allocator, pattern, null) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.InvalidSmarts => unreachable,
            };
            done = i + 1;
        }
        return self;
    }

    pub fn deinit(self: *Uncharger) void {
        for (&self.queries) |*q| q.deinit();
        self.* = undefined;
    }

    /// The neutralized form of the sanitized molecule `mol`, owned by
    /// `allocator`.
    pub fn uncharge(self: *const Uncharger, allocator: Allocator, mol: *const Mol, options: UnchargeOptions) Error!Mol {
        var out = try mol.clone(allocator);
        errdefer out.deinit();
        _ = try self.unchargeInPlace(allocator, &out, options);
        return out;
    }

    /// `uncharge` on the molecule itself; returns whether anything changed.
    /// After an error the molecule is half edited and only good for
    /// `deinit`.
    pub fn unchargeInPlace(self: *const Uncharger, allocator: Allocator, mol: *Mol, options: UnchargeOptions) Error!bool {
        var charged = false;
        for (mol.atoms.items) |a| charged = charged or a.formal_charge != 0;
        if (!charged) return false;

        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const scratch = arena.allocator();
        const n = mol.numAtoms();

        // Which atoms each pattern accepts, in atom order: all four are
        // single-atom patterns, so this is the list of their matches.
        var sites: [patterns.len][]AtomIdx = undefined;
        {
            var target = try substructure.Target.init(scratch, mol);
            for (&self.queries, &sites) |*q, *list| {
                var atom_test = try substructure.AtomTest.init(scratch, &target, q);
                var found: std.ArrayList(AtomIdx) = .empty;
                for (mol.atoms.items, 0..) |a, i| {
                    if (a.formal_charge == 0) continue;
                    if (try atom_test.matches(@intCast(i))) try found.append(scratch, @intCast(i));
                }
                list.* = found.items;
            }
        }

        // Hydrogen counts as they change; written back at the end.
        const hs = try scratch.alloc(i32, n);
        for (mol.atoms.items, hs) |a, *h| h.* = a.totalHs();
        const atoms = mol.atoms.items;

        // Positive charge that cannot be removed.
        var fixed_positive: i64 = 0;
        for (sites[pos_noh]) |i| fixed_positive += atoms[i].formal_charge;
        for (sites[pos_h]) |i| {
            if (hDeltaRemovingPos(mol, i, hs[i], options.protonation_only) == 0) fixed_positive += atoms[i].formal_charge;
        }

        // Where not every site is neutralized, which ones are must not
        // depend on the atom order: anions when some have to stay to
        // balance the positive charge that stays, cations when the molecule
        // turns neutral before all of them are done. (RDKit ranks only the
        // anions and takes the cations in atom order.)
        const anions_chosen = fixed_positive > 0 and (sites[neg].len > 0 or sites[neg_acid].len > 0);
        const cations_chosen = !options.force and sites[pos_h].len > 1;
        if (options.canonical_order and (anions_chosen or cations_chosen)) {
            const rank = try canon.rankAtoms(scratch, mol, try mol.ringInfo(), .{});
            const byRank = struct {
                fn lessThan(r: []const u32, a: AtomIdx, b: AtomIdx) bool {
                    return r[a] < r[b];
                }
            }.lessThan;
            for ([_]usize{ neg, neg_acid, pos_h }) |k| std.mem.sort(AtomIdx, sites[k], @as([]const u32, rank), byRank);
        }

        // The negative sites in the order they are neutralized: first those
        // that are not acids, then the acids.
        var neg_sites: std.ArrayList(AtomIdx) = .empty;
        try neg_sites.ensureTotalCapacity(scratch, sites[neg].len + sites[neg_acid].len);
        const is_acid = try scratch.alloc(bool, n);
        @memset(is_acid, false);
        for (sites[neg_acid]) |i| is_acid[i] = true;
        for (sites[neg]) |i| {
            if (!is_acid[i]) neg_sites.appendAssumeCapacity(i);
        }
        // An acid anion next to a positive atom balances it within the
        // group: one per positive charge is left alone (once for nitrate).
        const balanced = try scratch.alloc(i32, n);
        @memset(balanced, 0);
        for (sites[neg_acid]) |i| {
            var skip = false;
            for (mol.bondsOf(i)) |bi| {
                const nbr = mol.neighbor(i, bi);
                const nbr_charge = atoms[nbr].formal_charge;
                if (nbr_charge <= 0) continue;
                if (balanced[nbr] < nbr_charge) {
                    balanced[nbr] += 1;
                    skip = true;
                }
                break;
            }
            if (!skip) neg_sites.appendAssumeCapacity(i);
        }

        var changed = false;

        // Negative charges beyond those needed to balance the positive
        // charge that stays. (A negative count runs through all of them;
        // see the type's comment.)
        var surplus: i64 = @intCast(neg_sites.items.len);
        if (!options.force) surplus -= fixed_positive;
        if (surplus != 0) {
            for (neg_sites.items) |i| {
                const delta = hDeltaRemovingNeg(mol, i, hs[i], options.protonation_only);
                if (delta == 0) continue;
                hs[i] += delta;
                atoms[i].formal_charge += 1;
                changed = true;
                surplus -= 1;
                if (surplus == 0) break;
            }
        }

        var net_charge: i64 = 0;
        for (atoms) |a| net_charge += a.formal_charge;

        // Positive charges, while a net charge remains.
        if (net_charge > 0 or options.force) {
            for (sites[pos_h]) |i| {
                while (atoms[i].formal_charge > 0 and (net_charge > 0 or options.force)) {
                    const delta = hDeltaRemovingPos(mol, i, hs[i], options.protonation_only);
                    if (delta == 0) break;
                    hs[i] += delta;
                    atoms[i].formal_charge -= 1;
                    changed = true;
                    net_charge -= 1;
                }
                if (net_charge == 0 and !options.force) break;
            }
        }
        if (!changed) return false;

        for (atoms, hs, 0..) |*a, h, i| {
            if (h != a.totalHs()) setHydrogens(mol, @intCast(i), @intCast(h));
        }
        try reperceive(allocator, mol);
        return true;
    }
};

/// Hydrogens to add to a negative atom to remove one charge, 0 if that is
/// not possible. Elements left of carbon give up a hydride instead.
fn hDeltaRemovingNeg(mol: *Mol, idx: AtomIdx, hs: i32, protonation_only: bool) i32 {
    const early = element.isEarly(mol.atoms.items[idx].atomic_num);
    if (early and (hs == 0 or protonation_only)) return 0;
    const delta: i32 = if (early) -1 else 1;
    return if (validAfter(mol, idx, 1, hs + delta)) delta else 0;
}

/// The same for a positive atom. Carbon is treated like the elements left
/// of it (RDKit issue 2792): a carbocation takes up a hydride.
fn hDeltaRemovingPos(mol: *Mol, idx: AtomIdx, hs: i32, protonation_only: bool) i32 {
    const atomic_num = mol.atoms.items[idx].atomic_num;
    const carbon_or_early = atomic_num == 6 or element.isEarly(atomic_num);
    if (carbon_or_early and protonation_only) return 0;
    if (!carbon_or_early and hs == 0) return 0;
    const delta: i32 = if (carbon_or_early) 1 else -1;
    return if (validAfter(mol, idx, -1, hs + delta)) delta else 0;
}

/// Whether the atom would still have an allowed valence with its charge
/// changed by `charge_delta` and `hs` hydrogens.
///
/// RDKit does not ask: it turns hexafluorophosphate `F[P-](F)(F)(F)(F)F`
/// into `F[PH](F)(F)(F)(F)F` and a pentacoordinate silicate into a
/// five-valent silane, molecules it then cannot read back. Here such a
/// site counts as one that cannot be neutralized.
fn validAfter(mol: *Mol, idx: AtomIdx, charge_delta: i8, hs: i32) bool {
    const a = &mol.atoms.items[idx];
    const saved = a.*;
    defer a.* = saved;
    a.formal_charge += charge_delta;
    a.explicit_hs = std.math.cast(u8, hs) orelse return false;
    a.no_implicit = true;
    const ev = valence.calcExplicit(mol, idx, true) catch return false;
    _ = valence.calcImplicit(mol, idx, ev, true) catch return false;
    return true;
}

/// Gives an atom `hs` hydrogens: implied by its valence where that comes
/// out right, as an ordinary atom written without brackets would have them,
/// and as an explicit count otherwise.
fn setHydrogens(mol: *Mol, idx: AtomIdx, hs: u8) void {
    const a = &mol.atoms.items[idx];
    a.explicit_hs = 0;
    a.no_implicit = false;
    if (a.radical_electrons == 0) {
        if (valence.updateAtom(mol, idx, false)) |_| {
            if (a.implicit_hs == hs) return;
        } else |_| {}
    }
    a.explicit_hs = hs;
    a.no_implicit = true;
}

// ---------------------------------------------------------------------------
// Parents

pub const ParentOptions = struct {
    /// See `LargestFragmentOptions.prefer_organic` (RDKit:
    /// `CleanupParameters.preferOrganic`).
    prefer_organic: bool = false,
    /// See `UnchargeOptions.canonical_order` (RDKit:
    /// `CleanupParameters.doCanonical`).
    canonical_order: bool = true,
};

/// The fragment parent: the largest fragment. RDKit:
/// `rdMolStandardize.FragmentParent(mol, skipStandardize=True)`; without
/// `skipStandardize` RDKit runs its `cleanup` first, which is not
/// implemented here (see the top of this file).
pub fn fragmentParent(allocator: Allocator, mol: *const Mol, options: ParentOptions) Allocator.Error!Mol {
    return largestFragment(allocator, mol, .{ .prefer_organic = options.prefer_organic });
}

/// The charge parent: the largest fragment, neutralized.
///
/// RDKit's `ChargeParent(mol, skipStandardize=True)` is the same two steps
/// followed by `cleanup` (`RemoveHs`, `MetalDisconnector`, `Normalizer`,
/// `Reionizer`, `AssignStereochemistry`). Of that only the hydrogen removal
/// and the stereo clean-up are done here, as part of every `uncharge`. The
/// exact RDKit equivalent is therefore
/// `Uncharger().uncharge(LargestFragmentChooser().choose(mol))`.
pub fn chargeParent(uncharger: *const Uncharger, allocator: Allocator, mol: *const Mol, options: ParentOptions) Error!Mol {
    var parent = try fragmentParent(allocator, mol, options);
    errdefer parent.deinit();
    _ = try uncharger.unchargeInPlace(allocator, &parent, .{ .canonical_order = options.canonical_order });
    return parent;
}

// ---------------------------------------------------------------------------
// Helpers

/// Removes all stereo: chirality tags and cis/trans marks (RDKit:
/// `Chem.RemoveStereochemistry`, the step of `StereoParent`). A hydrogen
/// atom that was only kept to say which side of a double bond it is on is
/// folded into its neighbour.
pub fn removeStereo(mol: *Mol) Allocator.Error!void {
    for (mol.atoms.items) |*a| a.chiral_tag = .none;
    for (mol.bonds.items) |*b| {
        b.stereo = .none;
        b.stereo_atoms = .{ 0, 0 };
        b.dir = .none;
    }
    try hydrogens.removeHs(mol);
}

/// Removes all isotope labels (RDKit: `atom.SetIsotope(0)` on every atom,
/// the step of `IsotopeParent`). Deuterium and tritium atoms become
/// ordinary hydrogens and are folded into their neighbours, and stereo that
/// only the labels made real goes.
pub fn removeIsotopes(allocator: Allocator, mol: *Mol) Error!void {
    var changed = false;
    for (mol.atoms.items) |*a| {
        changed = changed or a.isotope != 0;
        a.isotope = 0;
    }
    if (changed) try reperceive(allocator, mol);
}

/// Removes all atom-map numbers (RDKit: `atom.SetAtomMapNum(0)` on every
/// atom). Mapped hydrogen atoms are folded into their neighbours, and
/// stereo that only the map numbers made real goes.
pub fn clearAtomMaps(allocator: Allocator, mol: *Mol) Error!void {
    var changed = false;
    for (mol.atoms.items) |*a| {
        changed = changed or a.atom_map != 0;
        a.atom_map = 0;
    }
    if (changed) try reperceive(allocator, mol);
}

// ---------------------------------------------------------------------------
// Normalizer

/// A named single-reactant reaction SMARTS.
pub const Transform = struct {
    name: []const u8,
    smarts: []const u8,
};

/// RDKit's default normalization transforms
/// (`MolStandardize/TransformCatalog/normalizations.in`), in its order.
pub const default_normalizations = [_]Transform{
    .{ .name = "Nitro to N+(O-)=O", .smarts = "[N,P,As,Sb;X3:1](=[O,S,Se,Te:2])=[O,S,Se,Te:3]>>[*+1:1]([*-1:2])=[*:3]" },
    .{ .name = "Sulfone to S(=O)(=O)", .smarts = "[S+2:1]([O-:2])([O-:3])>>[S+0:1](=[O-0:2])(=[O-0:3])" },
    .{ .name = "Pyridine oxide to n+O-", .smarts = "[nH0+0:1]=[OH0+0:2]>>[n+:1][O-:2]" },
    .{ .name = "Azide to N=N+=N-", .smarts = "[*:1][N:2]=[N:3]#[N:4]>>[*:1][N:2]=[N+:3]=[N-:4]" },
    .{ .name = "Diazo/azo to =N+=N-", .smarts = "[*:1]=[N:2]#[N:3]>>[*:1]=[N+:2]=[N-:3]" },
    .{ .name = "Sulfoxide to -S+(O-)-", .smarts = "[!O:1][S+0;X3:2](=[O:3])[!O:4]>>[*:1][S+1:2]([O-:3])[*:4]" },
    .{ .name = "Phosphate to P(O-)=O", .smarts = "[O,S,Se,Te;-1:1][P+;D4:2][O,S,Se,Te;-1:3]>>[*+0:1]=[P+0;D5:2][*-1:3]" },
    .{ .name = "C/S+N to C/S=N+", .smarts = "[C,S&!$([S+]-[O-]);X3+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]" },
    .{ .name = "P+N to P=N+", .smarts = "[P;X4+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]" },
    .{ .name = "Normalize hydrazine-diazonium", .smarts = "[CX4:1][NX3H:2]-[NX3H:3][CX4:4][NX2+:5]#[NX1:6]>>[CX4:1][NH0:2]=[NH+:3][C:4][N+0:5]=[NH:6]" },
    .{ .name = "Recombine 1,3-separated charges", .smarts = "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[N,P,As,Sb,O,S,Se,Te;+1:3]>>[*-0:1]=[*:2]-[*+0:3]" },
    .{ .name = "Recombine 1,3-separated charges", .smarts = "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]>>[*-0:1]:[*:2]-[*+0:3]" },
    .{ .name = "Recombine 1,3-separated charges", .smarts = "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]>>[*-0:1]=[*:2]:[*+0:3]" },
    .{ .name = "Recombine 1,5-separated charges", .smarts = "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[A:3]-[A:4]=[N,P,As,Sb,O,S,Se,Te;+1:5]>>[*-0:1]=[*:2]-[*:3]=[*:4]-[*+0:5]" },
    .{ .name = "Recombine 1,5-separated charges", .smarts = "[n,o,p,s;-1:1]:[a:2]:[a:3]:[c:4]=[N,O,P,S;+1:5]>>[*-0:1]:[*:2]:[*:3]:[c:4]-[*+0:5]" },
    .{ .name = "Recombine 1,5-separated charges", .smarts = "[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]>>[*-0:1]=[c:2]:[*:3]:[*:4]:[*+0:5]" },
    .{ .name = "Normalize 1,3 conjugated cation", .smarts = "[N,O!$(*N);+0!H0:1]-[A:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>[*+1:1]=[*:2]-[*+0:3]" },
    .{ .name = "Normalize 1,3 conjugated cation", .smarts = "[n;+0!H0:1]:[c:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>[*+1:1]:[*:2]-[*+0:3]" },
    .{ .name = "Normalize 1,5 conjugated cation", .smarts = "[N,O!$(*N);+0!H0:1]-[A:2]=[A:3]-[A:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>[*+1:1]=[*:2]-[*:3]=[*:4]-[*+0:5]" },
    .{ .name = "Normalize 1,5 conjugated cation", .smarts = "[n;+0!H0:1]:[a:2]:[a:3]:[c:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>[n+1:1]:[*:2]:[*:3]:[*:4]-[*+0:5]" },
    .{ .name = "Charge normalization", .smarts = "[F,Cl,Br,I,At;-1:1]=[O:2]>>[*-0:1][O-:2]" },
    .{ .name = "Charge recombination", .smarts = "[N,P,As,Sb;-1:1]=[C+;v3:2]>>[*+0:1]#[C+0:2]" },
};

/// Rewrites functional groups into a preferred form by applying reaction
/// transforms until none changes the molecule: RDKit's
/// `rdMolStandardize.Normalizer`, with its default transforms unless others
/// are given. Nitro groups and sulfoxides get their charge-separated form,
/// 1,3- and 1,5-separated charges are recombined, conjugated cations are
/// moved to the preferred atom, and so on; see `default_normalizations`.
///
/// The procedure is RDKit's (`Normalizer::normalize`). Each fragment is
/// handled on its own. The transforms are tried in order; the first one
/// that changes the fragment into something not seen before is taken, and
/// the list is started over, at most `max_restarts` times. Applying one
/// transform means running it as a reaction, taking a product and running
/// it again on that, up to 20 times or until it no longer matches. Where a
/// transform fits at several places with different products, the product
/// whose canonical SMILES sorts first is taken. That is zchem's canonical
/// SMILES here and RDKit's there, so the two can settle on different
/// products when the places compete for the same atoms; the choice does not
/// depend on the atom order in either. Products that cannot be kekulized
/// are passed over.
pub const Normalizer = struct {
    allocator: Allocator,
    transforms: []reaction.Reaction,
    /// RDKit: `maxRestarts`.
    max_restarts: u32 = 200,

    pub const InitError = error{
        /// A transform is not a valid reaction SMARTS with one reactant
        /// template and at least one product template.
        InvalidTransform,
    } || Allocator.Error;

    /// A normalizer with RDKit's default transforms.
    pub fn init(allocator: Allocator) Allocator.Error!Normalizer {
        return initWith(allocator, &default_normalizations, null) catch |err| switch (err) {
            error.InvalidTransform => unreachable,
            error.OutOfMemory => error.OutOfMemory,
        };
    }

    /// A normalizer with the given transforms. When one is rejected,
    /// `failed` receives its index.
    pub fn initWith(allocator: Allocator, transforms: []const Transform, failed: ?*usize) InitError!Normalizer {
        var list: std.ArrayList(reaction.Reaction) = .empty;
        errdefer {
            for (list.items) |*r| r.deinit();
            list.deinit(allocator);
        }
        try list.ensureTotalCapacityPrecise(allocator, transforms.len);
        for (transforms, 0..) |t, i| {
            if (failed) |f| f.* = i;
            var rxn = reaction.Reaction.parse(allocator, t.smarts, null) catch |err| switch (err) {
                error.InvalidReaction => return error.InvalidTransform,
                error.OutOfMemory => return error.OutOfMemory,
            };
            if (rxn.numReactants() != 1 or rxn.numProducts() == 0 or rxn.validation.errors > 0) {
                rxn.deinit();
                return error.InvalidTransform;
            }
            list.appendAssumeCapacity(rxn);
        }
        return .{ .allocator = allocator, .transforms = try list.toOwnedSlice(allocator) };
    }

    pub fn deinit(self: *Normalizer) void {
        for (self.transforms) |*r| r.deinit();
        self.allocator.free(self.transforms);
        self.* = undefined;
    }

    /// The normalized form of a sanitized molecule, owned by `allocator`.
    /// A molecule no transform applies to comes back as a copy.
    pub fn normalize(self: *const Normalizer, allocator: Allocator, mol: *const Mol) Error!Mol {
        if (mol.numAtoms() == 0) return mol.clone(allocator);
        const frags = try fragments(allocator, mol);
        defer freeFragments(allocator, frags);
        var changed = false;
        for (frags) |*frag| changed = (try self.normalizeFragment(allocator, frag)) or changed;
        if (!changed) return mol.clone(allocator);

        var out = Mol.init(allocator);
        errdefer out.deinit();
        for (frags) |*frag| try appendMol(&out, frag);
        try reperceive(allocator, &out);
        return out;
    }

    /// RDKit: `Normalizer::normalizeFragment`. Replaces `frag` when a
    /// transform applies.
    fn normalizeFragment(self: *const Normalizer, allocator: Allocator, frag: *Mol) Error!bool {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        var seen: std.StringHashMapUnmanaged(void) = .empty;
        var changed = false;
        for (0..self.max_restarts) |_| {
            var next = (try self.firstNewProduct(allocator, frag, arena.allocator(), &seen)) orelse break;
            errdefer next.deinit();
            const copy = try next.clone(frag.allocator);
            next.deinit();
            frag.deinit();
            frag.* = copy;
            changed = true;
        }
        return changed;
    }

    /// The result of the first transform that turns `frag` into something
    /// not in `seen`, which it is then added to.
    fn firstNewProduct(self: *const Normalizer, allocator: Allocator, frag: *Mol, seen_allocator: Allocator, seen: *std.StringHashMapUnmanaged(void)) Error!?Mol {
        var target = try substructure.Target.init(allocator, frag);
        defer target.deinit();
        for (self.transforms) |*rxn| {
            if (!try target.hasMatch(&rxn.reactants[0], .{})) continue;
            var result = (try applyTransform(allocator, rxn, frag)) orelse continue;
            defer allocator.free(result.smiles);
            errdefer result.mol.deinit();
            if (seen.contains(result.smiles)) {
                result.mol.deinit();
                continue;
            }
            try seen.put(seen_allocator, try seen_allocator.dupe(u8, result.smiles), {});
            return result.mol;
        }
        return null;
    }

    const Applied = struct { smiles: []u8, mol: Mol };

    /// RDKit: `Normalizer::applyTransform`: the transform applied until it
    /// no longer matches, or null when it gives no usable product.
    fn applyTransform(allocator: Allocator, rxn: *const reaction.Reaction, mol: *Mol) Error!?Applied {
        var current: ?Applied = null;
        errdefer if (current) |*c| {
            allocator.free(c.smiles);
            c.mol.deinit();
        };
        for (0..20) |_| {
            const input: *Mol = if (current) |*c| &c.mol else mol;
            var sets = rxn.runReactants(allocator, &.{input}, .{}) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.InvalidReaction, error.ReactantCountMismatch => unreachable,
            };
            defer sets.deinit();
            var best: ?Applied = null;
            errdefer if (best) |*b| {
                allocator.free(b.smiles);
                b.mol.deinit();
            };
            for (0..sets.len()) |i| {
                const product = &sets.get(i)[0];
                // Valences that are too high pass; what cannot be kekulized
                // does not.
                sanitize_mod.sanitizeWith(allocator, product, .{ .clean_up = false, .check_valence = false }, null) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    else => continue,
                };
                try stereo.cleanup(allocator, product);
                const smiles = try smiles_writer.write(allocator, product, .{});
                if (best) |*b| {
                    if (!std.mem.lessThan(u8, smiles, b.smiles)) {
                        allocator.free(smiles);
                        continue;
                    }
                    allocator.free(b.smiles);
                    b.mol.deinit();
                }
                errdefer allocator.free(smiles);
                best = .{ .smiles = smiles, .mol = try product.clone(allocator) };
            }
            const next = best orelse break;
            best = null;
            if (current) |*c| {
                allocator.free(c.smiles);
                c.mol.deinit();
            }
            current = next;
        }
        return current;
    }
};

/// Appends a copy of `src` to `dst`; every atom keeps its bond list in the
/// order it had.
fn appendMol(dst: *Mol, src: *const Mol) Allocator.Error!void {
    const atom_base = dst.numAtoms();
    const bond_base = dst.numBonds();
    for (src.atoms.items) |a| _ = try dst.addAtom(a);
    for (src.bonds.items) |b| {
        const nb = try dst.addBond(atom_base + b.begin, atom_base + b.end, b.order);
        var copy = b;
        copy.begin += atom_base;
        copy.end += atom_base;
        if (b.stereo != .none) copy.stereo_atoms = .{ atom_base + b.stereo_atoms[0], atom_base + b.stereo_atoms[1] };
        dst.bonds.items[nb] = copy;
    }
    for (0..src.numAtoms()) |i| {
        for (src.bondsOf(@intCast(i)), dst.adjacency.items[atom_base + i].items) |old, *new| new.* = bond_base + old;
    }
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const root = @import("root.zig");

fn expectSmiles(expected: []const u8, mol: *Mol) !void {
    const got = try smiles_writer.write(testing.allocator, mol, .{});
    defer testing.allocator.free(got);
    try testing.expectEqualStrings(expected, got);
}

/// zchem's canonical SMILES of `smiles`, to compare with.
fn canonical(smiles: []const u8) ![]u8 {
    var m = try root.parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    return smiles_writer.write(testing.allocator, &m, .{});
}

fn expectSame(expected_smiles: []const u8, mol: *Mol) !void {
    const expected = try canonical(expected_smiles);
    defer testing.allocator.free(expected);
    try expectSmiles(expected, mol);
}

test "fragments are split in the order of their first atom" {
    var m = try root.parseSmiles(testing.allocator, "[Na+].CC(=O)[O-].O.[13CH4].[NH4+:7]", .{});
    defer m.deinit();
    const frags = try fragments(testing.allocator, &m);
    defer freeFragments(testing.allocator, frags);
    try testing.expectEqual(@as(usize, 5), frags.len);
    const expected = [_][]const u8{ "[Na+]", "CC(=O)[O-]", "O", "[13CH4]", "[NH4+:7]" };
    for (frags, expected) |*f, e| try expectSame(e, f);

    var empty = Mol.init(testing.allocator);
    defer empty.deinit();
    const no_frags = try fragments(testing.allocator, &empty);
    defer freeFragments(testing.allocator, no_frags);
    try testing.expectEqual(@as(usize, 0), no_frags.len);
}

test "stereo survives fragment extraction" {
    // A centre and a double bond in the second fragment, written so that
    // ring closures and the other fragment's bonds interleave with theirs,
    // and in several atom orders.
    const cases = [_][2][]const u8{
        .{ "[Na+].C[C@H](N)C(=O)[O-]", "C[C@H](N)C(=O)[O-]" },
        .{ "C[C@H](N)C(=O)[O-].[Na+]", "C[C@H](N)C(=O)[O-]" },
        .{ "Cl.F/C=C/C[C@@H]1CCCN1", "F/C=C/C[C@@H]1CCCN1" },
        .{ "Cl.N1CCC[C@H]1C/C=C/F", "F/C=C/C[C@@H]1CCCN1" },
        // Ring-closure digits open in one fragment and close after another
        // fragment's atoms: bond lists are no longer in bond index order.
        .{ "[C@@H]12CCCN1.O1CC1.C2/C=C/F", "F/C=C/C[C@@H]1CCCN1" },
        .{ "F/C=C\\C[C@]1(C)CC[C@@H](O)C1.OC(=O)C(F)(F)F", "F/C=C\\C[C@]1(C)CC[C@@H](O)C1" },
        .{ "OC(=O)C(F)(F)F.C1[C@H](O)CC[C@@]1(C)C/C=C\\F", "F/C=C\\C[C@]1(C)CC[C@@H](O)C1" },
        .{ "[2H][C@](F)(Cl)Br.[2H]O[2H]", "[2H][C@](F)(Cl)Br" },
        .{ "[Cl-].C[N@+]1(CC)CC[C@H](F)C1", "C[N@+]1(CC)CC[C@H](F)C1" },
    };
    for (cases) |case| {
        errdefer std.debug.print("smiles: {s}\n", .{case[0]});
        var m = try root.parseSmiles(testing.allocator, case[0], .{});
        defer m.deinit();
        var largest = try largestFragment(testing.allocator, &m, .{});
        defer largest.deinit();
        try expectSame(case[1], &largest);

        // The pieces put side by side are the molecule again.
        const whole = try smiles_writer.write(testing.allocator, &m, .{});
        defer testing.allocator.free(whole);
        const frags = try fragments(testing.allocator, &m);
        defer freeFragments(testing.allocator, frags);
        var joined: std.ArrayList(u8) = .empty;
        defer joined.deinit(testing.allocator);
        for (frags, 0..) |*f, i| {
            if (i > 0) try joined.append(testing.allocator, '.');
            const s = try smiles_writer.write(testing.allocator, f, .{});
            defer testing.allocator.free(s);
            try joined.appendSlice(testing.allocator, s);
        }
        const rejoined = try canonical(joined.items);
        defer testing.allocator.free(rejoined);
        try testing.expectEqualStrings(whole, rejoined);
    }
}

test "fragments keep their coordinates" {
    var m = try root.parseSmiles(testing.allocator, "[Na+].CO", .{});
    defer m.deinit();
    try m.setCoords(&.{ .{ 9, 9, 9 }, .{ 0, 0, 0 }, .{ 1.4, 0, 0.5 } }, true);
    var largest = try largestFragment(testing.allocator, &m, .{});
    defer largest.deinit();
    try testing.expectEqual(@as(u32, 2), largest.numAtoms());
    try testing.expect(largest.coords_3d);
    try testing.expectEqual(@as(f64, 1.4), largest.coords.?[1][0]);
}

test "largest fragment follows RDKit's order of criteria" {
    const Case = struct { in: []const u8, out: []const u8, options: LargestFragmentOptions = .{} };
    const cases = [_]Case{
        .{ .in = "CC(=O)[O-].[Na+]", .out = "CC(=O)[O-]" },
        .{ .in = "c1ccccc1", .out = "c1ccccc1" },
        // Hydrogens count: ammonium (5 atoms) beats chloride and bromide.
        .{ .in = "[Br-].[NH4+]", .out = "[NH4+]" },
        .{ .in = "[Br-].[NH4+]", .out = "[Br-]", .options = .{ .heavy_atoms_only = true } },
        // Equal count: the heavier one.
        .{ .in = "[Cl-].[Br-]", .out = "[Br-]" },
        .{ .in = "C.[13CH4]", .out = "[13CH4]" },
        // The charge enters the weight with a negative sign.
        .{ .in = "[Fe+2].[Fe+3]", .out = "[Fe+2]" },
        // Weight before count when asked, and organic before everything.
        .{ .in = "CCCC.[Pt]", .out = "CCCC" },
        .{ .in = "CCCC.[Pt]", .out = "[Pt]", .options = .{ .use_atom_count = false } },
        .{ .in = "CCCC.[Pt]", .out = "CCCC", .options = .{ .use_atom_count = false, .prefer_organic = true } },
        .{ .in = "O=S(=O)(O)O.C", .out = "O=S(=O)(O)O" },
        .{ .in = "O=S(=O)(O)O.C", .out = "C", .options = .{ .prefer_organic = true } },
        .{ .in = "C.O=S(=O)(O)O", .out = "C", .options = .{ .prefer_organic = true } },
        .{ .in = "O.O=S(=O)(O)O", .out = "O=S(=O)(O)O", .options = .{ .prefer_organic = true } },
        // Isomers tie on count and weight; the SMILES decides, whichever
        // comes first in the input.
        .{ .in = "CCO.COC", .out = "CCO" },
        .{ .in = "COC.CCO", .out = "CCO" },
        .{ .in = "CCO.CCO", .out = "CCO" },
    };
    for (cases) |case| {
        errdefer std.debug.print("smiles: {s}\n", .{case.in});
        var m = try root.parseSmiles(testing.allocator, case.in, .{});
        defer m.deinit();
        var largest = try largestFragment(testing.allocator, &m, case.options);
        defer largest.deinit();
        try expectSame(case.out, &largest);
    }
}

const UnchargeCase = struct { in: []const u8, out: []const u8 };

fn expectUncharged(uncharger: *const Uncharger, cases: []const UnchargeCase, options: UnchargeOptions) !void {
    for (cases) |case| {
        errdefer std.debug.print("smiles: {s}\n", .{case.in});
        var m = try root.parseSmiles(testing.allocator, case.in, .{});
        defer m.deinit();
        var out = try uncharger.uncharge(testing.allocator, &m, options);
        defer out.deinit();
        try expectSame(case.out, &out);
    }
}

// Expected values are RDKit 2026.09.2's (`Uncharger().uncharge`), except
// where noted.
test "uncharger" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    try expectUncharged(&uncharger, &.{
        .{ .in = "CCO", .out = "CCO" },
        .{ .in = "CC(=O)[O-]", .out = "CC(=O)O" },
        .{ .in = "C[NH3+]", .out = "CN" },
        .{ .in = "[NH3+]CC(=O)[O-]", .out = "NCC(=O)O" },
        .{ .in = "[NH3+]CC[O-]", .out = "NCCO" },
        .{ .in = "CC[O-].[NH4+]", .out = "CCO.N" },
        .{ .in = "[NH4+].[NH4+].[O-]C(=O)CCC(=O)[O-]", .out = "N.N.OC(=O)CCC(=O)O" },
        .{ .in = "c1cc[nH+]cc1", .out = "c1ccncc1" },
        .{ .in = "c1cc[n-]c1", .out = "c1cc[nH]c1" },
        .{ .in = "c1nn[n-]n1", .out = "c1nn[nH]n1" },
        .{ .in = "C[N-]C", .out = "CNC" },
        .{ .in = "[OH-]", .out = "O" },
        .{ .in = "[OH3+]", .out = "O" },
        .{ .in = "[Cl-]", .out = "Cl" },
        .{ .in = "[H-]", .out = "[HH]" },
        .{ .in = "[CH3-]", .out = "C" },
        .{ .in = "C[PH+](C)C", .out = "CP(C)C" },
        .{ .in = "Cl[I-]Cl", .out = "Cl[IH]Cl" },
        // Charge-separated groups stay.
        .{ .in = "C[N+](=O)[O-]", .out = "C[N+](=O)[O-]" },
        .{ .in = "C[N+](C)(C)[O-]", .out = "C[N+](C)(C)[O-]" },
        .{ .in = "C[S+](C)[O-]", .out = "C[S+](C)[O-]" },
        .{ .in = "C[NH2+][O-]", .out = "C[NH2+][O-]" },
        .{ .in = "C[NH+]([O-])[O-]", .out = "C[NH+]([O-])[O-]" },
        // Acids next to a positive atom: one anion per positive charge stays.
        .{ .in = "[O-][N+](=O)[O-]", .out = "O[N+](=O)[O-]" },
        .{ .in = "[O-][Cl+3]([O-])([O-])[O-]", .out = "O[Cl+3]([O-])([O-])[O-]" },
        .{ .in = "[O-]S(=O)(=O)[O-]", .out = "OS(=O)(=O)O" },
        .{ .in = "OP(=O)([O-])[O-]", .out = "OP(=O)(O)O" },
        // Only single negative charges are touched.
        .{ .in = "[O-2]", .out = "[O-2]" },
        .{ .in = "[S-2]", .out = "[S-2]" },
        // Cations without a hydrogen stay, and keep their counter-ions.
        .{ .in = "C[N+](C)(C)C", .out = "C[N+](C)(C)C" },
        .{ .in = "C[O+](C)C", .out = "C[O+](C)C" },
        .{ .in = "[H+]", .out = "[H+]" },
        .{ .in = "[Na+].[Cl-]", .out = "[Na+].[Cl-]" },
        .{ .in = "[Ca+2].CC(=O)[O-].CC(=O)[O-]", .out = "[Ca+2].CC(=O)[O-].CC(=O)[O-]" },
        .{ .in = "C[N+](C)(C)CC(=O)[O-]", .out = "C[N+](C)(C)CC(=O)[O-]" },
        .{ .in = "[O-]c1ccccc1[N+](C)(C)C", .out = "[O-]c1ccccc1[N+](C)(C)C" },
        // One anion balances the cation, the other is protonated. Here the
        // two are equivalent, so there is nothing to choose.
        .{ .in = "C[n+]1ccccc1.[O-]C(=O)CC(=O)[O-]", .out = "C[n+]1ccccc1.[O-]C(=O)CC(=O)O" },
        // More fixed positive charge than anions: all anions go (RDKit's
        // counting, kept).
        .{ .in = "[Fe+3].CC(=O)[O-]", .out = "[Fe+3].CC(=O)O" },
        .{ .in = "C[N+](C)(C)CC(C(=O)[O-])C[N+](C)(C)C", .out = "C[N+](C)(C)CC(C(=O)O)C[N+](C)(C)C" },
        // Hydrides: boron and aluminium give one up, carbon takes one.
        .{ .in = "[BH4-]", .out = "B" },
        .{ .in = "[AlH4-]", .out = "[AlH3]" },
        .{ .in = "F[B-](F)(F)F", .out = "F[B-](F)(F)F" },
        .{ .in = "C[CH+]C", .out = "CCC" },
        .{ .in = "C[C-]=O", .out = "CC=O" },
    }, .{});
}

test "uncharger: anions whose neutral form has no valid valence stay" {
    // RDKit returns `F[PH](F)(F)(F)(F)F` and `C[SiH](C)(C)(C)C`, which it
    // cannot read back.
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    try expectUncharged(&uncharger, &.{
        .{ .in = "F[P-](F)(F)(F)(F)F", .out = "F[P-](F)(F)(F)(F)F" },
        .{ .in = "F[As-](F)(F)(F)(F)F", .out = "F[As-](F)(F)(F)(F)F" },
        .{ .in = "C[Si-](C)(C)(C)C", .out = "C[Si-](C)(C)(C)C" },
        .{ .in = "F[P-](F)(F)(F)(F)F.C[NH3+]", .out = "F[P-](F)(F)(F)(F)F.C[NH3+]" },
        .{ .in = "F[P-](F)(F)(F)(F)F.[NH3+]CC(=O)[O-]", .out = "F[P-](F)(F)(F)(F)F.[NH3+]CC(=O)O" },
    }, .{});
    try expectUncharged(&uncharger, &.{
        .{ .in = "F[P-](F)(F)(F)(F)F.C[NH3+]", .out = "F[P-](F)(F)(F)(F)F.CN" },
    }, .{ .force = true });
}

test "uncharger: rings that stop being aromatic" {
    // RDKit's uncharger does not sanitize what it returns: the aromatic
    // flags stay, and the SMILES of its results, `c1cccc1` and `c1cccccc1`,
    // cannot be read. After `SanitizeMol` they are these molecules.
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    try expectUncharged(&uncharger, &.{
        .{ .in = "c1ccc[cH-]1", .out = "C1=CC=CC1" },
        .{ .in = "c1ccc[cH+]cc1", .out = "C1=CC=CCC=C1" },
    }, .{});
}

test "uncharger options" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    try expectUncharged(&uncharger, &.{
        .{ .in = "C[N+](C)(C)CC(=O)[O-]", .out = "C[N+](C)(C)CC(=O)O" },
        .{ .in = "[Na+].[Cl-]", .out = "[Na+].Cl" },
        .{ .in = "[O-]c1ccccc1[N+](C)(C)C", .out = "Oc1ccccc1[N+](C)(C)C" },
        .{ .in = "[Ca+2].CC(=O)[O-].CC(=O)[O-]", .out = "[Ca+2].CC(=O)O.CC(=O)O" },
        .{ .in = "C[NH+]([O-])[O-]", .out = "CN([O-])[O-]" },
        .{ .in = "[NH3+]CC(=O)[O-]", .out = "NCC(=O)O" },
    }, .{ .force = true });
    try expectUncharged(&uncharger, &.{
        .{ .in = "[BH4-]", .out = "[BH4-]" },
        .{ .in = "[AlH4-]", .out = "[AlH4-]" },
        .{ .in = "C[CH+]C", .out = "C[CH+]C" },
        .{ .in = "c1ccc[cH+]cc1", .out = "c1ccc[cH+]cc1" },
        .{ .in = "[NH3+]CC(=O)[O-]", .out = "NCC(=O)O" },
        .{ .in = "[CH3-]", .out = "C" },
    }, .{ .protonation_only = true });
}

test "uncharger: the anion that stays does not depend on atom order" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    // Two different carboxylates and one quaternary nitrogen: one stays
    // charged. Which one follows from zchem's canonical ranks (here it is
    // the one RDKit keeps too, the one nearer the nitrogen); it must be the
    // same however the molecule is written.
    const spellings = [_][]const u8{
        "C[N+](C)(C)CC(C(=O)[O-])CCC(=O)[O-]",
        "[O-]C(=O)CCC(C(=O)[O-])C[N+](C)(C)C",
        "C(CC(=O)[O-])C(C[N+](C)(C)C)C([O-])=O",
    };
    var first: ?[]u8 = null;
    defer if (first) |f| testing.allocator.free(f);
    for (spellings) |smiles| {
        var m = try root.parseSmiles(testing.allocator, smiles, .{});
        defer m.deinit();
        var out = try uncharger.uncharge(testing.allocator, &m, .{});
        defer out.deinit();
        const got = try smiles_writer.write(testing.allocator, &out, .{});
        if (first) |f| {
            defer testing.allocator.free(got);
            try testing.expectEqualStrings(f, got);
        } else first = got;
        var charges: i32 = 0;
        var negative: u32 = 0;
        for (out.atoms.items) |a| {
            charges += a.formal_charge;
            negative += @intFromBool(a.formal_charge < 0);
        }
        try testing.expectEqual(@as(i32, 0), charges);
        try testing.expectEqual(@as(u32, 1), negative);
    }
    // In input order the first one written is protonated.
    try expectUncharged(&uncharger, &.{
        .{ .in = spellings[0], .out = "C[N+](C)(C)CC(C(=O)O)CCC(=O)[O-]" },
        .{ .in = spellings[1], .out = "C[N+](C)(C)CC(C(=O)[O-])CCC(=O)O" },
    }, .{ .canonical_order = false });
}

test "uncharger: the cation that stays does not depend on atom order" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    // Two ammonium groups and a tetrafluoroborate, which keeps its charge:
    // the net charge is gone after one proton.
    const spellings = [_][]const u8{
        "[NH3+]CCC[NH2+]C.F[B-](F)(F)F",
        "C[NH2+]CCC[NH3+].F[B-](F)(F)F",
        "F[B-](F)(F)F.C(C[NH3+])C[NH2+]C",
    };
    var first: ?[]u8 = null;
    defer if (first) |f| testing.allocator.free(f);
    for (spellings) |smiles| {
        var m = try root.parseSmiles(testing.allocator, smiles, .{});
        defer m.deinit();
        var out = try uncharger.uncharge(testing.allocator, &m, .{});
        defer out.deinit();
        const got = try smiles_writer.write(testing.allocator, &out, .{});
        if (first) |f| {
            defer testing.allocator.free(got);
            try testing.expectEqualStrings(f, got);
        } else first = got;
    }
    // In input order, as RDKit does it, the first one written goes.
    try expectUncharged(&uncharger, &.{
        .{ .in = spellings[0], .out = "NCCC[NH2+]C.F[B-](F)(F)F" },
        .{ .in = spellings[1], .out = "CNCCC[NH3+].F[B-](F)(F)F" },
    }, .{ .canonical_order = false });
}

test "uncharger keeps stereo that is still there" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    try expectUncharged(&uncharger, &.{
        .{ .in = "[NH3+][C@@H](C)C(=O)[O-]", .out = "N[C@@H](C)C(=O)O" },
        .{ .in = "[O-]C(=O)/C=C/C(=O)[O-]", .out = "OC(=O)/C=C/C(=O)O" },
        .{ .in = "[O-]C(=O)/C=C\\C[NH+]1CCC[C@H]1C", .out = "OC(=O)/C=C\\CN1CCC[C@H]1C" },
        // A protonated amine is a centre, the amine is not.
        .{ .in = "C[N@H+](CC)C(C)C", .out = "CN(CC)C(C)C" },
        // A carbanion centre that gets a second hydrogen is none.
        .{ .in = "C[C@H-]CC", .out = "CCCC" },
        // A phosphine is one, with the lone pair where the hydrogen was.
        .{ .in = "C[P@H+](CC)c1ccccc1", .out = "C[P@](CC)c1ccccc1" },
        .{ .in = "c1ccccc1[P@@H+](CC)C", .out = "C[P@](CC)c1ccccc1" },
    }, .{});
}

test "uncharger leaves the hydrogens as a reader would" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    var m = try root.parseSmiles(testing.allocator, "[NH3+]CC(=O)[O-].c1cc[n-]c1", .{});
    defer m.deinit();
    var out = try uncharger.uncharge(testing.allocator, &m, .{});
    defer out.deinit();
    var reference = try root.parseSmiles(testing.allocator, "NCC(=O)O.c1cc[nH]c1", .{});
    defer reference.deinit();
    for (out.atoms.items, reference.atoms.items) |a, r| {
        try testing.expectEqual(r.explicit_hs, a.explicit_hs);
        try testing.expectEqual(r.implicit_hs, a.implicit_hs);
        try testing.expectEqual(r.no_implicit, a.no_implicit);
        try testing.expectEqual(r.formal_charge, a.formal_charge);
    }
    // The input is not touched.
    try expectSame("[NH3+]CC(=O)[O-].c1cc[n-]c1", &m);
}

test "parents" {
    var uncharger = try Uncharger.init(testing.allocator);
    defer uncharger.deinit();
    const Case = struct { in: []const u8, fragment: []const u8, charge: []const u8, options: ParentOptions = .{} };
    const cases = [_]Case{
        .{ .in = "[Na+].CC(=O)[O-]", .fragment = "CC(=O)[O-]", .charge = "CC(=O)O" },
        .{ .in = "Cl.C[C@H]([NH3+])C(=O)[O-]", .fragment = "C[C@H]([NH3+])C(=O)[O-]", .charge = "C[C@H](N)C(=O)O" },
        .{ .in = "[Cl-].C[N+](C)(C)C", .fragment = "C[N+](C)(C)C", .charge = "C[N+](C)(C)C" },
        // Hydrogens count as atoms: ethylamine (10) beats trifluoroacetic
        // acid (8).
        .{ .in = "OC(=O)C(F)(F)F.CCN", .fragment = "CCN", .charge = "CCN" },
        .{ .in = "[O-]C(=O)C(F)(F)F.CC(C)(C)c1ccccc1[NH3+]", .fragment = "CC(C)(C)c1ccccc1[NH3+]", .charge = "CC(C)(C)c1ccccc1N" },
        .{ .in = "[O-]P(=O)(O)OP(=O)(O)O.C[NH3+]", .fragment = "[O-]P(=O)(O)OP(=O)(O)O", .charge = "OP(=O)(O)OP(=O)(O)O" },
        .{
            .in = "[O-]P(=O)(O)OP(=O)(O)O.C[NH3+]",
            .fragment = "C[NH3+]",
            .charge = "CN",
            .options = .{ .prefer_organic = true },
        },
    };
    for (cases) |case| {
        errdefer std.debug.print("smiles: {s}\n", .{case.in});
        var m = try root.parseSmiles(testing.allocator, case.in, .{});
        defer m.deinit();
        var fp = try fragmentParent(testing.allocator, &m, case.options);
        defer fp.deinit();
        try expectSame(case.fragment, &fp);
        var cp = try chargeParent(&uncharger, testing.allocator, &m, case.options);
        defer cp.deinit();
        try expectSame(case.charge, &cp);
    }
}

test "removing stereo, isotopes and atom maps" {
    const a = testing.allocator;
    {
        var m = try root.parseSmiles(a, "C[C@H](N)C(=O)O.F/C=C/F.[H]/C(C)=C/F", .{});
        defer m.deinit();
        try removeStereo(&m);
        try expectSame("CC(N)C(=O)O.FC=CF.CC=CF", &m);
        // The hydrogen that carried the mark is a count again.
        for (m.atoms.items) |atom| try testing.expect(atom.atomic_num != 1);
    }
    {
        var m = try root.parseSmiles(a, "[13CH3][C@H](N)C(=O)O.[2H]O[2H].[2H][C@H](C)F.C[C@H]([13CH3])O", .{});
        defer m.deinit();
        try removeIsotopes(a, &m);
        // The first centre does not depend on the labels; the others do.
        try expectSame("C[C@H](N)C(=O)O.O.CCF.CC(C)O", &m);
        for (m.atoms.items) |atom| try testing.expect(atom.atomic_num != 1);
    }
    {
        var m = try root.parseSmiles(a, "[CH3:1][C@H](N)C(=O)[OH:2].[H:3]C.[CH3:4][C@H]([CH3:5])O", .{});
        defer m.deinit();
        try clearAtomMaps(a, &m);
        try expectSame("C[C@H](N)C(=O)O.C.CC(C)O", &m);
        for (m.atoms.items) |atom| try testing.expect(atom.atomic_num != 1 and atom.atom_map == 0);
    }
    {
        // Nothing to remove: nothing changes.
        var m = try root.parseSmiles(a, "C[C@H](N)C(=O)O", .{});
        defer m.deinit();
        try removeIsotopes(a, &m);
        try clearAtomMaps(a, &m);
        try expectSame("C[C@H](N)C(=O)O", &m);
    }
}

fn expectNormalized(normalizer: *const Normalizer, input: []const u8, expected: []const u8) !void {
    const a = testing.allocator;
    var m = try root.parseSmiles(a, input, .{});
    defer m.deinit();
    var out = try normalizer.normalize(a, &m);
    defer out.deinit();
    errdefer std.debug.print("normalizing {s}\n", .{input});
    try expectSame(expected, &out);
}

test "normalizer: RDKit's default transforms" {
    var normalizer = try Normalizer.init(testing.allocator);
    defer normalizer.deinit();
    const cases = [_][2][]const u8{
        // Sulfoxides are charge separated, sulfones are not.
        .{ "CS(=O)C", "C[S+](C)[O-]" },
        .{ "C[S+2]([O-])([O-])C", "CS(C)(=O)=O" },
        .{ "CS(C)(=O)=O", "CS(C)(=O)=O" },
        .{ "c1ccn(=O)cc1", "[O-][n+]1ccccc1" },
        // The reader already charge-separates these two.
        .{ "CN(=O)=O", "C[N+]([O-])=O" },
        .{ "CN=N#N", "CN=[N+]=[N-]" },
        // Phosphorus with two anionic oxygens, not with one.
        .{ "C[P+](C)([O-])[O-]", "CP(C)(=O)[O-]" },
        .{ "C[P+](C)(C)[O-]", "C[P+](C)(C)[O-]" },
        // Carbocations next to nitrogen.
        .{ "C[C+](N)N", "CC(N)=[NH2+]" },
        // Charges three and five atoms apart are recombined.
        .{ "[O-]C=[NH+]C", "CNC=O" },
        .{ "[O-]C=CC=[NH+]C", "CNC=CC=O" },
        .{ "[O-]c1cccc[n+]1C", "Cn1ccccc1=O" },
        // The second iminium has no anion left to recombine with.
        .{ "[O-]C(C=[NH+]C)=[NH+]C", "CNC(=O)C=[NH+]C" },
        // A conjugated cation moves to the nitrogen that has a hydrogen.
        .{ "CN(C)C=[N+](C)C", "CN(C)C=[N+](C)C" },
        .{ "NC=[N+](C)C", "CN(C)C=[NH2+]" },
        // Nothing to do.
        .{ "CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Oc1ccccc1C(=O)O" },
        .{ "[NH2+]=Cc1ccc[nH]1", "[NH2+]=Cc1ccc[nH]1" },
    };
    for (cases) |c| try expectNormalized(&normalizer, c[0], c[1]);
}

test "normalizer: fragments, stereo, repeated groups" {
    var normalizer = try Normalizer.init(testing.allocator);
    defer normalizer.deinit();
    // Each fragment on its own.
    try expectNormalized(&normalizer, "CC(=O)[O-].CS(=O)C.[Na+]", "CC(=O)[O-].C[S+](C)[O-].[Na+]");
    // The same group twice: the transform is applied until it no longer fits.
    try expectNormalized(&normalizer, "CS(=O)CCS(C)=O", "C[S+]([O-])CC[S+](C)[O-]");
    // Stereo at and next to the group stays.
    try expectNormalized(&normalizer, "C[S@](=O)CC", "CC[S@+](C)[O-]");
    try expectNormalized(&normalizer, "C[C@H](N)CS(C)=O", "C[C@H](N)C[S+](C)[O-]");
    // The double bond moves; the new one has no configuration.
    try expectNormalized(&normalizer, "[O-]/C=C/C=[N+](C)C", "CN(C)C=CC=O");

    // An empty molecule stays empty.
    var empty = Mol.init(testing.allocator);
    defer empty.deinit();
    var out = try normalizer.normalize(testing.allocator, &empty);
    defer out.deinit();
    try testing.expectEqual(@as(u32, 0), out.numAtoms());
}

test "normalizer: own transforms" {
    const a = testing.allocator;
    var normalizer = try Normalizer.initWith(a, &.{
        .{ .name = "thiol to alcohol", .smarts = "[C:1][SH]>>[C:1]O" },
        .{ .name = "enol to ketone", .smarts = "[C:1]=[C:2][OH:3]>>[C:1][C:2]=[O:3]" },
    }, null);
    defer normalizer.deinit();
    try expectNormalized(&normalizer, "SCC=C(S)C", "CC(=O)CCO");

    var failed: usize = 99;
    try testing.expectError(error.InvalidTransform, Normalizer.initWith(a, &.{
        .{ .name = "fine", .smarts = "[C:1][SH]>>[C:1]O" },
        .{ .name = "two reactants", .smarts = "[C:1].[O:2]>>[C:1][O:2]" },
    }, &failed));
    try testing.expectEqual(@as(usize, 1), failed);
    try testing.expectError(error.InvalidTransform, Normalizer.initWith(a, &.{.{ .name = "not a reaction", .smarts = "CC" }}, null));

    // A transform that undoes another one does not loop: a product that
    // was seen before is not taken again.
    var loop = try Normalizer.initWith(a, &.{
        .{ .name = "there", .smarts = "[C:1][OH]>>[C:1]S" },
        .{ .name = "back", .smarts = "[C:1][SH]>>[C:1]O" },
    }, null);
    defer loop.deinit();
    try expectNormalized(&loop, "CCO", "CCO");
}
