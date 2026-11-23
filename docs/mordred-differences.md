# Differences from mordred

`zchem.mordred` (`src/mordred.zig`, `src/mordred/`) ports the 1,613 2D
descriptors of mordred: `Calculator(descriptors, ignore_3D=True)`, which is
every family except CPSA's surface-area descriptors, GeometricalIndex,
GravitationalIndex, MoRSE, MomentOfInertia and PBF (those need 3D
coordinates; the two CPSA charge ratios RNCG and RPCG are 2D and included).
Names and order are mordred's.

The reference is the maintained fork, mordredcommunity 2.0.7, run with RDKit
2026.09.2, numpy 2.5.5 and networkx 3.7 (`uv run --with mordredcommunity
--with rdkit`). It differs from mordred 1.2 only where 1.2 no longer runs on
current numpy and networkx: `MolecularDistanceEdge` takes the geometric mean
through a sum of logarithms (1.2 multiplies the distances and overflows on
large molecules), `DetourMatrix` uses `networkx.biconnected_components`, and
`np.float` became `float`. zchem follows the fork.

mordred's values depend on the RDKit release under it. Running
mordredcommunity on the same 1,000 CCD molecules with RDKit 2024.09.6 and
2026.09.2 changes `nHBAcc` for 249 of them (RDKit's `CalcNumHBA` changed),
InformationContent for 68 (the Kekulé structure, below), `BertzCT` for 4 and
`Lipinski` for 1. zchem follows 2026.09.2.

`scripts/compare_mordred.py` is the differential test; see CLAUDE.md for how
to run it and what to expect. Measured on the OpenEye SMILES of the CCD:

| run | molecules | descriptors | differing (molecule, descriptor) pairs |
| --- | ---: | ---: | --- |
| random sample, seed 2 | 9,953 | 1,613 | InformationContent 12,757 (771 molecules), ExtendedTopochemicalAtom 38 (11), RingCount 64 (4), Framework 17, AdjacencyMatrix 6 (2), AtomCount 3, BondCount 2, VdwVolumeABC 2; all other 37 families 0 |
| whole file, 37 cheaper families | 49,268 | 713 | Framework 77, RingCount 192 (17), AdjacencyMatrix 58 (23), VdwVolumeABC 12, BondCount 8, AtomCount 6, RotatableBond 2; the other 30 families 0 |

Every one of these falls under one of the sections below: the Kekulé
structure (InformationContent, `ETA_epsilon_4`), ring perception of
macrocycles (cyclodextrins, cyclic peptides), metal complexes, and the
leading eigenvector of long or nearly symmetric chains (`VR*_A`, `VE*_A`).
Among the values that agree, the largest relative difference is below 1e-11
for every family except AdjacencyMatrix (9e-7, the eigenvectors again) and
Autocorrelation (1e-8, centred sums that cancel).

## Missing values

mordred returns a `Missing` or `Error` object (and for some descriptors a
NaN float) where a descriptor is not defined. zchem returns
`Value.missing` with a `Reason` (`multiple_fragments`, `missing_property`,
`division_by_zero`, `not_a_number`, `undefined`), and `zchem mordred` writes
an empty cell. Which descriptors are missing for which molecules follows
mordred; the comparison counts a value missing on one side only as a
mismatch. The reason is zchem's own classification: mordred's distinction
between `Missing` and `Error` is not kept. Infinite values (a zero
denominator mordred does not guard, such as `mZagreb1` of an isolated atom
under some lambdas) are written as `inf`, as mordred has them.

## RDKit functions

Where mordred calls RDKit, zchem uses its own port, each tested against RDKit
separately: Crippen logP and MR, TPSA, Labute ASA and the VSA bins, the
hydrogen-bond and rotatable-bond counts, spiro and bridgehead atoms, Bertz
CT, Gasteiger charges, and RDKit's E-state module (`EState.TypeAtoms`,
`EStateIndices`, `EState_VSA`), which is ported in `src/mordred/estate.zig`
and `src/mordred/moe.zig` because only mordred uses it. Molecules where those
ports differ from RDKit (metal complexes, see
[rdkit-differences.md](rdkit-differences.md)) differ here too.

mordred passes its topological distance matrix to RDKit's `BalabanJ`, which
then differs from RDKit's own `BalabanJ` (that one weights distances by bond
order); zchem reproduces mordred's value, not RDKit's.

`EState.TypeAtoms` lists matches with `GetSubstructMatches(uniquify=False)`,
which stops at 1000 matches per pattern. A molecule with hundreds of atoms of
one aromatic type would lose some atoms from its E-state counts in RDKit;
zchem types every atom. No molecule of the test sets comes near the limit.

## Kekulé structures (InformationContent, ETA)

mordred Kekulizes with `Chem.Kekulize`, and some descriptors see which of the
Kekulé structures RDKit picked:

- `InformationContent` (IC, TIC, SIC, BIC, CIC, MIC, ZMIC of orders 0 to 5)
  classifies atoms by the bond types around them out to the order;
- `ETA_epsilon_4` (and `ETA_dEpsilon_B`, `_C`) keeps the bonds to
  heteroatoms when it saturates the molecule, so a pyridazine-like N=N
  versus N-N changes the hydrogen count.

In RDKit 2026.09.2 `Chem.Kekulize` picks the structure by canonical atom
rank (`canonical=True`, the default); `canonical=False` walks the atoms in
index order. That choice alone changes some InformationContent or ETA value
for 221 of 2,983 sampled CCD molecules, so these values are an artefact of
RDKit's kekulization and can change with the RDKit release mordred runs
with. zchem uses its own Kekulé structure
(`kekulize.zig`), which agrees with RDKit's on most molecules but not on all
fused heteroaromatics: about 8% of CCD molecules differ in some
InformationContent descriptor from order 1 on. Reproducing RDKit's choice
would need RDKit's canonical ranking (`Canon::rankFragmentAtoms`), which
zchem does not have; zchem's own canonical ranks are different.

mordred's neighbourhood tree for InformationContent is not a breadth-first
tree: an atom is marked visited only when the expansion reaches it, so two
atoms of one level bonded to each other (an odd ring) are child of one
another or not depending on which comes first in the bond list. zchem builds
the same tree, so the result depends on the order of each atom's bonds. RDKit
lists ring-closure bonds after all others (ordered by ring-closure digit);
zchem adds them where the closure is written. For two of 2,983 sampled
molecules without aromatic atoms this changes an InformationContent value
from order 4 on. zchem does not reorder bonds to imitate RDKit's SMILES
reader: the descriptor is order-dependent in mordred itself.

## Ring perception and metal complexes

The ring counts (`RingCount`, the ring terms of `VdwVolumeABC` and
`ETA_eta_BR`) count zchem's relevant cycles where mordred counts RDKit's
symmetrized SSSR. The two differ for macrocycles with many equally small
rings (cyclodextrins, cyclic peptides; see "Ring counts" in
rdkit-differences.md). For metal complexes, which bonds become dative
differs between the toolkits, which changes ring membership, bond counts
(`nBondsS`, `nBondsKS`), `fMF`, `nSpiro`, `nBridgehead`, `nRot` and the
ETA composite indices of a few clusters.

## Numerical precision

Eigenvalues come from zchem's own symmetric solver (Householder
tridiagonalization and implicit QL, `src/mordred/eigen.zig`) where mordred
uses LAPACK through numpy. On 10,000 CCD molecules the matrix descriptors
agree to 1e-12 relative or better. The exception is `VR1` to `VR3` (and occasionally `VR*` of other matrices) for
long chains: they sum `(v_i v_j)^-1/2` over bonds, where `v` is the leading
eigenvector, whose entries at the far end of a chain fall below 1e-12 of the
largest. Neither solver resolves such entries to more than a few digits,
and the sum is dominated by them; mordred's value for these molecules
(`VR1_A` of 1e16 to 1e25) is itself a numerical accident. Similarly, a
molecule of two nearly identical halves joined by a long chain has two
leading eigenvalues a hair apart, and the eigenvector (`VE1_A` to `VE3_A`)
is whichever mixture of the two the solver returns. The comparison reports
both kinds as mismatches.

## Detour matrix

mordred stops the longest-path search of `DetourMatrix` after 60 seconds of
wall-clock time and returns `Timeout`. zchem uses a fixed budget of 2e8
search steps per molecule instead (well over a minute of mordred's work), so
the two cut off at different places; in the CCD sample only one metal
cluster reaches either limit.

## mordred behaviour kept on purpose

These look like slips in mordred but are what it computes, so zchem does the
same:

- `LogEE` adds `exp(-a)` inside the logarithm, i.e. it is
  `log(1 + sum(exp(lambda)))`, not the Estrada index `log(sum(exp(lambda)))`.
- `VSA_EState` (RDKit's) bins atoms by surface area and adds up their E-state
  indices, the reverse of `EState_VSA`.
- `MoeType` registers bins 1 to k_max - 1 only (`PEOE_VSA1` to `13`, not
  `14`, and so on).
- The `s` (intrinsic state) property is marked `require_connected` in
  mordred but the flag is never read; zchem computes it for fragments too,
  as mordred does.
- `ETA_epsilon_5` takes the first neighbour of every hydrogen, so a bare
  hydrogen ion makes it fail.

## Not reproduced

- mordred's per-descriptor `Error` objects carry Python exception text;
  zchem keeps a short reason.
- RDKit's 1000-match cap in `EState.TypeAtoms` (above).
- RDKit's bond order around ring closures in InformationContent (above).
- The 60-second timeout of `DetourMatrix`, replaced by a step budget.
- The 3D families and the 3D CPSA descriptors are not implemented.
