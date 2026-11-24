# Standardization

Compound registries want one form per compound: no counter-ions, neutral
where possible, functional groups written one way, one tautomer. zchem has
RDKit's `rdMolStandardize` operations (`zchem.standardize`), the tautomer
enumerator (`zchem.tautomer`) and, from another tool, protonation states at
a pH (`zchem.protonation`).

The input for the examples is `standardize_salts.smi`:

```console
$ cat standardize_salts.smi
C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-] alanine_salt
CC(=O)[O-].[Na+] sodium_acetate
CC[NH+](CC)CC.[Cl-] triethylamine_hcl
c1ccccc1C(=O)O.O benzoic_acid_hydrate
[13CH3][C@H](N)C(=O)O labelled_alanine
CS(=O)CC[N+](=O)[O-] sulfoxide_nitro
CC(=O)O[Zn]OC(C)=O zinc_acetate
Oc1ccccn1 hydroxypyridine
NCCCCC(=O)O lysine_fragment
```

## Keep the largest fragment

`--largest-fragment` drops counter-ions and solvents. The largest fragment is
the one with the most atoms *counting hydrogens*, as in RDKit, so
`--prefer-organic` is worth knowing: it lets a fragment with carbon beat one
without.

```console
$ zchem standardize --largest-fragment standardize_salts.smi
C[C@H]([NH3+])C([O-])=O alanine_salt
CC([O-])=O sodium_acetate
CC[NH+](CC)CC triethylamine_hcl
O=C(O)c1ccccc1 benzoic_acid_hydrate
[13CH3][C@H](N)C(=O)O labelled_alanine
CS(=O)CC[N+]([O-])=O sulfoxide_nitro
CC(=O)[O][Zn][O]C(C)=O zinc_acetate
Oc1ccccn1 hydroxypyridine
NCCCCC(=O)O lysine_fragment
```

<!-- zig: examples/zig/standardize_parents.zig#largest -->
```zig
var salt = try zchem.parseSmiles(allocator, "C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-]", .{});
defer salt.deinit();

var largest = try zchem.standardize.largestFragment(allocator, &salt, .{});
defer largest.deinit();
```

`--fragments` instead writes every fragment as its own molecule, and
`--remove-fragments` removes salts and solvents by RDKit's pattern list
(the last fragment stays unless `--no-leave-last` is given).

```console
$ zchem standardize --remove-fragments standardize_salts.smi | head -4
C[C@H]([NH3+])C([O-])=O alanine_salt
CC([O-])=O sodium_acetate
CC[NH+](CC)CC triethylamine_hcl
O=C(O)c1ccccc1 benzoic_acid_hydrate
```

Note the zinc acetate line of the first output: its bonds to zinc are read as
written, so the oxygens come back as `[O]`. `--disconnect-metals` (below) or
the clean-up inside `--parent` is what fixes such input.

RDKit equivalent: `rdMolStandardize.LargestFragmentChooser`,
`FragmentRemover`.

## Neutralize charges

```console
$ zchem standardize --uncharge standardize_salts.smi | head -3
C[C@H](N)C([O-])=O.Cl.[Na+] alanine_salt
CC([O-])=O.[Na+] sodium_acetate
CCN(CC)CC.Cl triethylamine_hcl
```

`--uncharge` is RDKit's `Uncharger`: protons are added to anions and removed
from cations where that is possible. Where only some sites change, zchem
picks them by canonical rank so the result does not depend on the atom order;
`--no-canonical-order` chooses by input order as RDKit does.

## Parents

A parent is the form a registry compares. `--parent KIND` runs the clean-up
first and then one of `fragment`, `charge`, `isotope`, `stereo`, `tautomer`
or `super` (all of these):

```console
$ zchem standardize --parent charge standardize_salts.smi
C[C@H](N)C(=O)O alanine_salt
CC(=O)O sodium_acetate
CCN(CC)CC triethylamine_hcl
O=C(O)c1ccccc1 benzoic_acid_hydrate
[13CH3][C@H](N)C(=O)O labelled_alanine
C[S+]([O-])CC[N+]([O-])=O sulfoxide_nitro
CC(=O)O zinc_acetate
Oc1ccccn1 hydroxypyridine
NCCCCC(=O)O lysine_fragment
$ zchem standardize --parent super standardize_salts.smi
CC(N)C(=O)O alanine_salt
CC(=O)O sodium_acetate
CCN(CC)CC triethylamine_hcl
O=C(O)c1ccccc1 benzoic_acid_hydrate
CC(N)C(=O)O labelled_alanine
C[S+]([O-])CC[N+]([O-])=O sulfoxide_nitro
CC(=O)O zinc_acetate
O=c1cccc[nH]1 hydroxypyridine
NCCCCC(=O)O lysine_fragment
```

<!-- zig: examples/zig/standardize_parents.zig#charge_parent -->
```zig
var salt = try zchem.parseSmiles(allocator, "C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-]", .{});
defer salt.deinit();

// The patterns are compiled once; reuse the Uncharger for every molecule.
var uncharger = try zchem.standardize.Uncharger.init(allocator);
defer uncharger.deinit();
var parent = try zchem.standardize.chargeParent(&uncharger, allocator, &salt, .{});
defer parent.deinit();
```

`--skip-standardize` leaves out the clean-up that precedes each parent.
`Standardizer` holds the compiled patterns of everything, so create one and
use it for any number of molecules:

<!-- zig: examples/zig/standardize_parents.zig#super_parent -->
```zig
var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
defer standardizer.deinit();

var mol = try zchem.parseSmiles(allocator, "[13CH3][C@H]([NH3+])C(=O)[O-].[Na+]", .{});
defer mol.deinit();

// fragment, charge, isotope, stereo and tautomer parent in one call;
// `false`: run the clean-up first.
var super = try standardizer.parent(allocator, &mol, .super, false);
defer super.deinit();
```

RDKit equivalent: `rdMolStandardize.ChargeParent`, `FragmentParent`,
`IsotopeParent`, `StereoParent`, `TautomerParent`, `SuperParent`.

## Clean up functional groups and metals

`--cleanup` is RDKit's `Cleanup`: hydrogens removed, metals disconnected,
functional groups normalized, acids reionized, stereo cleaned up. Each step
is also an option of its own: `--disconnect-metals`, `--normalize`,
`--reionize`.

```console
$ echo 'CS(=O)CC[N+](=O)[O-]' | zchem standardize --normalize
C[S+]([O-])CC[N+]([O-])=O
$ echo 'CC(=O)O[Zn]OC(C)=O' | zchem standardize --disconnect-metals
CC([O-])=O.CC([O-])=O.[Zn+2]
$ echo 'CN(=O)=O' | zchem standardize --cleanup
C[N+]([O-])=O
```

<!-- zig: examples/zig/standardize_parents.zig#cleanup -->
```zig
var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
defer standardizer.deinit();

var nitro = try zchem.parseSmiles(allocator, "CN(=O)=O", .{});
defer nitro.deinit();
var cleaned = try standardizer.cleanup(allocator, &nitro);
defer cleaned.deinit();
```

The same pipeline with the individual stages as types: `Normalizer`,
`MetalDisconnector`, `Reionizer`, `FragmentRemover`, `Uncharger`, each with
`init`, `deinit` and a function that returns a new molecule (`normalize`,
`disconnect`, `reionize`, `remove`, `uncharge`) or changes one in place
(`normalizeInPlace`, ...).

RDKit equivalent: `rdMolStandardize.Cleanup`, `Normalizer`,
`MetalDisconnector`, `Reionizer`.

## Remove stereo, isotopes and atom maps

```console
$ zchem standardize --no-stereo --no-isotopes standardize_salts.smi | sed -n 1p
CC([NH3+])C([O-])=O.[Cl-].[Na+] alanine_salt
$ echo '[13CH3][C@H](N)C(=O)O' | zchem standardize --no-stereo --no-isotopes
CC(N)C(=O)O
```

In the library: `standardize.removeStereo`, `removeIsotopes`,
`clearAtomMaps`.

## Tautomers

`zchem tautomers` writes every tautomer as canonical SMILES (sorted), a tab,
and how the enumeration ended: `completed`, `max_tautomers_reached` or
`max_transforms_reached`. `standardize --tautomer` writes the canonical one,
chosen by RDKit's scoring.

```console
$ echo 'CC(=O)C' | zchem tautomers
C=C(C)O CC(C)=O	completed
$ echo 'Oc1ccccn1' | zchem tautomers
O=C1CC=CC=N1 O=c1cccc[nH]1 Oc1ccccn1	completed
$ echo 'Oc1ccccn1' | zchem standardize --tautomer
O=c1cccc[nH]1
```

<!-- zig: examples/zig/standardize_tautomers.zig#enumerate -->
```zig
var enumerator = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
defer enumerator.deinit();

var acetone = try zchem.parseSmiles(allocator, "CC(=O)C", .{});
defer acetone.deinit();

var result = try enumerator.enumerate(allocator, &acetone);
defer result.deinit();
// result.smiles holds the canonical SMILES, in sorted order
```

<!-- zig: examples/zig/standardize_tautomers.zig#canonical -->
```zig
var enumerator = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
defer enumerator.deinit();

var pyridone = try zchem.parseSmiles(allocator, "Oc1ccccn1", .{});
defer pyridone.deinit();

var canonical = try enumerator.canonicalize(allocator, &pyridone);
defer canonical.deinit();
```

The enumeration is bounded (`--max-tautomers`, `--max-transforms`, 1000
each); check the status before trusting a list for a molecule with many
mobile hydrogens. RDKit's enumeration depends on the atom order for some
molecules (it applies one mapping per set of atoms); zchem applies every
mapping and does not. `--unique-matches` gives RDKit's behaviour. See
[docs/rdkit-differences.md](../rdkit-differences.md).

To search regardless of tautomer, see `match --tautomer` in
[substructure search](substructure-search.md).

RDKit equivalent: `rdMolStandardize.TautomerEnumerator` (`Enumerate`,
`Canonicalize`).

## Protonation states at a pH

`zchem protonate` is a port of Dimorphite-DL's site table and method: one
line per protonation state of each molecule within a pH range (default 6.4 to
8.4). `--sites` lists the ionizable sites instead, without a header line:
the input SMILES, the atom (from 0), the group, the pKa mean, standard
deviation, lower and upper end of the range, and the state at the pH range.

```console
$ echo 'NCCCCC(=O)O lys' | zchem protonate
[NH3+]CCCCC([O-])=O lys
$ echo 'NCCCCC(=O)O lys' | zchem protonate --min-ph 2 --max-ph 4
[NH3+]CCCCC([O-])=O lys
[NH3+]CCCCC(=O)O lys
$ echo 'NCCCCC(=O)O lys' | zchem protonate --sites
NCCCCC(=O)O	7	Carboxyl	3.457	1.287	2.170	4.744	deprotonated
NCCCCC(=O)O	0	Alkylamine_primary	10.545	0.128	10.417	10.673	protonated
```

<!-- zig: examples/zig/standardize_tautomers.zig#protonation -->
```zig
var model = try zchem.protonation.Model.init(allocator);
defer model.deinit();

var lysine = try zchem.parseSmiles(allocator, "NCCCCC(=O)O", .{});
defer lysine.deinit();

// The default pH range is 6.4 to 8.4.
var variants = try model.enumerate(allocator, &lysine, .{ .min_ph = 6.4, .max_ph = 8.4 });
defer variants.deinit();
```

Dimorphite-DL is not part of RDKit; see
[docs/other-tools-differences.md](../other-tools-differences.md) for where the
port stands.

## Hashes for registration

`zchem molhash` writes RDKit's `rdMolHash` functions of each molecule as
tab-separated columns after the input SMILES: `--function NAME[,NAME...]`
(RDKit's names such as `HetAtomTautomer`, `Mesomer` or `ExtendedMurcko`;
default all), `--cx` adds the enhanced stereo groups and `--header` names the
columns. `zchem reghash` writes the registration hash of RDKit's
`RegistrationHash`: three SHA1 columns (all layers, stereo-insensitive,
tautomer-insensitive), or the seven layers with `--layers`; `--v2` uses the
second version of the tautomer hash.

```console
$ zchem molhash --function HetAtomTautomer,ExtendedMurcko --header drugs.smi | head -3
smiles	HetAtomTautomer	ExtendedMurcko	name
CC(=O)Oc1ccccc1C(=O)O	C[C]([O])O[C]1[CH][CH][CH][CH][C]1[C]([O])[O]_1_0	*c1ccccc1*	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	CN1[CH][N][C]2[C]1[C]([O])N(C)[C]([O])N2C_0_0	*=c1c2c(ncn2*)n(*)c(=*)n1*	caffeine
$ zchem reghash drugs.smi | head -2 | cut -f1,2
CC(=O)Oc1ccccc1C(=O)O	3cec9246e56d9047bc05940aebb1901f2487c6a4
Cn1cnc2c1c(=O)n(C)c(=O)n2C	9be125c332e1d0e06ad058497f593ba8b51bbde9
$ zchem reghash --layers drugs.smi | awk -F'\t' 'NR == 1 { print NF - 2, "layers" }'
7 layers
```

RDKit equivalent: `rdMolHash.MolHash`, `RegistrationHash.GetMolHash`
(Zig: `zchem.molhash.hash`, `zchem.reghash.getMolLayers`).

## Standardizing a whole file

All of `standardize`'s options read one SMILES per line, copy the name
through, and accept `--threads N` (output identical for any N; see
[parallel processing](parallel-and-performance.md)). A molecule that cannot be
standardized is reported on standard error and written with an empty SMILES.

The cases where zchem and RDKit differ (ties between equal fragments, sites
chosen by atom rank, results RDKit cannot sanitize) are listed under
"Standardization" in
[docs/rdkit-differences.md](../rdkit-differences.md).
