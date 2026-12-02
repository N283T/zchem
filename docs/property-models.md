# Property models

Small published models that need only zchem's descriptors and public
parameters. Code: `src/npscore.zig`, `src/property_models.zig`,
`src/bottcher.zig`, extra rules in `src/rules.zig` (`ExtendedRule`);
command line: `src/cli_models.zig`. Test: `scripts/compare_property_models.py`.
No parameter was fitted or tuned here.

| model | citation | inputs | module / command |
| --- | --- | --- | --- |
| NP-likeness score | Ertl, Roggo, Schuffenhauer, J. Chem. Inf. Model. 48 (2008) 68 | Morgan radius-2 environments | `npscore`, `zchem npscore` |
| ESOL logS | Delaney, J. Chem. Inf. Comput. Sci. 44 (2004) 1000 | Crippen logP, MW, rotatable bonds, aromatic proportion | `property_models.esol`, `zchem esol` |
| general solubility equation | Jain, Yalkowsky, J. Pharm. Sci. 90 (2001) 234 | logP, melting point (degC) | `generalSolubility`, `zchem esol --mp-column` |
| CNS MPO | Wager et al., ACS Chem. Neurosci. 1 (2010) 435 | ClogP, ClogD, MW, TPSA, HBD, pKa | `cnsMpo` (library only) |
| BBB score | Gupta et al., J. Med. Chem. 62 (2019) 9824 | aromatic rings, heavy atoms, MW, HBA, HBD, TPSA, pKa | `bbbScore` (library only) |
| LE | Hopkins, Groom, Alex, Drug Discov. Today 9 (2004) 430 | pActivity, heavy atoms | `ligandEfficiency`, `zchem efficiency` |
| LLE (LipE) | Leeson, Springthorpe, Nat. Rev. Drug Discov. 6 (2007) 881 | pActivity, logP | `lipophilicEfficiency` |
| BEI, SEI | Abad-Zapatero, Metz, Drug Discov. Today 10 (2005) 464 | pActivity, MW, TPSA | `bindingEfficiencyIndex`, `surfaceEfficiencyIndex` |
| flatness | Lovering et al., J. Med. Chem. 52 (2009) 6752; Ritchie, Macdonald, Drug Discov. Today 14 (2009) 1011 | Fsp3, aromatic rings | `flatness`, `zchem complexity` |
| Boettcher complexity | Boettcher, J. Chem. Inf. Model. 56 (2016) 462 | structure | `bottcher`, `zchem complexity` |
| Pfizer 3/75 | Hughes et al., Bioorg. Med. Chem. Lett. 18 (2008) 4872 | logP, TPSA | `rules.ExtendedRule`, `zchem rules --all` |
| GSK 4/400 | Gleeson, J. Med. Chem. 51 (2008) 817 | MW, logP | same |
| Jazzy: hydrogen-bond strengths, hydration free energy | Ghiandoni, Caldeweyher, Sci. Rep. 13 (2023) 4143 | a conformer with hydrogens; kallisto's EEQ charges and polarizabilities | `jazzy`, `kallisto`, `zchem jazzy` |

## Sources of the parameters and caveats

- **NP score**: the model is RDKit's `Contrib/NP_Score/publicnp.model.gz`
  (266,104 environments, 1.2 MB as `src/np_scores.bin` written by
  `scripts/gen_np_scores.py`; the scores are the pickle's doubles). It was
  trained on organic molecules; for metals or tiny molecules read
  `confidence` (fraction of fragments the model knows). Agrees with
  `npscorer.py` to 1e-6.
- **ESOL**: coefficients 0.16, -0.63, -0.0062, 0.066, -0.74. Delaney used
  Daylight ClogP; zchem uses Wildman-Crippen logP, as RDKit-based ESOL
  implementations do. The general solubility equation is for a non-ionized
  compound and needs a measured melting point; the melting term is dropped
  below 25 degC.
- **CNS MPO**: T0 limits from Table 1 of the paper (ClogP 3/5, ClogD 2/4, MW
  360/500, TPSA 20/40/90/120, HBD 0.5/3.5, pKa 8/10). zchem has no logD or
  pKa model: the caller supplies ClogD and the most basic pKa. `cnsMpoMol`
  uses Crippen logP for ClogP and N/O hydrogens for HBD.
- **BBB score**: the five functions, ranges and weights (1, 1, 1.5, 2, 0.5)
  are Table 1 of Gupta et al. (J. Med. Chem. 62 (2019) 9824; equations 1
  and 2 give the form: a polynomial divided by its local maximum, 0 outside
  the range). Aromatic rings is a step function, heavy atoms (5 < x <= 45),
  MWHBN = (HBA + HBD)/sqrt(MW) (0.05 < x <= 0.45), TPSA (0 < x <= 120) and
  pKa (3 < x <= 11) are polynomials; the total is the weighted sum, 0 to 6.
  The pKa is an input. Nothing is rounded. The model reproduces the
  spreadsheet calculator of the Supporting Information (cinnarizine, 5.0403)
  and the totals of Table 3 (penfluridol 4.65, tazobactam 1.82, ibandronate
  1.80) to the printed precision. Table 1 puts MWHBN = 0.05 in both of its
  branches; zchem follows the authors' spreadsheet, which gives 0 there.
  The Molcalx notebook (github.com/gkxiao/BBB-score) was only used as a
  cross-check.
- **Ligand efficiency**: LE uses 1.37 = R T ln(10) at 300 K (kcal/mol per
  pActivity unit). The metrics need an activity of one target; they are not
  comparable across assay types.
- **Boettcher complexity**: see below and `docs/other-tools-differences.md`.
  Undefined (empty) for molecules with an atom that has no heavy neighbour
  (methane, ions) or an element outside the main groups.
- **Rules**: Pfizer 3/75 flags logP > 3 together with TPSA < 75 (higher
  risk of in vivo toxicity); GSK 4/400 asks MW <= 400 and logP <= 4. Both
  use Crippen logP where the papers used ClogP, and are population
  guidelines.

Jazzy is the one model here that needs coordinates. It is a port of the
Jazzy and kallisto packages with its own test
(`scripts/compare_jazzy.py`); see "Jazzy and kallisto" in
[other-tools-differences.md](other-tools-differences.md).

## Not implemented

- FQ (fit quality, Reynolds et al. 2008): the scale polynomial could not be
  checked against the paper.
- REOS, Oprea's lead-like window, beyond-rule-of-5 ranges, CNS
  drug-likeness limits and the golden triangle (Johnson et al. 2009): the
  published limits could not be read from a source; they are left out
  rather than reproduced from memory.
- SCScore (neural network) is out of scope.

## Boettcher complexity

C = sum over heavy atoms of d e s log2(V b): d different substituents (here:
symmetry classes among the neighbours), e elements and isotopes among the
atom and its neighbours, s = 2 for a tetrahedral stereocentre (assigned or
possible), V valence electrons of the free atom, b bonds to heavy atoms with
bond order (aromatic atoms in a Kekule structure). Atoms of one symmetry
class count n/2 times a single atom's term (once for a class of one).
`zchem complexity` also writes Bertz CT, SPS, Fsp3, the number of aromatic
rings, the aromatic atom proportion and the stereocentre count.
