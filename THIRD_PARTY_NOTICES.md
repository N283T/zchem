# Third-party notices

## RDKit

zchem derives data and algorithms from [RDKit](https://github.com/rdkit/rdkit):

- `src/element_data.zig` is generated from `Code/GraphMol/atomic_data.cpp`.
- Valence, aromaticity, kekulization and ring perception follow the behaviour
  of the corresponding RDKit routines and were written with reference to their
  source.
- `src/cip.zig` is a port of `Code/GraphMol/CIPLabeler` (Copyright (C) 2020
  Schrödinger, LLC), which is itself a C++ port of
  [Centres](https://github.com/SiMolecule/centres) by John Mayfield. The
  algorithm is described in Hanson et al., J. Chem. Inf. Model. 2018, 58,
  1755-1765.
- The atom-type table of `src/crippen.zig` is `defaultParamData` of
  `Code/GraphMol/Descriptors/Crippen.cpp`; the patterns of
  `src/fingerprint_pattern.zig` and the key definitions of
  `src/fingerprint_maccs.zig` are those of
  `Code/GraphMol/Fingerprints/PatternFingerprints.cpp` and `MACCS.cpp`. The
  fingerprint algorithms, including that of `src/fingerprint_rdkit.zig`,
  reproduce RDKit's.
- `src/reaction.zig` is a port of the reaction SMARTS parser and the
  reaction runner in `Code/GraphMol/ChemReactions` (`DaylightParser.cpp`,
  `Reaction.cpp`, `ReactionUtils.cpp`, `ReactionRunner.cpp`; Copyright (c)
  2007-2023, Novartis Institutes for BioMedical Research Inc. and other
  RDKit contributors, distributed under the same three-clause BSD terms).
- The normalization transforms of `src/standardize.zig` are those of
  `Code/GraphMol/MolStandardize/TransformCatalog/normalizations.in`, and its
  `Normalizer` follows `Code/GraphMol/MolStandardize/Normalize.cpp`
  (Copyright (C) 2018-2021 Susan H. Leung and other RDKit contributors).
  Likewise the acid-base pairs and charge corrections of its `Reionizer`
  (`AcidBaseCatalog/acid_base_pairs.in`, `Charge.cpp`), the salt and solvent
  patterns of its `FragmentRemover` (`FragmentCatalog/fragmentPatterns.in`,
  `Fragment.cpp`) and the patterns of its `MetalDisconnector` (`Metal.cpp`),
  whose procedures it follows, as well as the clean-up and parent functions
  of `MolStandardize.cpp`.
- `src/tautomer.zig` is a port of `Code/GraphMol/MolStandardize/Tautomer.cpp`
  with its transform list (`TautomerCatalog/tautomerTransforms.in`, derived
  from Sitzmann et al., J. Comput. Aided Mol. Des. 2010, 24, 521-551) and
  its scoring terms (Copyright (C) 2018-2021 Susan H. Leung, Greg Landrum
  and other RDKit contributors).

RDKit is distributed under the BSD 3-Clause License:

```
BSD 3-Clause License

Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
