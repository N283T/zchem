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
- `src/forcefield/uff_params.zig` is generated from `defaultParamData` of
  `Code/ForceField/UFF/Params.cpp`: the parameters of the Universal Force
  Field as published by Rappé, Casewit, Colwell, Goddard and Skiff (J. Am.
  Chem. Soc. 1992, 114, 10024-10035), with the GMP electronegativities RDKit
  adds. `src/forcefield/uff.zig` is a port of RDKit's UFF: the atom typing of
  `Code/GraphMol/ForceFieldHelpers/UFF/AtomTyper.cpp`, the set-up of the
  terms in `Builder.cpp`, and the energy expressions and gradients of
  `Code/ForceField/UFF` (bond stretch, angle bend, torsion, inversion, van
  der Waals), including RDKit's own additions to the published field (the
  angle terms of sp2 atoms in three- and four-membered rings, the correction
  that keeps periodic angle terms from closing).
- `src/forcefield/bfgs.zig` is a port of `Code/Numerics/Optimizer/BFGSOpt.h`,
  RDKit's implementation of the BFGS method and line search described in
  Press et al., Numerical Recipes, sections 9.7 and 10.7.
- `src/embed.zig` follows RDKit's distance geometry embedder
  (`Code/DistGeom`, `Code/GraphMol/DistGeomHelpers`): the rules and constants
  of the bounds matrix, triangle smoothing, the error function and the checks
  on tetrahedral and chiral centres. It is written to that recipe, not
  translated; the differences are listed in `docs/rdkit-differences.md`.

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
