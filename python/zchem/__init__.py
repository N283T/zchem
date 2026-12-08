"""zchem: cheminformatics toolkit in Zig, from Python.

    >>> import zchem
    >>> mol = zchem.Mol.from_smiles("OC(=O)c1ccccc1OC(C)=O")
    >>> mol.to_smiles()
    'CC(=O)Oc1ccccc1C(=O)O'
    >>> mol.has_substruct_match(zchem.Query.from_smarts("C(=O)[OH]"))
    True

A `Mol` or `Query` must not be used from two threads at the same time;
different objects can be.
"""

from __future__ import annotations

import ctypes
import operator
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from enum import IntEnum, IntFlag

from ._lib import Atom as _CAtom
from ._lib import Bond as _CBond
from ._lib import ZchemError, last_error, lib, take_string

__all__ = [
    "Atom",
    "Bond",
    "BondOrder",
    "ChemicalFeature",
    "Descriptor",
    "DescriptorVector",
    "Featurizer",
    "FilterSet",
    "Fingerprint",
    "FingerprintType",
    "LatticeVolume",
    "McsResult",
    "Mol",
    "MolHash",
    "ProtonationStates",
    "Query",
    "RGroupDecomposition",
    "RGroupRow",
    "RascalResult",
    "Reaction",
    "ReadWarning",
    "RegHashScheme",
    "ResonanceStructures",
    "ScaffoldLevel",
    "ScaffoldNetwork",
    "SubstructLibrary",
    "SurfaceArea",
    "ZchemError",
    "__version__",
    "butina_cluster",
    "cluster_distances",
    "conformer_rmsd_matrix",
    "conformer_tfd_matrix",
    "deepsmiles_to_smiles",
    "descriptors3d_names",
    "enumerate_molecules",
    "extract_template",
    "find_mcs",
    "inchi_available",
    "inchi_key",
    "inchi_version",
    "max_min_pick",
    "molzip",
    "mordred_names",
    "rascal_cluster",
    "read_cdxml",
    "read_mrv",
    "read_sdf",
    "retro_run",
    "rgroup_decompose",
    "scaffold_network",
    "smiles_to_deepsmiles",
    "split",
    "usr_score",
    "write_sdf",
]

__version__: str = lib.zchem_version().decode()


_MCS_ATOMS = {"elements": 0, "any": 1, "isotopes": 2}
_MCS_BONDS = {"order": 0, "order_exact": 4, "any": 8}


@dataclass(frozen=True)
class McsResult:
    """A maximum common substructure: `smarts` is empty when nothing is shared."""

    smarts: str
    num_atoms: int
    num_bonds: int
    canceled: bool

    @property
    def query(self) -> Query | None:
        """The substructure as a pattern, to find it in the molecules."""
        return Query.from_smarts(self.smarts) if self.smarts else None


def find_mcs(
    mols: Iterable[Mol],
    *,
    atom_compare: str = "elements",
    bond_compare: str = "order",
    ring_matches_ring_only: bool = False,
    complete_rings_only: bool = False,
    maximize_bonds: bool = True,
    threshold: float = 1.0,
    max_steps: int | None = None,
) -> McsResult:
    """The maximum common substructure of two or more molecules, what
    RDKit's `rdFMCS.FindMCS` answers. `atom_compare` is `elements`, `any` or
    `isotopes`; `bond_compare` is `order` (aromatic counts as single),
    `order_exact` or `any`. `threshold` is the fraction of the molecules that
    must contain it. `max_steps` cuts the search short; the result is then
    marked `canceled` and may not be the largest."""
    if atom_compare not in _MCS_ATOMS or bond_compare not in _MCS_BONDS:
        raise ValueError(f"unknown comparison {atom_compare!r} / {bond_compare!r}")
    flags = _MCS_ATOMS[atom_compare] | _MCS_BONDS[bond_compare]
    flags |= (0x10 if ring_matches_ring_only else 0) | (0x20 if complete_rings_only else 0)
    flags |= 0 if maximize_bonds else 0x40
    kept = list(mols)
    handles = (ctypes.c_void_p * len(kept))(*(m._handle for m in kept))
    atoms, bonds, canceled = ctypes.c_uint32(), ctypes.c_uint32(), ctypes.c_int()
    text = lib.zchem_find_mcs(
        handles,
        len(kept),
        flags,
        threshold,
        _unsigned(max_steps or 0, "max_steps", 64),
        ctypes.byref(atoms),
        ctypes.byref(bonds),
        ctypes.byref(canceled),
    )
    if not text:
        raise ZchemError(last_error())
    return McsResult(take_string(text), atoms.value, bonds.value, bool(canceled.value))


def mordred_names() -> list[str]:
    """Names of mordred's 2D descriptors, in mordred's order."""
    return [lib.zchem_mordred_name(i).decode() for i in range(lib.zchem_mordred_count())]


_PARENTS = ("fragment", "charge", "isotope", "stereo", "tautomer", "super")

_FORMAT_MOLFILE, _FORMAT_MRV, _FORMAT_PDB, _FORMAT_XYZ, _FORMAT_MOL2 = range(5)
_MMFF_VARIANTS = {"mmff94": 0, "mmff94s": 1}


class FilterSet(IntFlag):
    """RDKit's FilterCatalog sets; combine with `|` (`PAINS`, `CHEMBL` and `ALL` are groups)."""

    PAINS_A = 1 << 0
    PAINS_B = 1 << 1
    PAINS_C = 1 << 2
    BRENK = 1 << 3
    NIH = 1 << 4
    ZINC = 1 << 5
    CHEMBL_GLAXO = 1 << 6
    CHEMBL_DUNDEE = 1 << 7
    CHEMBL_BMS = 1 << 8
    CHEMBL_SURECHEMBL = 1 << 9
    CHEMBL_MLSMR = 1 << 10
    CHEMBL_INPHARMATICA = 1 << 11
    CHEMBL_LINT = 1 << 12
    PAINS = 0x7
    CHEMBL = 0x1FC0
    ALL = 0x1FFF


class MolHash(IntEnum):
    """RDKit's `rdMolHash.HashFunction`, for `Mol.mol_hash`."""

    ANONYMOUS_GRAPH = 0
    ELEMENT_GRAPH = 1
    CANONICAL_SMILES = 2
    MURCKO_SCAFFOLD = 3
    EXTENDED_MURCKO = 4
    MOL_FORMULA = 5
    ATOM_BOND_COUNTS = 6
    DEGREE_VECTOR = 7
    MESOMER = 8
    HET_ATOM_TAUTOMER = 9
    HET_ATOM_PROTOMER = 10
    REDOX_PAIR = 11
    REGIOISOMER = 12
    NET_CHARGE = 13
    SMALL_WORLD_INDEX_BR = 14
    SMALL_WORLD_INDEX_BRL = 15
    ARTHOR_SUBSTRUCTURE_ORDER = 16
    HET_ATOM_TAUTOMER_V2 = 17
    HET_ATOM_PROTOMER_V2 = 18


@dataclass(frozen=True)
class RascalResult:
    """What `Mol.rascal_mces` finds: `smarts` is empty when the molecules are
    less similar than the threshold or share nothing."""

    smarts: str
    similarity: float
    """Johnson similarity of the two molecules over the common part."""
    num_bonds: int
    num_atoms: int
    timed_out: bool

    @property
    def query(self) -> Query | None:
        """The common part as a pattern; None when it has several fragments or is empty."""
        return Query.from_smarts(self.smarts) if self.smarts and "." not in self.smarts else None


@dataclass(frozen=True)
class ScaffoldLevel:
    """One level of a scaffold tree."""

    smiles: str
    num_rings: int
    rule: str
    """The rule that chose it, by ScaffoldGraph's name; `none` for the first."""


@dataclass(frozen=True)
class ScaffoldNetwork:
    """What `scaffold_network` builds (RDKit's `ScaffoldNetwork`)."""

    nodes: list[str]
    counts: list[int]
    """How often each node was reached."""
    mol_counts: list[int]
    """From how many molecules each node was reached."""
    edges: list[tuple[int, int, str]]
    """(from, to, type): Fragment, Generic, GenericBond, RemoveAttachment or Initialize."""


class DescriptorVector(IntEnum):
    """RDKit's descriptor vectors, for `Mol.descriptor_vector`."""

    AUTOCORR2D = 0
    AUTOCORR3D = 1
    RDF = 2
    MORSE = 3
    WHIM = 4
    GETAWAY = 5


@dataclass(frozen=True)
class SurfaceArea:
    """What `Mol.sasa` finds, in square Angstrom."""

    total: float
    polar: float
    apolar: float
    atoms: list[float]
    """The area of each atom."""


@dataclass(frozen=True)
class LatticeVolume:
    """What `Mol.dclv` finds (RDKit's `DoubleCubicLatticeVolume`)."""

    surface_area: float
    volume: float
    vdw_volume: float
    compactness: float
    packing_density: float
    polar_surface_area: float
    polar_volume: float


def descriptors3d_names() -> list[str]:
    """Names of RDKit's 3D descriptors, in the order of `Mol.descriptors3d`."""
    return [lib.zchem_descriptors3d_name(i).decode() for i in range(lib.zchem_descriptors3d_count())]


def usr_score(a: Sequence[float], b: Sequence[float], *, weights: Sequence[float] | None = None) -> float:
    """RDKit's `GetUSRScore` of two USR or USRCAT descriptors: 1 for equal
    descriptors, towards 0 for different ones. `weights` has one entry per
    block of 12 values."""
    if len(a) != len(b):
        raise ValueError("USR descriptors need the same length, a multiple of 12")
    n = len(a)
    array = ctypes.c_double * n
    w = None
    if weights is not None:
        if len(weights) != n // 12:
            raise ValueError("one weight per block of 12 values")
        w = (ctypes.c_double * len(weights))(*weights)
    out = ctypes.c_double()
    _check(lib.zchem_usr_score(array(*a), array(*b), n, w, ctypes.byref(out)))
    return out.value


class RegHashScheme(IntEnum):
    """Which layers go into RDKit's registration hash (`Mol.registration_hash`)."""

    ALL_LAYERS = 0
    STEREO_INSENSITIVE_LAYERS = 1
    TAUTOMER_INSENSITIVE_LAYERS = 2


@dataclass(frozen=True)
class ProtonationStates:
    """What `Mol.protonation_states` finds: canonical SMILES in enumeration order."""

    smiles: list[str]
    #: More states were possible than `max_variants`; the most probable were kept.
    truncated: bool
    #: The molecule could not be neutralized and `smiles` holds it as it was.
    fallback: bool


@dataclass(frozen=True)
class RGroupRow:
    """One molecule of an R-group decomposition."""

    #: Position of the molecule in the input.
    index: int
    #: The core as found in the molecule, with `[*:n]` where R groups attach.
    core: str
    #: SMILES of the R groups by label (`"R1"`); labels the molecule has no group at are absent.
    groups: dict[str, str]


@dataclass(frozen=True)
class RGroupDecomposition:
    """The result of `rgroup_decompose`."""

    #: The R labels of the table, `"R1"`, `"R2"`, ...
    labels: list[str]
    rows: list[RGroupRow]
    #: Positions of the molecules the core does not match.
    unmatched: list[int]


class BondOrder(IntEnum):
    ZERO = 0
    SINGLE = 1
    DOUBLE = 2
    TRIPLE = 3
    QUADRUPLE = 4
    AROMATIC = 5
    DATIVE = 6


class Descriptor(IntEnum):
    MOL_WEIGHT = 0
    EXACT_MASS = 1
    CRIPPEN_LOGP = 2
    CRIPPEN_MR = 3
    TPSA = 4
    HBOND_ACCEPTORS = 5
    HBOND_DONORS = 6
    HEAVY_ATOMS = 7
    HETEROATOMS = 8
    ROTATABLE_BONDS = 9
    RINGS = 10
    AROMATIC_RINGS = 11
    FRACTION_CSP3 = 12
    FORMAL_CHARGE = 13
    STEREOCENTERS = 14
    UNSPECIFIED_STEREOCENTERS = 15
    QED = 16
    LABUTE_ASA = 17
    BALABAN_J = 18
    BERTZ_CT = 19
    HALL_KIER_ALPHA = 20
    KAPPA1 = 21
    KAPPA2 = 22
    KAPPA3 = 23
    SPIRO_ATOMS = 24
    BRIDGEHEAD_ATOMS = 25
    AMIDE_BONDS = 26


_WHOLE_NUMBERS = frozenset(Descriptor) - {
    Descriptor.MOL_WEIGHT,
    Descriptor.EXACT_MASS,
    Descriptor.CRIPPEN_LOGP,
    Descriptor.CRIPPEN_MR,
    Descriptor.TPSA,
    Descriptor.FRACTION_CSP3,
    Descriptor.QED,
    Descriptor.LABUTE_ASA,
    Descriptor.BALABAN_J,
    Descriptor.BERTZ_CT,
    Descriptor.HALL_KIER_ALPHA,
    Descriptor.KAPPA1,
    Descriptor.KAPPA2,
    Descriptor.KAPPA3,
}


class FingerprintType(IntEnum):
    MORGAN = 0
    RDKIT = 1
    PATTERN = 2
    MACCS = 3
    ATOM_PAIR = 4
    TORSION = 5
    FEATURE_MORGAN = 6


class ReadWarning(IntFlag):
    """What lenient reading (`lenient=True`) accepted that strict reading
    refuses; empty after a strict reading."""

    OVER_VALENCE = 1
    """More bonds than the element allows; kept, without hydrogens."""
    NOT_KEKULIZED = 2
    """In an aromatic system without a Kekule structure; left aromatic."""
    AROMATIC_OUTSIDE_RING = 4
    """Written aromatic where it can be in no aromatic system; read as aliphatic."""


_READ_LENIENT = 2
_READ_RDKIT_SMILES = 4


@dataclass(frozen=True)
class Atom:
    index: int
    atomic_num: int
    formal_charge: int
    isotope: int
    hydrogens: int
    radical_electrons: int
    is_aromatic: bool
    degree: int
    atom_map: int
    warnings: ReadWarning


@dataclass(frozen=True)
class Bond:
    index: int
    begin: int
    end: int
    order: BondOrder
    is_aromatic: bool


@dataclass(frozen=True)
class Fingerprint:
    """A bit vector of `n_bits` bits: bit i is bit i % 8 of byte i // 8.

    `data` holds (n_bits + 7) // 8 bytes. When `n_bits` is not a multiple of
    8 (a Morgan fingerprint of 7 bits, the 167 MACCS keys) the last byte has
    padding bits, which are not part of the fingerprint: `len`, indexing,
    iteration and `on_bits` stop at `n_bits`, and a padding bit that is set
    is refused. `n_bits` left out means eight per byte.

    Two fingerprints are comparable only when they have the same number of
    bits: `tanimoto`, `dice`, `is_subset_of`, `max_min_pick` and
    `butina_cluster` raise `ValueError` otherwise, also when the two take
    the same number of bytes."""

    data: bytes
    n_bits: int = -1

    def __post_init__(self) -> None:
        n_bits = len(self.data) * 8 if self.n_bits == -1 else self.n_bits
        if isinstance(n_bits, bool) or not isinstance(n_bits, int) or n_bits < 0:
            raise ValueError(f"n_bits must be a non-negative integer, not {self.n_bits!r}")
        if (n_bits + 7) // 8 != len(self.data):
            raise ValueError(f"{n_bits} bits take {(n_bits + 7) // 8} bytes, not {len(self.data)}")
        if n_bits % 8 and self.data[-1] >> (n_bits % 8):
            raise ValueError(f"bits past the {n_bits} of the fingerprint are set")
        object.__setattr__(self, "data", bytes(self.data))
        object.__setattr__(self, "n_bits", n_bits)

    def __len__(self) -> int:
        return self.n_bits

    def __getitem__(self, bit: int) -> bool:
        """Bit `bit`; a negative index counts from the end, as for a list."""
        index = operator.index(bit)
        if index < 0:
            index += self.n_bits
        if not 0 <= index < self.n_bits:
            raise IndexError(f"bit {bit} out of range for a fingerprint of {self.n_bits} bits")
        return bool(self.data[index // 8] >> (index % 8) & 1)

    def __iter__(self) -> Iterator[bool]:
        return (bool(self.data[i // 8] >> (i % 8) & 1) for i in range(self.n_bits))

    def popcount(self) -> int:
        return int.from_bytes(self.data, "little").bit_count()

    def on_bits(self) -> list[int]:
        return [i for i, bit in enumerate(self) if bit]

    def hex(self) -> str:
        """Hexadecimal in FPS byte order. The number of bits is not part of
        it: `Fingerprint(bytes.fromhex(text), n_bits)` reads it back."""
        return self.data.hex()

    def _checked(self, other: Fingerprint) -> bytes:
        if other.n_bits != self.n_bits:
            raise ValueError(f"fingerprints have different sizes ({self.n_bits} and {other.n_bits} bits)")
        return other.data

    def tanimoto(self, other: Fingerprint) -> float:
        return lib.zchem_tanimoto(self.data, self._checked(other), len(self.data))

    def dice(self, other: Fingerprint) -> float:
        return lib.zchem_dice(self.data, self._checked(other), len(self.data))

    def is_subset_of(self, other: Fingerprint) -> bool:
        """Every bit set here is set in `other`: the substructure screening test."""
        return bool(lib.zchem_bits_subset(self.data, self._checked(other), len(self.data)))


def _lines(text: str) -> list[str]:
    return text.split("\n") if text else []


def _mmff_variant(name: str) -> int:
    try:
        return _MMFF_VARIANTS[name.lower()]
    except KeyError:
        raise ValueError(f"unknown MMFF variant {name!r}; one of {', '.join(_MMFF_VARIANTS)}") from None


def _unsigned(value: int, name: str, bits: int = 32) -> int:
    """`value` for an unsigned C parameter: ctypes would wrap a negative or too
    large number silently."""
    if not 0 <= value < 1 << bits:
        raise ValueError(f"{name} must be between 0 and {(1 << bits) - 1}, not {value}")
    return value


def _c_text(text: str, name: str) -> bytes:
    """`text` for a C string parameter that has no length: the C side would
    read it up to a NUL and drop the rest silently."""
    if "\x00" in text:
        raise ValueError(f"{name} cannot contain a NUL")
    return text.encode()


def _check(status: int) -> None:
    if status < 0:
        raise ZchemError(last_error())


def _take_mols(handles: ctypes._Pointer[ctypes.c_void_p], count: int) -> list[Mol]:
    """The molecules of an array of handles the library made (and frees the array)."""
    _check(count)
    if count == 0:
        return []
    try:
        return [Mol(handles[i]) for i in range(count)]
    finally:
        lib.zchem_free(ctypes.cast(handles, ctypes.c_void_p))


def _restore(data: bytes, name: str, props: dict[str, str]) -> Mol:
    """Unpickles a molecule with its name and data fields."""
    mol = Mol.from_bytes(data)
    if name:
        mol.name = name
    if props:
        mol.props = props
    return mol


def _text_flags(rings: bool, branches: bool) -> int:
    return (0 if rings else 1) | (0 if branches else 2)


def inchi_available() -> bool:
    """Whether this build of the library has InChI (`zig build -Dinchi=PATH`)."""
    return bool(lib.zchem_inchi_available())


def inchi_version() -> str:
    """The version of the InChI library; raises `ZchemError` without InChI."""
    return take_string(lib.zchem_inchi_library_version())


def inchi_key(inchi: str) -> str:
    """The InChIKey of an InChI string; raises `ZchemError` without InChI."""
    data = inchi.encode()
    return take_string(lib.zchem_inchi_to_key(data, len(data)))


def smiles_to_deepsmiles(smiles: str, *, rings: bool = True, branches: bool = True) -> str:
    """DeepSMILES of a SMILES string (text level: it is not read as a molecule).
    `rings` and `branches` select the two changes of the format."""
    data = smiles.encode()
    return take_string(lib.zchem_smiles_to_deepsmiles(data, len(data), _text_flags(rings, branches)))


def deepsmiles_to_smiles(deepsmiles: str, *, rings: bool = True, branches: bool = True) -> str:
    """The SMILES of a DeepSMILES string (text level)."""
    data = deepsmiles.encode()
    return take_string(lib.zchem_deepsmiles_to_smiles(data, len(data), _text_flags(rings, branches)))


class Mol:
    """A molecule after perception (valences, aromaticity, stereo)."""

    __slots__ = ("_handle",)

    def __init__(self, handle: int | None) -> None:
        if not handle:
            raise ZchemError(last_error())
        self._handle = handle

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            lib.zchem_mol_free(handle)
            self._handle = None

    @classmethod
    def from_smiles(cls, smiles: str, *, rdkit_dialect: bool = False, lenient: bool = False) -> Mol:
        """Reads SMILES. `rdkit_dialect` reads lone-pair stereocentres with a
        ring-closure digit the way RDKit writes them. `lenient` keeps what
        the valence and aromaticity checks reject, as written, and marks
        the atoms (`warnings`); syntax errors still raise."""
        text = smiles.encode()
        flags = (_READ_RDKIT_SMILES if rdkit_dialect else 0) | (_READ_LENIENT if lenient else 0)
        return cls(lib.zchem_mol_from_smiles_flags(text, len(text), flags))

    @classmethod
    def from_molblock(cls, block: str, *, lenient: bool = False) -> Mol:
        """Reads an MDL Molfile; `lenient` as for `from_smiles`."""
        text = block.encode()
        return cls(lib.zchem_mol_from_molblock_flags(text, len(text), _READ_LENIENT if lenient else 0))

    @classmethod
    def from_ccd(cls, cif: str, *, lenient: bool = False) -> Mol:
        """A component of the wwPDB Chemical Component Dictionary from the
        text of one data block (atoms, bonds and coordinates, as `zchem ccd`
        builds it); `lenient` as for `from_smiles`."""
        text = cif.encode()
        return cls(lib.zchem_mol_from_ccd(text, len(text), _READ_LENIENT if lenient else 0))

    @property
    def warnings(self) -> ReadWarning:
        """What lenient reading accepted anywhere in the molecule."""
        return ReadWarning(lib.zchem_mol_warnings(self._handle))

    @classmethod
    def from_bytes(cls, data: bytes) -> Mol:
        """Reads `to_bytes` output. Not for untrusted input."""
        return cls(lib.zchem_mol_from_bytes(data, len(data)))

    @classmethod
    def from_inchi(cls, inchi: str) -> Mol:
        """The molecule an InChI string describes (as RDKit's `MolFromInchi`);
        raises `ZchemError` without InChI (see `inchi_available`)."""
        data = inchi.encode()
        return cls(lib.zchem_mol_from_inchi(data, len(data)))

    @classmethod
    def from_selfies(cls, selfies: str) -> Mol:
        """The molecule a SELFIES string describes."""
        data = selfies.encode()
        return cls(lib.zchem_mol_from_selfies(data, len(data)))

    @classmethod
    def from_deepsmiles(cls, deepsmiles: str, *, rings: bool = True, branches: bool = True) -> Mol:
        """The molecule a DeepSMILES string describes."""
        return cls.from_smiles(deepsmiles_to_smiles(deepsmiles, rings=rings, branches=branches))

    @classmethod
    def _from_text(cls, text: str, kind: int) -> Mol:
        data = text.encode()
        return cls(lib.zchem_mol_from_text(data, len(data), kind))

    @classmethod
    def from_mrv(cls, text: str) -> Mol:
        """Reads the first molecule of a Marvin document."""
        return cls._from_text(text, _FORMAT_MRV)

    @classmethod
    def from_pdb(cls, text: str) -> Mol:
        """Reads the atoms of a PDB file up to the first END or ENDMDL; bonds
        from CONECT records, else from distances."""
        return cls._from_text(text, _FORMAT_PDB)

    @classmethod
    def from_xyz(cls, text: str) -> Mol:
        """Reads the first frame of an XYZ file; bonds, orders and stereo come
        from the geometry (net charge 0)."""
        return cls._from_text(text, _FORMAT_XYZ)

    @classmethod
    def from_mol2(cls, text: str) -> Mol:
        """Reads the first record of a Tripos Mol2 file."""
        return cls._from_text(text, _FORMAT_MOL2)

    def _to_text(self, kind: int) -> str:
        return take_string(lib.zchem_mol_to_text(self._handle, kind))

    def to_mrv(self) -> str:
        """A Marvin document; a molecule without coordinates is drawn in 2D."""
        return self._to_text(_FORMAT_MRV)

    def to_pdb(self) -> str:
        """A PDB file; needs coordinates, and hydrogens that are atoms (see `embed`)."""
        return self._to_text(_FORMAT_PDB)

    def to_xyz(self) -> str:
        """An XYZ frame; needs coordinates, and hydrogens that are atoms (see `embed`)."""
        return self._to_text(_FORMAT_XYZ)

    def to_mol2(self) -> str:
        """A Tripos Mol2 record; a molecule without coordinates is drawn in 2D."""
        return self._to_text(_FORMAT_MOL2)

    def copy(self) -> Mol:
        return Mol(lib.zchem_mol_clone(self._handle))

    def to_smiles(
        self, *, canonical: bool = True, isomeric: bool = True, cx: bool = False, coords: bool = False
    ) -> str:
        """SMILES. `cx` appends a CXSMILES block with the enhanced stereo groups,
        `coords` one that also has radicals and the molecule's coordinates;
        `from_smiles` reads both back."""
        flags = (0 if canonical else 1) | (0 if isomeric else 2) | (4 if cx else 0) | (8 if coords else 0)
        return take_string(lib.zchem_mol_to_smiles(self._handle, flags))

    def to_molblock(self, *, v3000: bool = False, generate_coords: bool = True) -> str:
        flags = (1 if v3000 else 0) | (0 if generate_coords else 2)
        return take_string(lib.zchem_mol_to_molblock(self._handle, flags))

    def to_svg(self, *, highlight: Iterable[int] = ()) -> str:
        """A drawing of the molecule as an SVG element. `highlight` marks atoms
        (a row of `substruct_matches`, say) and the bonds between them."""
        atoms = list(highlight)
        array = (ctypes.c_uint32 * len(atoms))(*atoms)
        return take_string(lib.zchem_mol_to_svg(self._handle, array, len(atoms)))

    def _repr_svg_(self) -> str:
        """Lets Jupyter show the molecule as its drawing."""
        return self.to_svg()

    def to_bytes(self) -> bytes:
        size = ctypes.c_size_t()
        pointer = lib.zchem_mol_to_bytes(self._handle, ctypes.byref(size))
        if not pointer:
            raise ZchemError(last_error())
        try:
            return ctypes.string_at(pointer, size.value)
        finally:
            lib.zchem_free(pointer)

    def __reduce__(self) -> tuple[object, tuple[bytes, str, dict[str, str]]]:
        return (_restore, (self.to_bytes(), self.name, self.props))

    @property
    def name(self) -> str:
        """The molecule's name: the first line of an SD file record. Empty when it has none."""
        return (lib.zchem_mol_name(self._handle) or b"").decode("utf-8")

    @name.setter
    def name(self, value: str) -> None:
        data = value.encode()
        _check(lib.zchem_mol_set_name(self._handle, data, len(data)))

    @property
    def props(self) -> dict[str, str]:
        """The data fields of an SD file record, in order (a copy: assign to
        change them, or use `set_prop`). A field name repeated in a file keeps
        its last value. `write_sdf` writes them."""
        handle = self._handle
        count = lib.zchem_mol_num_props(handle)
        return {
            lib.zchem_mol_prop_name(handle, i).decode("utf-8"): lib.zchem_mol_prop_value(handle, i).decode("utf-8")
            for i in range(count)
        }

    @props.setter
    def props(self, values: Mapping[str, str]) -> None:
        previous = self.props
        lib.zchem_mol_clear_props(self._handle)
        try:
            for key, value in values.items():
                self.set_prop(key, value)
        except Exception:
            lib.zchem_mol_clear_props(self._handle)
            for key, value in previous.items():
                self.set_prop(key, value)
            raise

    def set_prop(self, key: str, value: str) -> None:
        """Sets the data field `key`, replacing its value or adding it after the others.
        A name and a field name cannot hold a line break, a field name not '>' either."""
        k, v = key.encode(), str(value).encode()
        _check(lib.zchem_mol_set_prop(self._handle, k, len(k), v, len(v)))

    def to_inchi(self, options: str = "") -> str:
        """The InChI. `options` are the library's, separated by blanks
        (`"-FixedH -RecMet"`); none gives the standard InChI. Raises `ZchemError`
        without InChI (see `inchi_available`)."""
        return take_string(lib.zchem_mol_to_inchi(self._handle, _c_text(options, "options") if options else None))

    def to_inchikey(self, options: str = "") -> str:
        """The InChIKey (27 characters); see `to_inchi`."""
        return take_string(lib.zchem_mol_to_inchikey(self._handle, _c_text(options, "options") if options else None))

    def to_selfies(self) -> str:
        """SELFIES (selfies 2.2.0) of the canonical Kekule SMILES."""
        return take_string(lib.zchem_mol_to_selfies(self._handle))

    def to_deepsmiles(self, *, rings: bool = True, branches: bool = True) -> str:
        """DeepSMILES of the canonical SMILES."""
        return smiles_to_deepsmiles(self.to_smiles(), rings=rings, branches=branches)

    def mol_hash(self, function: MolHash = MolHash.CANONICAL_SMILES, *, cx_stereo_groups: bool = False) -> str:
        """One of RDKit's molecular hashes (`rdMolHash.MolHash`) as the string RDKit
        writes. `cx_stereo_groups` appends the enhanced stereo groups to the
        hashes that are SMILES."""
        flags = 1 if cx_stereo_groups else 0
        return take_string(lib.zchem_mol_molhash(self._handle, int(function), flags))

    def registration_hash(
        self,
        scheme: RegHashScheme = RegHashScheme.ALL_LAYERS,
        *,
        escape: str = "",
        tautomer_v2: bool = False,
    ) -> str:
        """RDKit's registration hash: 40 hexadecimal digits of the SHA1 of the layers
        of `scheme`. `escape` is free text for the escape layer (no line breaks);
        `tautomer_v2` uses the second version of the tautomer hash."""
        data = _c_text(escape, "escape") if escape else None
        return take_string(lib.zchem_mol_reghash(self._handle, int(scheme), 1 if tautomer_v2 else 0, data))

    def registration_layers(self, *, escape: str = "", tautomer_v2: bool = False) -> dict[str, str]:
        """The layers the registration hash is made of: `canonical_smiles`, `escape`,
        `formula`, `no_stereo_smiles`, `no_stereo_tautomer_hash`, `sgroup_data`
        and `tautomer_hash`."""
        data = _c_text(escape, "escape") if escape else None
        text = take_string(lib.zchem_mol_reghash_layers(self._handle, 1 if tautomer_v2 else 0, data))
        return {name: value for name, value in (line.split("\t", 1) for line in _lines(text))}

    def stereoisomers(
        self, *, only_unassigned: bool = True, unique: bool = True, max_isomers: int | None = 1024
    ) -> list[Mol]:
        """The stereoisomers (RDKit's `EnumerateStereoisomers`), sorted by canonical
        SMILES. With `only_unassigned` the marks the molecule has stay (except those
        of OR and AND groups); without it every stereo element is enumerated.
        `unique` drops isomers whose SMILES was already produced; `max_isomers=None`
        sets no limit (more than 62 elements need one)."""
        flags = (0 if only_unassigned else 1) | (0 if unique else 2)
        handles = ctypes.POINTER(ctypes.c_void_p)()
        limit = _unsigned(max_isomers or 0, "max_isomers")
        count = lib.zchem_mol_stereoisomers(self._handle, flags, limit, ctypes.byref(handles))
        return _take_mols(handles, count)

    def stereoisomer_count(self, *, only_unassigned: bool = True) -> int:
        """An upper bound on the number of stereoisomers: two to the number of stereo
        elements, saturated at 2**64 - 1 from 64 elements on."""
        out = ctypes.c_uint64()
        _check(lib.zchem_mol_stereoisomer_count(self._handle, 0 if only_unassigned else 1, ctypes.byref(out)))
        return out.value

    def protonation_states(
        self,
        min_ph: float = 6.4,
        max_ph: float = 8.4,
        *,
        precision: float = 1.0,
        max_variants: int = 128,
    ) -> ProtonationStates:
        """Protonation states between two pH values (Dimorphite-DL 2.1.0): canonical
        SMILES. `precision` is the width of a pKa range in standard deviations."""
        status = ctypes.c_int()
        max_variants = _unsigned(max_variants, "max_variants")
        text = take_string(
            lib.zchem_mol_protonation_states(
                self._handle, min_ph, max_ph, precision, max_variants, ctypes.byref(status)
            )
        )
        return ProtonationStates(_lines(text), bool(status.value & 1), bool(status.value & 2))

    def resonance_structures(
        self,
        *,
        allow_incomplete_octets: bool = False,
        allow_charge_separation: bool = False,
        unconstrained_cations: bool = False,
        unconstrained_anions: bool = False,
        max_structs: int = 1000,
        max_steps: int | None = None,
    ) -> ResonanceStructures:
        """The resonance structures (RDKit's `ResonanceMolSupplier`), most
        important first: a list with a `truncated` attribute, which is True
        when the search stopped at `max_steps` (default 2**24) and structures
        may be missing."""
        flags = (
            (1 if allow_incomplete_octets else 0)
            | (2 if allow_charge_separation else 0)
            | (4 if unconstrained_cations else 0)
            | (8 if unconstrained_anions else 0)
        )
        handles = ctypes.POINTER(ctypes.c_void_p)()
        max_structs = _unsigned(max_structs, "max_structs")
        steps = 0 if max_steps is None else _unsigned(max_steps, "max_steps", 64)
        if max_steps == 0:
            raise ValueError("max_steps must be positive")
        truncated = ctypes.c_int()
        count = lib.zchem_mol_resonance_structures_limited(
            self._handle, flags, max_structs, steps, ctypes.byref(truncated), ctypes.byref(handles)
        )
        found = ResonanceStructures(_take_mols(handles, count))
        found.truncated = bool(truncated.value)
        return found

    def mmpa(
        self,
        *,
        min_cuts: int = 1,
        max_cuts: int = 3,
        max_cut_bonds: int = 20,
        pattern: str | None = None,
    ) -> list[tuple[str | None, str]]:
        """Matched molecular pair fragmentations (RDKit's `rdMMPA.FragmentMol`) as
        (core, side chains) SMILES with attachment points `[*:n]`; the core is None
        for a single cut. `pattern` is a SMARTS of two atoms and the bond between
        them, to cut instead of RDKit's."""
        data = _c_text(pattern, "pattern") if pattern is not None else None
        text = take_string(
            lib.zchem_mol_mmpa(
                self._handle,
                _unsigned(min_cuts, "min_cuts"),
                _unsigned(max_cuts, "max_cuts"),
                _unsigned(max_cut_bonds, "max_cut_bonds"),
                data,
            )
        )
        pairs = (line.split("\t", 1) for line in _lines(text))
        return [(core or None, chains) for core, chains in pairs]

    def __repr__(self) -> str:
        return f"zchem.Mol({self.to_smiles()!r})"

    def __eq__(self, other: object) -> bool:
        """Same canonical SMILES, enhanced stereo groups included: the text
        `to_smiles(cx=True)` gives.

        A `Mol` is not hashable: `remove_stereo`, `remove_isotopes` and
        `add_hs` change it in place, and a dictionary key or set member must
        not change its hash. Use `mol.to_smiles(cx=True)` as the key (equal
        molecules give the same string) and take it again after changing the
        molecule."""
        if not isinstance(other, Mol):
            return NotImplemented
        status = lib.zchem_mol_equals(self._handle, other._handle)
        _check(status)
        return status == 1

    # No __hash__: a class that defines __eq__ without it has __hash__ None,
    # which is what a molecule that can change in place needs.

    @property
    def num_atoms(self) -> int:
        return lib.zchem_mol_num_atoms(self._handle)

    @property
    def num_bonds(self) -> int:
        return lib.zchem_mol_num_bonds(self._handle)

    def atom(self, index: int) -> Atom:
        if not 0 <= index < self.num_atoms:
            raise IndexError(f"atom index {index} out of range")
        raw = _CAtom()
        if lib.zchem_mol_atom(self._handle, index, ctypes.byref(raw)) < 0:
            raise IndexError(last_error())
        return Atom(
            index,
            raw.atomic_num,
            raw.formal_charge,
            raw.isotope,
            raw.hydrogens,
            raw.radical_electrons,
            bool(raw.is_aromatic),
            raw.degree,
            raw.atom_map,
            ReadWarning(lib.zchem_mol_atom_warnings(self._handle, index)),
        )

    def bond(self, index: int) -> Bond:
        if not 0 <= index < self.num_bonds:
            raise IndexError(f"bond index {index} out of range")
        raw = _CBond()
        if lib.zchem_mol_bond(self._handle, index, ctypes.byref(raw)) < 0:
            raise IndexError(last_error())
        return Bond(index, raw.begin, raw.end, BondOrder(raw.order), bool(raw.is_aromatic))

    def atoms(self) -> Iterator[Atom]:
        return (self.atom(i) for i in range(self.num_atoms))

    def bonds(self) -> Iterator[Bond]:
        return (self.bond(i) for i in range(self.num_bonds))

    def coords(self) -> tuple[list[tuple[float, float, float]], bool] | None:
        """Positions of the atoms and whether they are a 3D geometry; None without coordinates."""
        buffer = (ctypes.c_double * (3 * self.num_atoms))()
        dimensions = lib.zchem_mol_coords(self._handle, buffer)
        if dimensions == 0:
            return None
        points = [(buffer[3 * i], buffer[3 * i + 1], buffer[3 * i + 2]) for i in range(self.num_atoms)]
        return points, dimensions == 3

    def compute_2d_coords(self) -> None:
        """Draws the molecule, replacing any coordinates."""
        _check(lib.zchem_mol_compute_2d_coords(self._handle))

    def cip_labels(self) -> tuple[dict[int, str], dict[int, str]]:
        """CIP descriptors by atom index and by bond index: R, S, r, s, E, Z,
        e, z, and ? for a stereo mark whose descriptor could not be determined."""
        atoms = ctypes.create_string_buffer(self.num_atoms + 1)
        bonds = ctypes.create_string_buffer(self.num_bonds + 1)
        _check(lib.zchem_mol_cip_labels(self._handle, atoms, bonds))
        return (
            {i: chr(c) for i, c in enumerate(atoms.raw[: self.num_atoms]) if c != 0x20},
            {i: chr(c) for i, c in enumerate(bonds.raw[: self.num_bonds]) if c != 0x20},
        )

    def fragments(self) -> list[Mol]:
        """The connected components, each as a molecule."""
        handles = ctypes.POINTER(ctypes.c_void_p)()
        count = lib.zchem_mol_fragments(self._handle, ctypes.byref(handles))
        _check(count)
        if count == 0:
            return []
        try:
            return [Mol(handles[i]) for i in range(count)]
        finally:
            lib.zchem_free(ctypes.cast(handles, ctypes.c_void_p))

    def largest_fragment(self, *, prefer_organic: bool = False, heavy_atoms_only: bool = False) -> Mol:
        """The largest connected component, chosen as RDKit's LargestFragmentChooser does."""
        flags = (1 if prefer_organic else 0) | (2 if heavy_atoms_only else 0)
        return Mol(lib.zchem_mol_largest_fragment(self._handle, flags))

    def uncharge(self, *, force: bool = False, protonation_only: bool = False) -> Mol:
        """A copy neutralized by adding and removing hydrogens (RDKit's Uncharger).
        `force` neutralizes every site that can be, even if a net charge remains."""
        flags = (1 if force else 0) | (2 if protonation_only else 0)
        return Mol(lib.zchem_mol_uncharge(self._handle, flags))

    def normalize(self) -> Mol:
        """A copy with functional groups in their conventional form (nitro
        groups, sulfoxides, separated charges ...): RDKit's Normalizer."""
        return Mol(lib.zchem_mol_normalize(self._handle))

    def charge_parent(self) -> Mol:
        """The largest fragment, neutralized."""
        return Mol(lib.zchem_mol_charge_parent(self._handle))

    def embed(self, *, seed: int = 42, conformers: int = 1, optimize: bool = True) -> Mol:
        """A 3D conformer: a new molecule with the hydrogens as atoms (after
        the atoms of this one) and 3D coordinates that have its stereo.
        Distance geometry followed by UFF; the same seed gives the same
        coordinates, and of several `conformers` the one of lowest UFF
        energy is returned. Raises ZchemError when none is found."""
        seed = _unsigned(seed, "seed", 64)
        conformers = _unsigned(conformers, "conformers")
        return Mol(lib.zchem_mol_embed(self._handle, seed, conformers, 0 if optimize else 1, None))

    def add_hs(self) -> None:
        """Makes every implicit hydrogen an atom, in place; coordinates are dropped."""
        _check(lib.zchem_mol_add_hs(self._handle))

    def uff_energy(self) -> float:
        """UFF energy in kcal/mol; needs explicit hydrogens and 3D
        coordinates, as `embed` returns them."""
        out = ctypes.c_double()
        _check(lib.zchem_mol_uff_energy(self._handle, ctypes.byref(out)))
        return out.value

    def uff_optimize(self, *, max_iterations: int = 200) -> tuple[bool, float]:
        """Moves the atoms to a nearby minimum of the UFF energy, in place.
        Returns whether it converged (False: `max_iterations` were not enough,
        calling again goes on) and the final energy. Raises `ZchemError` when
        the minimization fails (no descent direction, as with atoms piled on
        one point, or a NaN energy), where more steps would not help."""
        out = ctypes.c_double()
        status = lib.zchem_mol_uff_optimize(
            self._handle, _unsigned(max_iterations, "max_iterations"), ctypes.byref(out)
        )
        _check(status)
        return status == 0, out.value

    def embed_multiple(
        self, conformers: int = 10, *, seed: int = 42, prune_rms: float = 0.0, optimize: bool = True
    ) -> list[tuple[Mol, float]]:
        """Several 3D conformers (RDKit's `EmbedMultipleConfs` followed by
        UFF), each as `embed` returns one, with its UFF energy in kcal/mol
        (NaN when it was not optimized), lowest energy first. Asking for
        more conformers does not change the first ones. `prune_rms` drops a
        conformer whose heavy-atom RMSD to one already kept is below it."""
        handles = ctypes.POINTER(ctypes.c_void_p)()
        energies = ctypes.POINTER(ctypes.c_double)()
        count = lib.zchem_mol_embed_multiple(
            self._handle,
            _unsigned(seed, "seed", 64),
            _unsigned(conformers, "conformers"),
            prune_rms,
            0 if optimize else 1,
            ctypes.byref(handles),
            ctypes.byref(energies),
        )
        try:
            values = [energies[i] for i in range(max(count, 0))]
        finally:
            if energies:
                lib.zchem_free(ctypes.cast(energies, ctypes.c_void_p))
        return list(zip(_take_mols(handles, count), values, strict=True))

    def features(self, *, family: str | None = None) -> list[ChemicalFeature]:
        """The chemical features by RDKit's `BaseFeatures.fdef`
        (`GetFeaturesForMol`): donors, acceptors, aromatic rings,
        hydrophobes, ionizable groups. `family` keeps one family."""
        text = take_string(lib.zchem_mol_features(self._handle, None if family is None else _c_text(family, "family")))
        found = []
        for line in _lines(text):
            name, kind, atoms, x, y, z = line.split("\t")
            position = (float(x), float(y), float(z)) if x else None
            found.append(ChemicalFeature(name, kind, tuple(int(a) for a in atoms.split(",")), position))
        return found

    def pharmacophore_matches(
        self,
        families: Sequence[str],
        bounds: Mapping[tuple[int, int], tuple[float, float]] | None = None,
        *,
        check_3d: bool = True,
        limit: int = 0,
    ) -> list[list[tuple[str, tuple[int, ...]]]]:
        """The ways a pharmacophore fits this molecule's features on its own
        coordinates (RDKit's `EmbedLib.GetAllPharmacophoreMatches`).
        `families` names the family of each pharmacophore feature and
        `bounds` maps pairs of them to the lowest and highest distance in
        Angstrom, `{(0, 1): (2.5, 4.0)}`; pairs not listed are free. Each
        match lists, per pharmacophore feature, the family and the atoms of
        the molecule feature assigned to it. `check_3d=False` ignores the
        distances."""
        flat = [float(v) for (i, j), (low, high) in (bounds or {}).items() for v in (i, j, low, high)]
        array = (ctypes.c_double * max(len(flat), 1))(*flat)
        text = take_string(
            lib.zchem_mol_pharmacophore_matches(
                self._handle,
                _c_text(",".join(families), "families"),
                array,
                len(flat) // 4,
                0 if check_3d else 1,
                _unsigned(limit, "limit", 64),
            )
        )
        matches = []
        for line in _lines(text):
            parts = (item.split("@") for item in line.split(" "))
            matches.append([(name, tuple(int(a) for a in atoms.split(","))) for name, atoms in parts])
        return matches

    def featmap_score(self, reference: Mol, *, mode: str = "all") -> float:
        """How well this molecule's features, as it is placed, lie on the
        features of `reference` of the same family (RDKit's `FeatMaps` with
        its default parameters). `mode`: `all`, `closest` or `best`."""
        modes = {"all": 0, "closest": 1, "best": 2}
        if mode not in modes:
            raise ValueError(f"unknown mode '{mode}': all, closest or best")
        out = ctypes.c_double()
        _check(lib.zchem_featmap_score(reference._handle, self._handle, modes[mode], ctypes.byref(out)))
        return out.value

    def mmff_energy(self, *, variant: str = "mmff94") -> float:
        """MMFF energy in kcal/mol (`variant` `mmff94` or `mmff94s`); needs
        explicit hydrogens and 3D coordinates, as `embed` returns them."""
        out = ctypes.c_double()
        _check(lib.zchem_mol_mmff_energy(self._handle, _mmff_variant(variant), ctypes.byref(out)))
        return out.value

    def mmff_optimize(self, *, variant: str = "mmff94", max_iterations: int = 200) -> tuple[bool, float]:
        """Moves the atoms to a nearby minimum of the MMFF energy, in place.
        Returns whether it converged (False: `max_iterations` were not enough,
        calling again goes on) and the final energy. Raises `ZchemError` when
        the minimization fails (no descent direction, as with atoms piled on
        one point, or a NaN energy), where more steps would not help."""
        out = ctypes.c_double()
        status = lib.zchem_mol_mmff_optimize(
            self._handle, _mmff_variant(variant), _unsigned(max_iterations, "max_iterations"), ctypes.byref(out)
        )
        _check(status)
        return status == 0, out.value

    def best_rms(self, reference: Mol, *, heavy_atoms_only: bool = False) -> float:
        """The smallest RMSD between this molecule's coordinates and the
        reference's over every mapping of its atoms onto the reference (this
        molecule must be a substructure of it; RDKit's `GetBestRMS`), each
        after superposition. This molecule stays where it is."""
        out = ctypes.c_double()
        _check(lib.zchem_mol_best_rms(self._handle, reference._handle, 1 if heavy_atoms_only else 0, ctypes.byref(out)))
        return out.value

    def align_to(self, reference: Mol, *, heavy_atoms_only: bool = False) -> float:
        """Moves this molecule onto the reference over the mapping `best_rms`
        finds, in place; returns the RMSD."""
        out = ctypes.c_double()
        _check(lib.zchem_mol_align(self._handle, reference._handle, 1 if heavy_atoms_only else 0, ctypes.byref(out)))
        return out.value

    def descriptors3d(self, *, use_atomic_masses: bool = True) -> dict[str, float]:
        """RDKit's `Descriptors3D` (PMI1 to PMI3, NPR1, NPR2,
        RadiusOfGyration, InertialShapeFactor, Eccentricity, Asphericity,
        SpherocityIndex, PBF) of the coordinates, by name."""
        names = descriptors3d_names()
        out = (ctypes.c_double * len(names))()
        _check(lib.zchem_mol_descriptors3d(self._handle, 0 if use_atomic_masses else 1, out))
        return dict(zip(names, out, strict=True))

    def descriptor_vector(self, kind: DescriptorVector) -> list[float]:
        """One of RDKit's descriptor vectors (`CalcAUTOCORR3D`, `CalcRDF`,
        `CalcMORSE`, `CalcWHIM`, `CalcGETAWAY`, `CalcAUTOCORR2D`) with its
        default parameters. All but AUTOCORR2D need 3D coordinates."""
        size = lib.zchem_descriptor_vector_size(int(kind))
        out = (ctypes.c_double * max(size, 1))()
        _check(lib.zchem_mol_descriptor_vector(self._handle, int(kind), out))
        return list(out[:size])

    def coulomb_matrix(self) -> list[list[float]]:
        """RDKit's Coulomb matrix (`CalcCoulombMat`), one row per atom."""
        out = ctypes.POINTER(ctypes.c_double)()
        n = lib.zchem_mol_coulomb_matrix(self._handle, ctypes.byref(out))
        _check(n)
        try:
            return [list(out[i * n : (i + 1) * n]) for i in range(n)]
        finally:
            lib.zchem_free(out)

    def sasa(self, *, probe_radius: float = 1.4, points: int = 100) -> SurfaceArea:
        """Shrake-Rupley solvent accessible surface area with RDKit's van der
        Waals radii (`rdFreeSASA.CalcSASA`)."""
        if probe_radius < 0:
            raise ValueError("the probe radius cannot be negative")
        points = _unsigned(points, "points")
        if points == 0:
            raise ValueError("at least one point")
        out = (ctypes.c_double * 3)()
        atoms = (ctypes.c_double * max(self.num_atoms, 1))()
        _check(lib.zchem_mol_sasa(self._handle, probe_radius, points, out, atoms))
        return SurfaceArea(out[0], out[1], out[2], list(atoms[: self.num_atoms]))

    def dclv(self, *, probe_radius: float = 1.4) -> LatticeVolume:
        """Surface area and volumes on a double cubic lattice (RDKit's
        `DoubleCubicLatticeVolume`)."""
        if probe_radius < 0:
            raise ValueError("the probe radius cannot be negative")
        out = (ctypes.c_double * 7)()
        _check(lib.zchem_mol_dclv(self._handle, probe_radius, out))
        return LatticeVolume(*out)

    def usr(self) -> list[float]:
        """The 12 USR shape values (RDKit's `GetUSR`); compare with `usr_score`."""
        out = (ctypes.c_double * 12)()
        _check(lib.zchem_mol_usr(self._handle, out))
        return list(out)

    def usrcat(self) -> list[float]:
        """The 60 USRCAT values (RDKit's `GetUSRCAT`): USR of all atoms and of
        the hydrophobic, aromatic, acceptor and donor atoms."""
        out = (ctypes.c_double * 60)()
        _check(lib.zchem_mol_usrcat(self._handle, out))
        return list(out)

    def _shape(self, other: Mol, measure: int, flags: int, alpha: float = 0.0, beta: float = 0.0) -> float:
        out = ctypes.c_double()
        _check(lib.zchem_shape_distance(self._handle, other._handle, measure, flags, alpha, beta, ctypes.byref(out)))
        return out.value

    def shape_tanimoto_distance(self, other: Mol, *, ignore_hs: bool = True, oriented: bool = False) -> float:
        """Shape Tanimoto distance of the two molecules as they are placed
        (RDKit's `ShapeTanimotoDist`): 0 for the same shape, 1 for no
        overlap. `oriented` first puts a copy of each on its principal axes
        and takes the best of the four ways the axes can be matched."""
        flags = 0 if ignore_hs else 1
        return self._shape(other, 3, flags | 4) if oriented else self._shape(other, 0, flags)

    def shape_tversky_index(self, other: Mol, alpha: float, beta: float, *, ignore_hs: bool = True) -> float:
        """Shape Tversky index (RDKit's `ShapeTverskyIndex`): `alpha` weighs
        the part of this molecule outside the other, `beta` the reverse."""
        return self._shape(other, 1, 0 if ignore_hs else 1, alpha, beta)

    def shape_protrude_distance(self, other: Mol, *, ignore_hs: bool = True, allow_reordering: bool = True) -> float:
        """The fraction of the smaller molecule outside the other (RDKit's
        `ShapeProtrudeDist`); without `allow_reordering`, of this molecule."""
        return self._shape(other, 2, (0 if ignore_hs else 1) | (0 if allow_reordering else 2))

    def tfd(
        self, other: Mol, *, max_dev: str = "equal", use_weights: bool = True, ignore_colinear_bonds: bool = True
    ) -> float:
        """Torsion fingerprint deviation between this molecule's coordinates
        and those of `other`, the same molecule (RDKit's
        `GetTFDBetweenMolecules`). `max_dev` is `equal` or `spec`."""
        if max_dev not in ("equal", "spec"):
            raise ValueError(f"unknown max_dev '{max_dev}': equal or spec")
        flags = (1 if max_dev == "spec" else 0) | (0 if use_weights else 2) | (0 if ignore_colinear_bonds else 4)
        out = ctypes.c_double()
        _check(lib.zchem_mol_tfd(self._handle, other._handle, flags, ctypes.byref(out)))
        return out.value

    def o3a_align_to(
        self,
        reference: Mol,
        *,
        crippen: bool = False,
        reflect: bool = False,
        local_only: bool = False,
        move: bool = True,
    ) -> tuple[float, float]:
        """Open3DAlign (RDKit's `GetO3A`, with `crippen` `GetCrippenO3A`):
        moves this molecule onto the reference, which need not be related to
        it, and returns the O3A score and the RMSD of the matched atoms.
        Both need 3D coordinates and their hydrogens as atoms."""
        flags = (1 if crippen else 0) | (2 if reflect else 0) | (4 if local_only else 0) | (0 if move else 8)
        score = ctypes.c_double()
        rmsd = ctypes.c_double()
        _check(lib.zchem_mol_o3a(self._handle, reference._handle, flags, ctypes.byref(score), ctypes.byref(rmsd)))
        return score.value, rmsd.value

    def rascal_mces(
        self,
        other: Mol,
        *,
        similarity_threshold: float = 0.7,
        ring_matches_ring_only: bool = False,
        complete_smallest_rings: bool = False,
        exact_connections_match: bool = False,
        single_largest_frag: bool = False,
        ignore_bond_orders: bool = False,
        complete_aromatic_rings: bool = True,
        ignore_atom_aromaticity: bool = True,
        canonical_order: bool = False,
        max_steps: int = 0,
    ) -> RascalResult:
        """RASCAL's maximum common edge substructure with `other` (RDKit's
        `rdRascalMCES.FindMCES`, the best result). The options are RDKit's
        `RascalOptions`; `canonical_order` makes the result independent of
        the order the atoms were written in, and `max_steps` ends a long
        search early (0: no limit)."""
        flags = (
            (1 if ring_matches_ring_only else 0)
            | (2 if complete_smallest_rings else 0)
            | (4 if exact_connections_match else 0)
            | (8 if single_largest_frag else 0)
            | (16 if ignore_bond_orders else 0)
            | (0 if complete_aromatic_rings else 32)
            | (0 if ignore_atom_aromaticity else 64)
            | (128 if canonical_order else 0)
        )
        out = (ctypes.c_double * 3)()
        timed_out = ctypes.c_int()
        smarts = take_string(
            lib.zchem_rascal_mces(
                self._handle,
                other._handle,
                flags,
                similarity_threshold,
                _unsigned(max_steps, "max_steps", 64),
                out,
                ctypes.byref(timed_out),
            )
        )
        return RascalResult(smarts, out[0], int(out[1]), int(out[2]), bool(timed_out.value))

    def fraggle_similarity(self, query: Mol, *, tversky_threshold: float = 0.8) -> tuple[float, str | None]:
        """Fraggle similarity of this molecule to `query` (RDKit's
        `GetFraggleSimilarity(query, mol)`) and the part of the query that
        gave it (None when the similarity is 0)."""
        if tversky_threshold < 0:
            raise ValueError("the Tversky threshold cannot be negative")
        out = ctypes.c_double()
        fragment = ctypes.c_void_p()
        _check(
            lib.zchem_fraggle_similarity(
                query._handle, self._handle, tversky_threshold, ctypes.byref(out), ctypes.byref(fragment)
            )
        )
        return out.value, take_string(fragment.value) if fragment.value else None

    def scaffold_tree(self, *, rule7: bool = False) -> list[ScaffoldLevel]:
        """The scaffold tree (Schuffenhauer's rules as ScaffoldGraph applies
        them): the Murcko scaffold without stereo, then the parent chosen at
        each step down to one ring. Empty for a molecule without rings."""
        levels = []
        for line in _lines(take_string(lib.zchem_mol_scaffold_tree(self._handle, 1 if rule7 else 0))):
            smiles, rings, rule = line.split("\t")
            levels.append(ScaffoldLevel(smiles, int(rings), rule))
        return levels

    def abbreviate(self, *, linkers: bool = False, max_coverage: float = 0.4) -> Mol:
        """A copy with groups replaced by labelled dummy atoms (RDKit's
        `CondenseMolAbbreviations` with its default abbreviations, or its
        default linkers); `to_smiles(cx=True)` writes the labels. A group is
        replaced while the replaced atoms stay within `max_coverage` of the
        molecule."""
        if max_coverage < 0:
            raise ValueError("max_coverage cannot be negative")
        copy = self.copy()
        _check(lib.zchem_mol_abbreviate(copy._handle, 1 if linkers else 0, max_coverage))
        return copy

    def brics(self, *, all_nodes: bool = False, single_pass: bool = False, min_fragment_size: int = 1) -> list[str]:
        """BRICS fragments (RDKit's `BRICSDecompose`): canonical SMILES, sorted,
        with labelled dummy atoms such as `[4*]` on the cut bonds. A molecule
        without BRICS bonds gives itself. `all_nodes` also returns every
        intermediate fragment; `single_pass` cuts one bond at a time."""
        flags = (1 if all_nodes else 0) | (2 if single_pass else 0)
        min_fragment_size = _unsigned(min_fragment_size, "min_fragment_size")
        return _lines(take_string(lib.zchem_mol_brics(self._handle, flags, min_fragment_size)))

    def recap(self, *, all_children: bool = False, min_fragment_size: int = 0) -> list[str]:
        """RECAP fragments (RDKit's `RecapDecompose`): the leaves of the
        hierarchy, or with `all_children` every fragment below the molecule;
        sorted SMILES, empty when the molecule cannot be cut."""
        flags = 1 if all_children else 0
        min_fragment_size = _unsigned(min_fragment_size, "min_fragment_size")
        return _lines(take_string(lib.zchem_mol_recap(self._handle, flags, min_fragment_size)))

    def filter_matches(self, sets: FilterSet = FilterSet.PAINS) -> list[tuple[str, str]]:
        """The entries of RDKit's built-in filter catalogs that match, as
        (set name, entry name) pairs, e.g. `("PAINS_A", "ene_five_het_A(201)")`."""
        text = take_string(lib.zchem_mol_filter_matches(self._handle, int(sets)))
        return [(set_name, entry) for set_name, entry in (line.split("\t", 1) for line in _lines(text))]

    def cleanup(self) -> Mol:
        """RDKit's `Cleanup`: metals disconnected, functional groups
        normalized, acids reionized."""
        return Mol(lib.zchem_mol_standardize(self._handle, 0))

    def disconnect_metals(self) -> Mol:
        """Bonds between metals and non-metals cut, with the charges that go
        with it (RDKit's MetalDisconnector)."""
        return Mol(lib.zchem_mol_standardize(self._handle, 1))

    def reionize(self) -> Mol:
        """Protons moved so that the strongest acids are the ionized ones
        (RDKit's Reionizer)."""
        return Mol(lib.zchem_mol_standardize(self._handle, 2))

    def remove_fragments(self) -> Mol:
        """Salt and solvent fragments removed by RDKit's pattern list; the
        last fragment always stays."""
        return Mol(lib.zchem_mol_standardize(self._handle, 3))

    def canonical_tautomer(self) -> Mol:
        """The tautomer RDKit's `TautomerEnumerator.Canonicalize` scores highest."""
        return Mol(lib.zchem_mol_standardize(self._handle, 4))

    def parent(self, kind: str, *, skip_standardize: bool = False) -> Mol:
        """One of RDKit's parents: `fragment`, `charge`, `isotope`, `stereo`,
        `tautomer` or `super`. The clean-up runs first unless
        `skip_standardize` is set."""
        if kind not in _PARENTS:
            raise ValueError(f"unknown parent {kind!r}; one of {', '.join(_PARENTS)}")
        which = 5 + _PARENTS.index(kind) + (0x100 if skip_standardize else 0)
        return Mol(lib.zchem_mol_standardize(self._handle, which))

    def tautomers(self) -> list[Mol]:
        """The tautomers RDKit's `TautomerEnumerator` finds, in the order of
        their canonical SMILES. The enumeration stops at 1000 tautomers."""
        handles = ctypes.POINTER(ctypes.c_void_p)()
        count = lib.zchem_mol_tautomers(self._handle, ctypes.byref(handles), None)
        return _take_mols(handles, count)

    def murcko_scaffold(self, *, generic: bool = False) -> Mol:
        """Ring systems and the linkers between them; `generic` makes every
        atom carbon and every bond single."""
        return Mol(lib.zchem_mol_murcko_scaffold(self._handle, 1 if generic else 0))

    def remove_stereo(self) -> None:
        """Drops every stereo mark, in place."""
        _check(lib.zchem_mol_remove_stereo(self._handle))

    def remove_isotopes(self) -> None:
        """Drops every isotope label, in place."""
        _check(lib.zchem_mol_remove_isotopes(self._handle))

    def mordred(self) -> dict[str, float]:
        """mordred's 2D descriptors by name. A value mordred reports as
        missing is NaN."""
        count = lib.zchem_mordred_count()
        values = (ctypes.c_double * count)()
        _check(lib.zchem_mol_mordred(self._handle, values))
        return dict(zip(mordred_names(), values, strict=True))

    def descriptor(self, which: Descriptor) -> float | int:
        value = ctypes.c_double()
        _check(lib.zchem_mol_descriptor(self._handle, int(which), ctypes.byref(value)))
        return int(value.value) if which in _WHOLE_NUMBERS else value.value

    def descriptors(self) -> dict[str, float | int | str]:
        """Every descriptor by lower-case name, plus the formula."""
        values: dict[str, float | int | str] = {d.name.lower(): self.descriptor(d) for d in Descriptor}
        values["formula"] = self.formula
        return values

    @property
    def formula(self) -> str:
        return take_string(lib.zchem_mol_formula(self._handle))

    def has_substruct_match(self, query: Query | Mol, *, use_chirality: bool = False) -> bool:
        compiled = query if isinstance(query, Query) else Query.from_mol(query)
        found = lib.zchem_has_substruct_match(self._handle, compiled._handle, 1 if use_chirality else 0)
        _check(found)
        return bool(found)

    def substruct_matches(
        self,
        query: Query | Mol,
        *,
        use_chirality: bool = False,
        uniquify: bool = True,
        max_matches: int = 1000,
    ) -> list[tuple[int, ...]]:
        """Matches as tuples of atom indices of this molecule, one per pattern atom."""
        compiled = query if isinstance(query, Query) else Query.from_mol(query)
        flags = (1 if use_chirality else 0) | (0 if uniquify else 2)
        rows = ctypes.POINTER(ctypes.c_uint32)()
        count = lib.zchem_substruct_matches(
            self._handle, compiled._handle, flags, _unsigned(max_matches, "max_matches", 64), ctypes.byref(rows)
        )
        _check(count)
        if count == 0:
            return []
        try:
            width = compiled.num_atoms
            return [tuple(rows[i * width + k] for k in range(width)) for i in range(count)]
        finally:
            lib.zchem_free(ctypes.cast(rows, ctypes.c_void_p))

    def fingerprint(
        self,
        kind: FingerprintType = FingerprintType.MORGAN,
        *,
        radius: int = 2,
        max_path: int = 7,
        n_bits: int = 2048,
        chirality: bool = False,
    ) -> Fingerprint:
        """`radius` applies to Morgan and feature Morgan, `max_path` (1 to 16) to
        the RDKit fingerprint; MACCS keys are 167 bits. `chirality` hashes stereo into Morgan,
        feature Morgan, atom-pair and torsion fingerprints as RDKit's includeChirality does.
        Atom-pair and torsion fingerprints need `n_bits` of at least 5 (count simulation);
        a smaller size raises `ZchemError`."""
        size = lib.zchem_fingerprint_bytes(int(kind), _unsigned(n_bits, "n_bits"))
        if size == 0:
            raise ValueError(f"unsupported fingerprint size: {n_bits} bits")
        param = {
            FingerprintType.MORGAN: radius,
            FingerprintType.FEATURE_MORGAN: radius,
            FingerprintType.RDKIT: max_path,
        }.get(kind, 0)
        param = _unsigned(param, "max_path" if kind == FingerprintType.RDKIT else "radius")
        buffer = (ctypes.c_uint8 * size)()
        flags = 0x100 if chirality else 0
        _check(lib.zchem_mol_fingerprint(self._handle, int(kind) | flags, param, n_bits, buffer))
        return Fingerprint(bytes(buffer), lib.zchem_fingerprint_bits(int(kind), n_bits))


class Query:
    """A substructure pattern: SMARTS, or a molecule used as one."""

    __slots__ = ("_handle",)

    def __init__(self, handle: int | None) -> None:
        if not handle:
            raise ZchemError(last_error())
        self._handle = handle

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            lib.zchem_query_free(handle)
            self._handle = None

    @classmethod
    def from_smarts(cls, smarts: str) -> Query:
        text = smarts.encode()
        return cls(lib.zchem_query_from_smarts(text, len(text)))

    @classmethod
    def from_mol(cls, mol: Mol) -> Query:
        """The molecule as a pattern, compared the way RDKit compares one."""
        return cls(lib.zchem_query_from_mol(mol._handle))

    @property
    def num_atoms(self) -> int:
        return lib.zchem_query_num_atoms(self._handle)

    def screen(self, n_bits: int = 2048) -> Fingerprint:
        """Bits every matching molecule has in its pattern fingerprint of `n_bits` bits."""
        size = lib.zchem_fingerprint_bytes(int(FingerprintType.PATTERN), _unsigned(n_bits, "n_bits"))
        if size == 0:
            raise ValueError(f"unsupported fingerprint size: {n_bits} bits")
        buffer = (ctypes.c_uint8 * size)()
        _check(lib.zchem_query_screen(self._handle, n_bits, buffer))
        return Fingerprint(bytes(buffer), n_bits)


class Reaction:
    """A reaction written as reaction SMARTS (`reactants>>products` with atom maps)."""

    __slots__ = ("_handle",)

    def __init__(self, smarts: str) -> None:
        text = smarts.encode()
        handle = lib.zchem_reaction_from_smarts(text, len(text))
        if not handle:
            raise ZchemError(last_error())
        self._handle = handle

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            lib.zchem_reaction_free(handle)
            self._handle = None

    @property
    def num_reactants(self) -> int:
        return lib.zchem_reaction_num_reactants(self._handle)

    @property
    def num_products(self) -> int:
        return lib.zchem_reaction_num_products(self._handle)

    def run(self, *reactants: Mol, max_sets: int = 1000) -> list[tuple[Mol, ...]]:
        """Product sets, one per way the reaction applies to the reactants (given
        in the order of the reactant templates). Products are sanitized; a set with
        a product that is not a valid molecule is left out."""
        if len(reactants) != self.num_reactants:
            raise ValueError(f"the reaction takes {self.num_reactants} reactants, got {len(reactants)}")
        array = (ctypes.c_void_p * len(reactants))(*(m._handle for m in reactants))
        products = ctypes.POINTER(ctypes.c_void_p)()
        count = lib.zchem_reaction_run(self._handle, array, _unsigned(max_sets, "max_sets", 64), ctypes.byref(products))
        _check(count)
        if count == 0:
            return []
        try:
            width = self.num_products
            return [tuple(Mol(products[i * width + k]) for k in range(width)) for i in range(count)]
        finally:
            lib.zchem_free(ctypes.cast(products, ctypes.c_void_p))


def read_sdf(text: str, *, skip_bad: bool = False, lenient: bool = False) -> tuple[list[Mol], int]:
    """The molecules of an SD file, and the number of records skipped.

    A record that cannot be read raises `ZchemError` (naming the record)
    unless `skip_bad` is set, in which case it is skipped and counted.
    `lenient` reads the records as `Mol.from_smiles` does with it.
    Each molecule has the record's name (`Mol.name`) and data fields (`Mol.props`)."""
    data = text.encode()
    handles = ctypes.POINTER(ctypes.c_void_p)()
    skipped = ctypes.c_size_t()
    flags = (1 if skip_bad else 0) | (_READ_LENIENT if lenient else 0)
    count = lib.zchem_mols_from_sdf(data, len(data), flags, ctypes.byref(handles), ctypes.byref(skipped))
    _check(count)
    if count == 0:
        return [], skipped.value
    try:
        return [Mol(handles[i]) for i in range(count)], skipped.value
    finally:
        lib.zchem_free(ctypes.cast(handles, ctypes.c_void_p))


def write_sdf(mols: Iterable[Mol]) -> str:
    """The molecules as SD file records, with their names and data fields; one
    without coordinates is drawn in 2D."""
    items = list(mols)
    array = (ctypes.c_void_p * len(items))(*(m._handle for m in items))
    return take_string(lib.zchem_mols_to_sdf(array, len(items)))


def _packed(fingerprints: Sequence[Fingerprint]) -> tuple[bytes, int]:
    """The fingerprints one after the other and the bytes of each; they must
    all have the same number of bits."""
    if not fingerprints:
        return b"", 0
    n_bits = fingerprints[0].n_bits
    for i, f in enumerate(fingerprints):
        if f.n_bits != n_bits:
            raise ValueError(f"fingerprints have different sizes ({n_bits} bits, and {f.n_bits} at index {i})")
    return b"".join(f.data for f in fingerprints), len(fingerprints[0].data)


def max_min_pick(fingerprints: Sequence[Fingerprint], count: int, *, seed: int = 0) -> list[int]:
    """Indices of `count` diverse fingerprints (RDKit's MaxMinPicker, distance
    1 - Tanimoto): the first from a generator seeded with `seed`, each next the
    one farthest from the picks so far."""
    count = _unsigned(count, "count", 64)
    seed = _unsigned(seed, "seed")
    data, size = _packed(fingerprints)
    out = (ctypes.c_uint32 * max(count, 1))()
    picked = lib.zchem_max_min_pick(data, len(fingerprints), size, count, seed, out)
    _check(picked)
    return list(out[:picked])


def butina_cluster(fingerprints: Sequence[Fingerprint], cutoff: float, *, reordering: bool = False) -> list[list[int]]:
    """Butina clustering (RDKit's `Butina.ClusterData`) on 1 - Tanimoto: items
    within `cutoff` of each other are neighbours. Returns the clusters in
    RDKit's order, each the centroid followed by its other members."""
    data, size = _packed(fingerprints)
    n = len(fingerprints)
    cluster_of = (ctypes.c_uint32 * max(n, 1))()
    centroids = (ctypes.c_uint32 * max(n, 1))()
    count = lib.zchem_butina_cluster(data, n, size, cutoff, 1 if reordering else 0, cluster_of, centroids)
    _check(count)
    clusters: list[list[int]] = [[centroids[c]] for c in range(count)]
    for item in range(n):
        if item != centroids[cluster_of[item]]:
            clusters[cluster_of[item]].append(item)
    return clusters


def _read_document(text: str, kind: int) -> list[Mol]:
    data = text.encode()
    handles = ctypes.POINTER(ctypes.c_void_p)()
    count = lib.zchem_mols_from_document(data, len(data), kind, ctypes.byref(handles))
    return _take_mols(handles, count)


def read_cdxml(text: str) -> list[Mol]:
    """Every molecule of a ChemDraw CDXML document, with the name it has there."""
    return _read_document(text, 0)


def read_mrv(text: str) -> list[Mol]:
    """Every molecule of a Marvin document, with the name it has there."""
    return _read_document(text, 1)


@dataclass(frozen=True)
class ChemicalFeature:
    """A feature `Mol.features` finds (RDKit's `MolChemicalFeature`)."""

    family: str
    type: str
    atoms: tuple[int, ...]
    position: tuple[float, float, float] | None
    """Where the feature is; None for a molecule without coordinates."""


def _condensed(n: int) -> int:
    return n * (n - 1) // 2


def _conformer_matrix(function: Callable[..., int], conformers: Sequence[Mol], flags: int) -> list[float]:
    n = len(conformers)
    handles = (ctypes.c_void_p * n)(*(m._handle for m in conformers))
    out = (ctypes.c_double * max(_condensed(n), 1))()
    _check(function(handles, n, flags, out))
    return list(out[: _condensed(n)])


def conformer_rmsd_matrix(
    conformers: Sequence[Mol], *, heavy_atoms_only: bool = True, symmetry: bool = True
) -> list[float]:
    """The best RMSD between every two conformers of one molecule (the same
    atoms in the same order, as `Mol.embed_multiple` returns), after
    superposition and over the molecule's symmetries: the lower triangle,
    (1,0), (2,0), (2,1), (3,0), ... as RDKit's `GetConformerRMSMatrix`."""
    flags = (0 if heavy_atoms_only else 1) | (0 if symmetry else 2)
    return _conformer_matrix(lib.zchem_conformer_rmsd_matrix, conformers, flags)


def conformer_tfd_matrix(
    conformers: Sequence[Mol], *, max_dev: str = "equal", use_weights: bool = True, ignore_colinear_bonds: bool = True
) -> list[float]:
    """The torsion fingerprint deviation between every two conformers of one
    molecule, in the layout of `conformer_rmsd_matrix` (RDKit's `GetTFDMatrix`)."""
    if max_dev not in ("equal", "spec"):
        raise ValueError(f"unknown max_dev '{max_dev}': equal or spec")
    flags = (1 if max_dev == "spec" else 0) | (0 if use_weights else 2) | (0 if ignore_colinear_bonds else 4)
    return _conformer_matrix(lib.zchem_conformer_tfd_matrix, conformers, flags)


def cluster_distances(
    distances: Sequence[float], n: int, cutoff: float, *, reordering: bool = False
) -> list[list[int]]:
    """Butina clustering of `n` items from the lower triangle of their
    distance matrix (`conformer_rmsd_matrix`, `conformer_tfd_matrix`):
    clusters of indices, the centroid first, as `butina_cluster`."""
    if len(distances) != _condensed(n):
        raise ValueError(f"{n} items need {_condensed(n)} distances")
    if n == 0:
        return []
    values = (ctypes.c_double * max(len(distances), 1))(*distances)
    cluster_of = (ctypes.c_uint32 * n)()
    centroids = (ctypes.c_uint32 * n)()
    count = lib.zchem_cluster_distances(values, n, cutoff, 1 if reordering else 0, cluster_of, centroids)
    _check(count)
    clusters: list[list[int]] = [[centroids[c]] for c in range(count)]
    for item in range(n):
        if item != centroids[cluster_of[item]]:
            clusters[cluster_of[item]].append(item)
    return clusters


class ResonanceStructures(list["Mol"]):
    """What `Mol.resonance_structures` returns: a list of molecules."""

    truncated: bool = False
    """The search stopped at `max_steps`: structures may be missing."""


class SubstructLibrary:
    """Molecules stored with their pattern fingerprints for substructure
    searches (RDKit's `SubstructLibrary`): a search confirms only the
    molecules the fingerprint lets through.

        >>> library = zchem.SubstructLibrary()
        >>> library.add(zchem.Mol.from_smiles("c1ccccc1O"), "phenol")
        0
        >>> library.matches(zchem.Query.from_smarts("[OH]"))
        [0]

    `smiles=True` stores canonical SMILES instead of zchem's binary form."""

    __slots__ = ("_handle",)

    def __init__(self, *, smiles: bool = False, _handle: int | None = None) -> None:
        handle = _handle if _handle is not None else lib.zchem_sublib_new(1 if smiles else 0)
        if not handle:
            raise ZchemError(last_error())
        self._handle = handle

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            lib.zchem_sublib_free(handle)
            self._handle = None

    def __len__(self) -> int:
        return lib.zchem_sublib_size(self._handle)

    def __getitem__(self, index: int) -> Mol:
        """A new molecule equal to the one stored."""
        if not 0 <= index < len(self):
            raise IndexError(index)
        return Mol(lib.zchem_sublib_mol(self._handle, index))

    def add(self, mol: Mol, label: str = "") -> int:
        """Adds a molecule; returns its index."""
        index = lib.zchem_sublib_add(self._handle, mol._handle, _c_text(label, "label"))
        _check(index)
        return index

    def label(self, index: int) -> str:
        if not 0 <= index < len(self):
            raise IndexError(index)
        return take_string(lib.zchem_sublib_label(self._handle, index))

    def matches(self, query: Query | Mol, *, use_chirality: bool = False, max_results: int | None = None) -> list[int]:
        """The indices, ascending, of the molecules that contain the query
        (`GetMatches`); `max_results` keeps the first ones."""
        compiled = query if isinstance(query, Query) else Query.from_mol(query)
        if max_results is not None and max_results <= 0:
            return []
        out = ctypes.POINTER(ctypes.c_uint32)()
        count = lib.zchem_sublib_matches(
            self._handle, compiled._handle, 1 if use_chirality else 0, max_results or 0, ctypes.byref(out)
        )
        _check(count)
        try:
            return [out[i] for i in range(count)]
        finally:
            if out:
                lib.zchem_free(ctypes.cast(out, ctypes.c_void_p))

    def count_matches(self, query: Query | Mol, *, use_chirality: bool = False) -> int:
        return len(self.matches(query, use_chirality=use_chirality))

    def has_match(self, query: Query | Mol, *, use_chirality: bool = False) -> bool:
        return bool(self.matches(query, use_chirality=use_chirality, max_results=1))

    def to_bytes(self) -> bytes:
        """The library as bytes: the format of the files of `zchem sublib`."""
        size = ctypes.c_size_t()
        pointer = lib.zchem_sublib_to_bytes(self._handle, ctypes.byref(size))
        if not pointer:
            raise ZchemError(last_error())
        try:
            return ctypes.string_at(pointer, size.value)
        finally:
            lib.zchem_free(pointer)

    @classmethod
    def from_bytes(cls, data: bytes) -> SubstructLibrary:
        handle = lib.zchem_sublib_from_bytes(data, len(data))
        if not handle:
            raise ZchemError(last_error())
        return cls(_handle=handle)

    def __reduce__(self) -> tuple[object, tuple[bytes]]:
        return SubstructLibrary.from_bytes, (self.to_bytes(),)


def rascal_cluster(mols: Iterable[Mol], *, similarity_cutoff: float = 0.7, butina: bool = False) -> list[list[int]]:
    """Clusters molecules by the similarity of their RASCAL MCES (RDKit's
    `RascalCluster`, or with `butina` `RascalButinaCluster`): lists of
    indices, largest first. The fuzzy clusters may overlap and end with the
    molecules that have no neighbour (an empty list when all have one).
    Every pair is compared: for hundreds of molecules, not thousands."""
    if similarity_cutoff < 0:
        raise ValueError("the similarity cutoff cannot be negative")
    kept = list(mols)
    handles = (ctypes.c_void_p * len(kept))(*(m._handle for m in kept))
    text = take_string(lib.zchem_rascal_cluster(handles, len(kept), 1 if butina else 0, similarity_cutoff))
    if not kept:
        return []
    return [[int(i) for i in line.split()] for line in text.split("\n")]


class Featurizer:
    """Turns molecules into rows of numbers described by a spec string:
    blocks separated by `;`, each `name` or `name:param,param`, side by side
    in the order given.

        >>> f = zchem.Featurizer("morgan:radius=2,size=1024;maccs;rdkit217")
        >>> row = f.featurize(mol)          # list of floats, len(f.columns) long
        >>> x = numpy.asarray(f.matrix(mols))  # shape (len(mols), f.num_columns)

    Blocks: `morgan` (`radius`, `size`, `counts`, `features`, `chirality`),
    `rdkitfp` and `pattern` (`size`), `atompair` and `torsion` (`size`,
    `counts`, `chirality`), `maccs`, `mqn`, `erg`, `rdkit217` (RDKit's 217
    descriptors), `desc` and `mordred`. A descriptor that cannot be computed
    is NaN."""

    __slots__ = ("_handle", "spec")

    def __init__(self, spec: str) -> None:
        text = spec.encode()
        handle = lib.zchem_featurizer_new(text, len(text))
        if not handle:
            raise ZchemError(last_error())
        self._handle = handle
        self.spec = spec

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            lib.zchem_featurizer_free(handle)
            self._handle = None

    def __repr__(self) -> str:
        return f"zchem.Featurizer({self.spec!r})"

    @property
    def num_columns(self) -> int:
        return lib.zchem_featurizer_columns(self._handle)

    @property
    def columns(self) -> list[str]:
        """The name of each column."""
        return take_string(lib.zchem_featurizer_column_names(self._handle)).split("\n")

    @property
    def all_bits(self) -> bool:
        """Whether every column is 0 or 1 (the spec has bit fingerprints only)."""
        return bool(lib.zchem_featurizer_all_bits(self._handle))

    def featurize(self, mol: Mol) -> list[float]:
        """The row of one molecule."""
        row = (ctypes.c_double * self.num_columns)()
        _check(lib.zchem_featurizer_compute(self._handle, mol._handle, row))
        return list(row)

    def matrix(self, mols: Iterable[Mol]) -> memoryview[float]:
        """The rows of the molecules as a two-dimensional buffer of doubles,
        one row per molecule (`numpy.asarray` takes it without copying;
        `.tolist()` gives lists). At least one molecule: a buffer cannot have
        no rows."""
        kept = list(mols)
        if not kept:
            raise ValueError("no molecules")
        columns = self.num_columns
        data = (ctypes.c_double * (len(kept) * columns))()
        row_type = ctypes.c_double * columns
        for i, mol in enumerate(kept):
            row = row_type.from_buffer(data, i * columns * ctypes.sizeof(ctypes.c_double))
            _check(lib.zchem_featurizer_compute(self._handle, mol._handle, row))
        return memoryview(data).cast("B").cast("d", shape=[len(kept), columns])


_SPLIT_METHODS = {"random": 0, "scaffold": 1, "scaffold_balanced": 2, "groups": 3, "stratified": 4, "time": 5}


def split(
    mols: Iterable[Mol],
    *,
    method: str = "random",
    fractions: Sequence[float] = (0.8, 0.1, 0.1),
    seed: int = 0,
    folds: int = 0,
    groups: Sequence[int] | None = None,
    values: Sequence[float] | None = None,
    generic_scaffold: bool = False,
) -> list[int]:
    """Assigns each molecule to the training (0), validation (1) or test (2)
    set by `fractions` (two or three numbers that add up to 1), or with
    `folds` of 2 or more to a fold.

    `method`: `random` (a hash of the seed and the canonical SMILES),
    `scaffold` (Murcko scaffolds, largest first, as DeepChem's
    `ScaffoldSplitter`), `scaffold_balanced` (Chemprop's seeded variant),
    `groups` (as `scaffold` with a group label per molecule in `groups`,
    clusters for one), `stratified` (each class of `groups` divided by the
    fractions) and `time` (ordered by `values`, the smallest to the training
    set). The result does not depend on the order of the atoms, and for
    `random`, `scaffold` and `groups` not on the order of the molecules."""
    if method not in _SPLIT_METHODS:
        raise ValueError(f"unknown method '{method}': {', '.join(_SPLIT_METHODS)}")
    kept = list(mols)
    n = len(kept)
    handles = (ctypes.c_void_p * n)(*(m._handle for m in kept))
    if groups is not None and len(groups) != n:
        raise ValueError("one group per molecule")
    if values is not None and len(values) != n:
        raise ValueError("one value per molecule")
    group_array = None if groups is None else (ctypes.c_uint32 * n)(*(_unsigned(g, "group") for g in groups))
    value_array = None if values is None else (ctypes.c_double * n)(*values)
    parts = (ctypes.c_double * len(fractions))(*fractions)
    out = (ctypes.c_uint8 * n)()
    _check(
        lib.zchem_split(
            handles,
            n,
            _SPLIT_METHODS[method],
            1 if generic_scaffold else 0,
            parts,
            len(fractions),
            _unsigned(seed, "seed", 64),
            _unsigned(folds, "folds"),
            group_array,
            value_array,
            out,
        )
    )
    return list(out)


def scaffold_network(
    mols: Iterable[Mol],
    *,
    include_generic_scaffolds: bool = True,
    include_generic_bond_scaffolds: bool = False,
    include_scaffolds_without_attachments: bool = True,
    include_scaffolds_with_attachments: bool = True,
    keep_only_first_fragment: bool | None = None,
    prune_before_fragmenting: bool = True,
    flatten_isotopes: bool = True,
    flatten_chirality: bool = True,
    flatten_keep_largest: bool = True,
    brics: bool = False,
) -> ScaffoldNetwork:
    """The scaffold network of molecules (RDKit's `CreateScaffoldNetwork`;
    the options are `ScaffoldNetworkParams`). `brics` cuts at the BRICS
    bonds and keeps both fragments (`getBRICSNetworkParams`);
    `keep_only_first_fragment` is on by default without it."""
    kept = list(mols)
    handles = (ctypes.c_void_p * len(kept))(*(m._handle for m in kept))
    keep_all = brics if keep_only_first_fragment is None else not keep_only_first_fragment
    if brics and keep_only_first_fragment:
        raise ValueError("the BRICS network keeps both fragments")
    flags = (
        (0 if include_generic_scaffolds else 1)
        | (2 if include_generic_bond_scaffolds else 0)
        | (0 if include_scaffolds_without_attachments else 4)
        | (0 if include_scaffolds_with_attachments else 8)
        | (16 if keep_all else 0)
        | (0 if prune_before_fragmenting else 32)
        | (0 if flatten_isotopes else 64)
        | (0 if flatten_chirality else 128)
        | (0 if flatten_keep_largest else 256)
        | (512 if brics else 0)
    )
    node_text = ctypes.c_void_p()
    edge_text = ctypes.c_void_p()
    _check(lib.zchem_scaffold_network(handles, len(kept), flags, ctypes.byref(node_text), ctypes.byref(edge_text)))
    edge_lines = _lines(take_string(edge_text.value))
    rows = [line.split("\t") for line in _lines(take_string(node_text.value))]
    edges = [(int(a), int(b), kind) for a, b, kind in (line.split("\t") for line in edge_lines)]
    return ScaffoldNetwork([r[0] for r in rows], [int(r[1]) for r in rows], [int(r[2]) for r in rows], edges)


def molzip(*mols: Mol, label: str = "atom_map") -> Mol:
    """Joins molecules at dummy atoms with the same label (RDKit's `molzip`):
    the dummies go and their neighbours are bonded. One molecule with
    several fragments works too. `label` is `atom_map` (`[*:1]`), `isotope`
    (`[1*]`) or `fragment_on_bonds`."""
    kinds = {"atom_map": 0, "isotope": 1, "fragment_on_bonds": 2}
    if label not in kinds:
        raise ValueError(f"unknown label '{label}': {', '.join(kinds)}")
    handles = (ctypes.c_void_p * len(mols))(*(m._handle for m in mols))
    handle = lib.zchem_molzip(handles, len(mols), kinds[label])
    if not handle:
        raise ZchemError(last_error())
    return Mol(handle)


def enumerate_molecules(text: str, *, molblock: bool = False, max_per_operation: int = 1000) -> list[Mol]:
    """The molecules a structure with position variation, link nodes or
    repeat units stands for (RDKit's `MolEnumerator.Enumerate`), from a
    SMILES with a CXSMILES block (`*C1CCCCC1.CO |m:0:7.8|`) or, with
    `molblock`, a Molfile. Empty when there is nothing to enumerate."""
    data = text.encode()
    out = ctypes.POINTER(ctypes.c_void_p)()
    limit = _unsigned(max_per_operation, "max_per_operation")
    count = lib.zchem_enumerate(data, len(data), 0 if molblock else 1, limit, ctypes.byref(out))
    return _take_mols(out, count)


def extract_template(reaction_smiles: str) -> str:
    """The retro template of an atom-mapped reaction SMILES (rdchiral's
    `extract_from_reaction`), `products>>reactants`. Raises `ZchemError`
    when the reaction gives none (no mapped atom changes, a molecule does
    not read)."""
    data = reaction_smiles.encode()
    return take_string(lib.zchem_reaction_template(data, len(data)))


def retro_run(template: str, smiles: str) -> list[str]:
    """Applies a retro template to a molecule (rdchiral's `rdchiralRunText`):
    the precursor sets as SMILES; empty when the template does not apply."""
    t = template.encode()
    m = smiles.encode()
    return _lines(take_string(lib.zchem_retro_run(t, len(t), m, len(m))))


def rgroup_decompose(
    core: str,
    mols: Iterable[Mol],
    *,
    core_is_smarts: bool = False,
    only_match_at_rgroups: bool = False,
    keep_hydrogen_rgroups: bool = False,
) -> RGroupDecomposition:
    """R-group decomposition of `mols` around `core` (RDKit's `RGroupDecomposition`,
    greedy). The core is SMILES, or SMARTS with `core_is_smarts`; its attachment
    points are dummy atoms, `[*:1]`. `only_match_at_rgroups` allows substituents only
    where the core has an attachment point; `keep_hydrogen_rgroups` keeps R groups
    that are hydrogen in every molecule."""
    kept = list(mols)
    handles = (ctypes.c_void_p * len(kept))(*(m._handle for m in kept))
    flags = (1 if core_is_smarts else 0) | (2 if only_match_at_rgroups else 0) | (4 if keep_hydrogen_rgroups else 0)
    table = ctypes.c_void_p()
    unmatched = ctypes.POINTER(ctypes.c_uint32)()
    data = core.encode()
    missed = lib.zchem_rgroup_decompose(
        data, len(data), flags, handles, len(kept), ctypes.byref(table), ctypes.byref(unmatched)
    )
    _check(missed)
    try:
        lines = take_string(table.value).split("\n")
        not_matched = [unmatched[i] for i in range(missed)]
    finally:
        if unmatched:
            lib.zchem_free(ctypes.cast(unmatched, ctypes.c_void_p))
    header = lines[0].split("\t")
    labels = header[2:]
    rows = []
    for line in lines[1:]:
        fields = line.split("\t")
        groups = {label: value for label, value in zip(labels, fields[2:], strict=True) if value}
        rows.append(RGroupRow(int(fields[0]), fields[1], groups))
    return RGroupDecomposition(labels, rows, not_matched)
