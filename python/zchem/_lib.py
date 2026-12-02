"""Loads libzchem and declares the C functions of include/zchem.h."""

from __future__ import annotations

import ctypes
import os
import sys
from ctypes import POINTER, c_char_p, c_double, c_int, c_long, c_size_t, c_uint8, c_uint32, c_uint64, c_void_p
from pathlib import Path


class ZchemError(Exception):
    """A call into zchem failed: invalid input, or a resource limit."""


class Atom(ctypes.Structure):
    _fields_ = [
        ("atomic_num", ctypes.c_uint8),
        ("formal_charge", ctypes.c_int8),
        ("isotope", ctypes.c_uint16),
        ("hydrogens", ctypes.c_uint8),
        ("radical_electrons", ctypes.c_uint8),
        ("is_aromatic", ctypes.c_uint8),
        ("degree", ctypes.c_uint8),
        ("atom_map", ctypes.c_uint32),
    ]


class Bond(ctypes.Structure):
    _fields_ = [
        ("begin", ctypes.c_uint32),
        ("end", ctypes.c_uint32),
        ("order", ctypes.c_uint8),
        ("is_aromatic", ctypes.c_uint8),
    ]


def _library_names() -> list[str]:
    if sys.platform == "darwin":
        return ["libzchem.dylib"]
    if sys.platform == "win32":
        return ["zchem.dll"]
    return ["libzchem.so"]


def _find_library() -> Path:
    """The library named by ZCHEM_LIBRARY, shipped in the package, or built in the source tree."""
    override = os.environ.get("ZCHEM_LIBRARY")
    if override:
        return Path(override)
    here = Path(__file__).resolve().parent
    candidates = [here, here.parent.parent / "zig-out" / "lib", here.parent.parent / "zig-out" / "bin"]
    for directory in candidates:
        for name in _library_names():
            path = directory / name
            if path.exists():
                return path
    raise ImportError(
        "libzchem not found: build it with `zig build lib -Doptimize=ReleaseSafe` in the zchem "
        "source tree, or set ZCHEM_LIBRARY to the shared library"
    )


def _load() -> ctypes.CDLL:
    lib = ctypes.CDLL(str(_find_library()))
    signatures: dict[str, tuple[object, list[object]]] = {
        "zchem_version": (c_char_p, []),
        "zchem_last_error": (c_char_p, []),
        "zchem_free": (None, [c_void_p]),
        "zchem_mol_from_smiles": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_from_rdkit_smiles": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_from_molblock": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_from_smiles_flags": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_mol_from_molblock_flags": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_mol_from_ccd": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_mol_warnings": (c_int, [c_void_p]),
        "zchem_mol_atom_warnings": (c_int, [c_void_p, c_uint32]),
        "zchem_mol_from_bytes": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_clone": (c_void_p, [c_void_p]),
        "zchem_mol_free": (None, [c_void_p]),
        "zchem_mol_to_smiles": (c_void_p, [c_void_p, c_int]),
        "zchem_mol_to_molblock": (c_void_p, [c_void_p, c_int]),
        "zchem_mol_to_svg": (c_void_p, [c_void_p, POINTER(c_uint32), c_size_t]),
        "zchem_mol_to_bytes": (c_void_p, [c_void_p, POINTER(c_size_t)]),
        "zchem_mol_num_atoms": (c_uint32, [c_void_p]),
        "zchem_mol_num_bonds": (c_uint32, [c_void_p]),
        "zchem_mol_atom": (c_int, [c_void_p, c_uint32, POINTER(Atom)]),
        "zchem_mol_bond": (c_int, [c_void_p, c_uint32, POINTER(Bond)]),
        "zchem_mol_coords": (c_int, [c_void_p, POINTER(c_double)]),
        "zchem_mol_compute_2d_coords": (c_int, [c_void_p]),
        "zchem_mol_cip_labels": (c_int, [c_void_p, c_char_p, c_char_p]),
        "zchem_mol_largest_fragment": (c_void_p, [c_void_p, c_int]),
        "zchem_mol_fragments": (c_long, [c_void_p, POINTER(POINTER(c_void_p))]),
        "zchem_mol_murcko_scaffold": (c_void_p, [c_void_p, c_int]),
        "zchem_mol_uncharge": (c_void_p, [c_void_p, c_int]),
        "zchem_mordred_count": (c_size_t, []),
        "zchem_mordred_name": (c_char_p, [c_size_t]),
        "zchem_mol_mordred": (c_int, [c_void_p, POINTER(c_double)]),
        "zchem_mol_normalize": (c_void_p, [c_void_p]),
        "zchem_reaction_from_smarts": (c_void_p, [c_char_p, c_size_t]),
        "zchem_reaction_free": (None, [c_void_p]),
        "zchem_reaction_num_reactants": (c_uint32, [c_void_p]),
        "zchem_reaction_num_products": (c_uint32, [c_void_p]),
        "zchem_reaction_run": (c_long, [c_void_p, POINTER(c_void_p), c_size_t, POINTER(POINTER(c_void_p))]),
        "zchem_mol_charge_parent": (c_void_p, [c_void_p]),
        "zchem_mol_standardize": (c_void_p, [c_void_p, c_int]),
        "zchem_find_mcs": (
            c_void_p,
            [
                POINTER(c_void_p),
                c_size_t,
                c_int,
                c_double,
                c_uint64,
                POINTER(c_uint32),
                POINTER(c_uint32),
                POINTER(c_int),
            ],
        ),
        "zchem_mol_embed": (c_void_p, [c_void_p, c_uint64, c_uint32, c_int, POINTER(c_double)]),
        "zchem_mol_add_hs": (c_int, [c_void_p]),
        "zchem_mol_uff_energy": (c_int, [c_void_p, POINTER(c_double)]),
        "zchem_mol_uff_optimize": (c_int, [c_void_p, c_uint32, POINTER(c_double)]),
        "zchem_mol_tautomers": (c_long, [c_void_p, POINTER(POINTER(c_void_p)), POINTER(c_int)]),
        "zchem_mol_remove_stereo": (c_int, [c_void_p]),
        "zchem_mol_remove_isotopes": (c_int, [c_void_p]),
        "zchem_mol_descriptor": (c_int, [c_void_p, c_int, POINTER(c_double)]),
        "zchem_mol_formula": (c_void_p, [c_void_p]),
        "zchem_query_from_smarts": (c_void_p, [c_char_p, c_size_t]),
        "zchem_query_from_mol": (c_void_p, [c_void_p]),
        "zchem_query_free": (None, [c_void_p]),
        "zchem_query_num_atoms": (c_uint32, [c_void_p]),
        "zchem_has_substruct_match": (c_int, [c_void_p, c_void_p, c_int]),
        "zchem_substruct_matches": (c_long, [c_void_p, c_void_p, c_int, c_size_t, POINTER(POINTER(c_uint32))]),
        "zchem_fingerprint_bytes": (c_size_t, [c_int, c_uint32]),
        "zchem_fingerprint_bits": (c_uint32, [c_int, c_uint32]),
        "zchem_mol_fingerprint": (c_int, [c_void_p, c_int, c_uint32, c_uint32, POINTER(c_uint8)]),
        "zchem_query_screen": (c_int, [c_void_p, c_uint32, POINTER(c_uint8)]),
        "zchem_tanimoto": (c_double, [c_char_p, c_char_p, c_size_t]),
        "zchem_dice": (c_double, [c_char_p, c_char_p, c_size_t]),
        "zchem_bits_subset": (c_int, [c_char_p, c_char_p, c_size_t]),
        "zchem_mol_equals": (c_int, [c_void_p, c_void_p]),
        "zchem_mol_from_text": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_mol_to_text": (c_void_p, [c_void_p, c_int]),
        "zchem_mols_from_sdf": (
            c_long,
            [c_char_p, c_size_t, c_int, POINTER(POINTER(c_void_p)), POINTER(c_size_t)],
        ),
        "zchem_mols_to_sdf": (c_void_p, [POINTER(c_void_p), c_size_t]),
        "zchem_mol_brics": (c_void_p, [c_void_p, c_int, c_uint32]),
        "zchem_mol_recap": (c_void_p, [c_void_p, c_int, c_uint32]),
        "zchem_mol_filter_matches": (c_void_p, [c_void_p, c_int]),
        "zchem_max_min_pick": (c_long, [c_char_p, c_size_t, c_size_t, c_size_t, c_uint32, POINTER(c_uint32)]),
        "zchem_butina_cluster": (
            c_long,
            [c_char_p, c_size_t, c_size_t, c_double, c_int, POINTER(c_uint32), POINTER(c_uint32)],
        ),
        "zchem_mol_mmff_energy": (c_int, [c_void_p, c_int, POINTER(c_double)]),
        "zchem_mol_mmff_optimize": (c_int, [c_void_p, c_int, c_uint32, POINTER(c_double)]),
        "zchem_mol_align": (c_int, [c_void_p, c_void_p, c_int, POINTER(c_double)]),
        "zchem_mol_best_rms": (c_int, [c_void_p, c_void_p, c_int, POINTER(c_double)]),
        "zchem_mols_from_document": (c_long, [c_char_p, c_size_t, c_int, POINTER(POINTER(c_void_p))]),
        "zchem_mol_set_name": (c_int, [c_void_p, c_char_p, c_size_t]),
        "zchem_mol_name": (c_char_p, [c_void_p]),
        "zchem_mol_set_prop": (c_int, [c_void_p, c_char_p, c_size_t, c_char_p, c_size_t]),
        "zchem_mol_num_props": (c_size_t, [c_void_p]),
        "zchem_mol_prop_name": (c_char_p, [c_void_p, c_size_t]),
        "zchem_mol_prop_value": (c_char_p, [c_void_p, c_size_t]),
        "zchem_mol_clear_props": (None, [c_void_p]),
        "zchem_inchi_available": (c_int, []),
        "zchem_inchi_library_version": (c_void_p, []),
        "zchem_mol_to_inchi": (c_void_p, [c_void_p, c_char_p]),
        "zchem_mol_to_inchikey": (c_void_p, [c_void_p, c_char_p]),
        "zchem_inchi_to_key": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_from_inchi": (c_void_p, [c_char_p, c_size_t]),
        "zchem_mol_molhash": (c_void_p, [c_void_p, c_int, c_int]),
        "zchem_mol_reghash": (c_void_p, [c_void_p, c_int, c_int, c_char_p]),
        "zchem_mol_reghash_layers": (c_void_p, [c_void_p, c_int, c_char_p]),
        "zchem_mol_stereoisomers": (c_long, [c_void_p, c_int, c_uint32, POINTER(POINTER(c_void_p))]),
        "zchem_mol_stereoisomer_count": (c_int, [c_void_p, c_int, POINTER(c_uint64)]),
        "zchem_mol_protonation_states": (
            c_void_p,
            [c_void_p, c_double, c_double, c_double, c_uint32, POINTER(c_int)],
        ),
        "zchem_mol_resonance_structures": (c_long, [c_void_p, c_int, c_uint32, POINTER(POINTER(c_void_p))]),
        "zchem_mol_to_selfies": (c_void_p, [c_void_p]),
        "zchem_mol_from_selfies": (c_void_p, [c_char_p, c_size_t]),
        "zchem_smiles_to_deepsmiles": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_deepsmiles_to_smiles": (c_void_p, [c_char_p, c_size_t, c_int]),
        "zchem_rgroup_decompose": (
            c_long,
            [
                c_char_p,
                c_size_t,
                c_int,
                POINTER(c_void_p),
                c_size_t,
                POINTER(c_void_p),
                POINTER(POINTER(c_uint32)),
            ],
        ),
        "zchem_mol_mmpa": (c_void_p, [c_void_p, c_uint32, c_uint32, c_uint32, c_char_p]),
        "zchem_descriptors3d_count": (c_size_t, []),
        "zchem_descriptors3d_name": (c_char_p, [c_size_t]),
        "zchem_mol_descriptors3d": (c_int, [c_void_p, c_int, POINTER(c_double)]),
        "zchem_descriptor_vector_size": (c_size_t, [c_int]),
        "zchem_mol_descriptor_vector": (c_int, [c_void_p, c_int, POINTER(c_double)]),
        "zchem_mol_coulomb_matrix": (c_long, [c_void_p, POINTER(POINTER(c_double))]),
        "zchem_mol_sasa": (c_int, [c_void_p, c_double, c_uint32, POINTER(c_double), POINTER(c_double)]),
        "zchem_mol_dclv": (c_int, [c_void_p, c_double, POINTER(c_double)]),
        "zchem_mol_usr": (c_int, [c_void_p, POINTER(c_double)]),
        "zchem_mol_usrcat": (c_int, [c_void_p, POINTER(c_double)]),
        "zchem_usr_score": (
            c_int,
            [POINTER(c_double), POINTER(c_double), c_size_t, POINTER(c_double), POINTER(c_double)],
        ),
        "zchem_shape_distance": (c_int, [c_void_p, c_void_p, c_int, c_int, c_double, c_double, POINTER(c_double)]),
        "zchem_mol_tfd": (c_int, [c_void_p, c_void_p, c_int, POINTER(c_double)]),
        "zchem_mol_o3a": (c_int, [c_void_p, c_void_p, c_int, POINTER(c_double), POINTER(c_double)]),
        "zchem_rascal_mces": (
            c_void_p,
            [c_void_p, c_void_p, c_int, c_double, c_uint64, POINTER(c_double), POINTER(c_int)],
        ),
        "zchem_fraggle_similarity": (c_int, [c_void_p, c_void_p, c_double, POINTER(c_double), POINTER(c_void_p)]),
        "zchem_mol_scaffold_tree": (c_void_p, [c_void_p, c_int]),
        "zchem_scaffold_network": (
            c_long,
            [POINTER(c_void_p), c_size_t, c_int, POINTER(c_void_p), POINTER(c_void_p)],
        ),
        "zchem_molzip": (c_void_p, [POINTER(c_void_p), c_size_t, c_int]),
        "zchem_enumerate": (c_long, [c_char_p, c_size_t, c_int, c_uint32, POINTER(POINTER(c_void_p))]),
        "zchem_mol_abbreviate": (c_int, [c_void_p, c_int, c_double]),
        "zchem_reaction_template": (c_void_p, [c_char_p, c_size_t]),
        "zchem_retro_run": (c_void_p, [c_char_p, c_size_t, c_char_p, c_size_t]),
        "zchem_featurizer_new": (c_void_p, [c_char_p, c_size_t]),
        "zchem_featurizer_free": (None, [c_void_p]),
        "zchem_featurizer_columns": (c_size_t, [c_void_p]),
        "zchem_featurizer_all_bits": (c_int, [c_void_p]),
        "zchem_featurizer_column_names": (c_void_p, [c_void_p]),
        "zchem_featurizer_compute": (c_int, [c_void_p, c_void_p, POINTER(c_double)]),
        "zchem_mol_resonance_structures_limited": (
            c_long,
            [c_void_p, c_int, c_uint32, c_uint64, POINTER(c_int), POINTER(POINTER(c_void_p))],
        ),
        "zchem_sublib_new": (c_void_p, [c_int]),
        "zchem_sublib_free": (None, [c_void_p]),
        "zchem_sublib_size": (c_size_t, [c_void_p]),
        "zchem_sublib_add": (c_long, [c_void_p, c_void_p, c_char_p]),
        "zchem_sublib_mol": (c_void_p, [c_void_p, c_size_t]),
        "zchem_sublib_label": (c_void_p, [c_void_p, c_size_t]),
        "zchem_sublib_matches": (c_long, [c_void_p, c_void_p, c_int, c_size_t, POINTER(POINTER(c_uint32))]),
        "zchem_sublib_to_bytes": (c_void_p, [c_void_p, POINTER(c_size_t)]),
        "zchem_sublib_from_bytes": (c_void_p, [c_char_p, c_size_t]),
        "zchem_rascal_cluster": (c_void_p, [POINTER(c_void_p), c_size_t, c_int, c_double]),
        "zchem_mol_embed_multiple": (
            c_long,
            [c_void_p, c_uint64, c_uint32, c_double, c_int, POINTER(POINTER(c_void_p)), POINTER(POINTER(c_double))],
        ),
        "zchem_conformer_rmsd_matrix": (c_int, [POINTER(c_void_p), c_size_t, c_int, POINTER(c_double)]),
        "zchem_conformer_tfd_matrix": (c_int, [POINTER(c_void_p), c_size_t, c_int, POINTER(c_double)]),
        "zchem_cluster_distances": (
            c_long,
            [POINTER(c_double), c_size_t, c_double, c_int, POINTER(c_uint32), POINTER(c_uint32)],
        ),
        "zchem_mol_features": (c_void_p, [c_void_p, c_char_p]),
        "zchem_mol_pharmacophore_matches": (
            c_void_p,
            [c_void_p, c_char_p, POINTER(c_double), c_size_t, c_int, c_size_t],
        ),
        "zchem_featmap_score": (c_int, [c_void_p, c_void_p, c_int, POINTER(c_double)]),
        "zchem_split": (
            c_int,
            [
                POINTER(c_void_p),
                c_size_t,
                c_int,
                c_int,
                POINTER(c_double),
                c_size_t,
                c_uint64,
                c_uint32,
                POINTER(c_uint32),
                POINTER(c_double),
                POINTER(c_uint8),
            ],
        ),
    }
    for name, (restype, argtypes) in signatures.items():
        function = getattr(lib, name)
        function.restype = restype
        function.argtypes = argtypes
    return lib


lib = _load()


def last_error() -> str:
    return lib.zchem_last_error().decode("utf-8", "replace")


def take_string(pointer: int | None) -> str:
    """Copies a string the library returned and frees it; raises if the call failed."""
    if not pointer:
        raise ZchemError(last_error())
    try:
        return ctypes.string_at(pointer).decode("utf-8")
    finally:
        lib.zchem_free(pointer)
