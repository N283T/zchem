import math
import pickle

import pytest

import zchem
from zchem import Descriptor, FingerprintType, Mol, Query, Reaction, ZchemError

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


def test_smiles_round_trip() -> None:
    mol = Mol.from_smiles("OC(=O)c1ccccc1OC(C)=O")
    assert mol.to_smiles() == ASPIRIN
    assert mol.to_smiles(canonical=False).startswith("OC(=O)")
    assert Mol.from_smiles("F/C=C/F").to_smiles(isomeric=False) == "FC=CF"
    assert repr(mol) == f"zchem.Mol({ASPIRIN!r})"
    assert zchem.__version__


def test_invalid_input_raises() -> None:
    with pytest.raises(ZchemError, match="SMILES"):
        Mol.from_smiles("C1CC")
    with pytest.raises(ZchemError, match="valence"):
        Mol.from_smiles("C(C)(C)(C)(C)C")
    with pytest.raises(ZchemError, match="SMARTS"):
        Query.from_smarts("[C")
    with pytest.raises(ZchemError):
        Mol.from_bytes(b"not a molecule")
    with pytest.raises(IndexError):
        Mol.from_smiles("C").atom(5)


def test_atoms_and_bonds() -> None:
    mol = Mol.from_smiles("[13CH3][N+](C)(C)c1ccccc1")
    assert (mol.num_atoms, mol.num_bonds) == (10, 10)
    first = mol.atom(0)
    assert (first.atomic_num, first.isotope, first.hydrogens, first.degree) == (6, 13, 3, 1)
    assert mol.atom(1).formal_charge == 1
    assert sum(a.is_aromatic for a in mol.atoms()) == 6
    assert {b.order for b in mol.bonds()} == {zchem.BondOrder.SINGLE, zchem.BondOrder.AROMATIC}


def test_equality_and_hash() -> None:
    assert Mol.from_smiles("OCC") == Mol.from_smiles("CCO")
    assert Mol.from_smiles("OCC") != Mol.from_smiles("CCN")
    assert len({Mol.from_smiles(s) for s in ["OCC", "CCO", "C(O)C", "CCN"]}) == 2


def test_binary_and_pickle() -> None:
    mol = Mol.from_smiles("C[C@H](N)C(=O)O")
    assert Mol.from_bytes(mol.to_bytes()) == mol
    assert pickle.loads(pickle.dumps(mol)).to_smiles() == mol.to_smiles()
    assert mol.copy() == mol


def test_molblock_and_coords() -> None:
    mol = Mol.from_smiles("C[C@H](N)C(=O)O")
    assert mol.coords() is None
    block = mol.to_molblock()
    assert "V2000" in block
    back = Mol.from_molblock(block)
    assert back == mol
    points, is_3d = back.coords() or ([], True)
    assert len(points) == back.num_atoms and not is_3d
    assert "V3000" in mol.to_molblock(v3000=True)
    mol.compute_2d_coords()
    assert mol.coords() is not None


def test_descriptors() -> None:
    mol = Mol.from_smiles(ASPIRIN)
    assert mol.formula == "C9H8O4"
    assert mol.descriptor(Descriptor.MOL_WEIGHT) == pytest.approx(180.159, abs=1e-3)
    assert mol.descriptor(Descriptor.CRIPPEN_LOGP) == pytest.approx(1.3101, abs=1e-4)
    assert mol.descriptor(Descriptor.TPSA) == pytest.approx(63.6, abs=1e-2)
    assert mol.descriptor(Descriptor.HBOND_ACCEPTORS) == 3
    assert isinstance(mol.descriptor(Descriptor.RINGS), int)
    everything = mol.descriptors()
    assert everything["formula"] == "C9H8O4" and everything["rotatable_bonds"] == 2


def test_cip_labels() -> None:
    atoms, bonds = Mol.from_smiles("C[C@H](N)C(=O)O").cip_labels()
    assert atoms == {1: "S"} and bonds == {}
    _, bonds = Mol.from_smiles("F/C=C/Cl").cip_labels()
    assert list(bonds.values()) == ["E"]


def test_substructure() -> None:
    mol = Mol.from_smiles("OCCO")
    query = Query.from_smarts("[OH]C")
    assert query.num_atoms == 2
    assert mol.has_substruct_match(query)
    assert mol.substruct_matches(query) == [(0, 1), (3, 2)]
    assert mol.substruct_matches(query, max_matches=1) == [(0, 1)]
    assert mol.substruct_matches(Query.from_smarts("N")) == []
    assert mol.has_substruct_match(Mol.from_smiles("CO"))
    assert len(Mol.from_smiles("c1ccccc1").substruct_matches(Query.from_smarts("c:c"), uniquify=False)) == 12

    l_ala, d_ala = Mol.from_smiles("N[C@@H](C)C(=O)O"), Mol.from_smiles("N[C@H](C)C(=O)O")
    assert l_ala.has_substruct_match(d_ala)
    assert not l_ala.has_substruct_match(d_ala, use_chirality=True)


def test_fingerprints() -> None:
    aspirin, salicylic = Mol.from_smiles(ASPIRIN), Mol.from_smiles("OC(=O)c1ccccc1O")
    a, b = aspirin.fingerprint(), salicylic.fingerprint()
    assert len(a) == 2048 and a.popcount() == 24 and len(a.on_bits()) == 24
    assert a.tanimoto(b) == pytest.approx(0.4483, abs=1e-4)
    assert a.dice(b) == pytest.approx(0.6190, abs=1e-4)
    assert a.tanimoto(a) == 1.0
    assert len(aspirin.fingerprint(FingerprintType.MACCS)) == 168
    assert len(aspirin.fingerprint(radius=3, n_bits=512)) == 512
    assert bytes.fromhex(a.hex()) == a.data
    with pytest.raises(ValueError):
        a.tanimoto(aspirin.fingerprint(n_bits=512))
    with pytest.raises(ValueError):
        aspirin.fingerprint(n_bits=0)


def test_screening() -> None:
    acid = Query.from_smarts("c1ccccc1C(=O)[OH]")
    screen = acid.screen()
    assert screen.is_subset_of(Mol.from_smiles(ASPIRIN).fingerprint(FingerprintType.PATTERN))
    assert not screen.is_subset_of(Mol.from_smiles("c1ccccc1").fingerprint(FingerprintType.PATTERN))


def test_rdkit_dialect() -> None:
    smiles = "C[S@+]1CCC(C)C1"
    assert Mol.from_smiles(smiles) != Mol.from_smiles(smiles, rdkit_dialect=True)


def test_standardize() -> None:
    salt = Mol.from_smiles("CC(=O)[O-].[Na+].O")
    assert sorted(f.to_smiles() for f in salt.fragments()) == ["CC([O-])=O", "O", "[Na+]"]
    assert salt.largest_fragment().to_smiles() == "CC([O-])=O"
    assert salt.charge_parent().to_smiles() == "CC(=O)O"
    assert Mol.from_smiles("").fragments() == []

    zwitterion = Mol.from_smiles("[NH3+][C@@H](C)C(=O)[O-]")
    neutral = zwitterion.uncharge()
    assert neutral.to_smiles() == "C[C@H](N)C(=O)O"
    neutral.remove_stereo()
    assert neutral.to_smiles() == "CC(N)C(=O)O"
    betaine = Mol.from_smiles("C[N+](C)(C)CC(=O)[O-]")
    assert betaine.uncharge() == betaine
    assert betaine.uncharge(force=True).to_smiles() == "C[N+](C)(C)CC(=O)O"

    labelled = Mol.from_smiles("[13CH3]O")
    labelled.remove_isotopes()
    assert labelled.to_smiles() == "CO"


def test_standardize_pipeline() -> None:
    salt = Mol.from_smiles("CC(=O)O[Na].O")
    assert salt.cleanup().to_smiles() == "CC([O-])=O.O.[Na+]"
    assert salt.disconnect_metals().to_smiles() == "CC([O-])=O.O.[Na+]"
    assert salt.cleanup().remove_fragments().to_smiles() == "CC([O-])=O"
    assert salt.parent("fragment").to_smiles() == "CC([O-])=O"
    assert salt.parent("charge").to_smiles() == "CC(=O)O"
    assert salt.parent("fragment", skip_standardize=True).to_smiles() == "CC(=O)[O][Na]"
    labelled = Mol.from_smiles("[13CH3][C@H](N)C(=O)[O-].[Na+]")
    assert labelled.parent("super").to_smiles() == "CC(N)C(=O)O"
    with pytest.raises(ValueError, match="unknown parent"):
        salt.parent("grand")
    acid = Mol.from_smiles("C1=C(C=CC(=C1)[S]([O-])=O)[S](O)(=O)=O")
    assert acid.reionize().to_smiles() == "[O-]S(=O)(=O)c1ccc(cc1)S(=O)O"

    pyridinol = Mol.from_smiles("Oc1ccccn1")
    assert pyridinol.canonical_tautomer().to_smiles() == "O=c1cccc[nH]1"
    tautomers = [t.to_smiles() for t in pyridinol.tautomers()]
    assert tautomers == sorted(tautomers)
    assert {"O=c1cccc[nH]1", "Oc1ccccn1"} <= set(tautomers)


def test_embed_and_uff() -> None:
    alanine = Mol.from_smiles("C[C@H](N)C(=O)O")
    conformer = alanine.embed(seed=7)
    assert conformer.num_atoms == 13
    coords = conformer.coords()
    assert coords is not None
    assert coords[1]
    assert coords == alanine.embed(seed=7).coords()
    energy = conformer.uff_energy()
    converged, relaxed = conformer.uff_optimize()
    assert converged
    assert relaxed <= energy + 1e-6
    assert Mol.from_molblock(conformer.to_molblock()).to_smiles() == "C[C@H](N)C(=O)O"
    rough = alanine.embed(seed=7, optimize=False)
    assert rough.uff_energy() > relaxed
    with pytest.raises(ZchemError, match="3D"):
        alanine.uff_energy()
    alanine.add_hs()
    assert alanine.num_atoms == 13


def test_mcs() -> None:
    mols = [Mol.from_smiles(s) for s in ("c1ccccc1CCO", "c1ccccc1CCN", "OC(=O)CCc1ccccc1")]
    found = zchem.find_mcs(mols)
    assert (found.num_atoms, found.num_bonds, found.canceled) == (8, 8, False)
    query = found.query
    assert query is not None
    assert all(m.has_substruct_match(query) for m in mols)
    assert zchem.find_mcs(reversed(mols)).smarts == found.smarts
    assert zchem.find_mcs(mols[:2], atom_compare="any").num_atoms == 9
    nothing = zchem.find_mcs([Mol.from_smiles("O"), Mol.from_smiles("N")])
    assert nothing.smarts == ""
    assert nothing.query is None
    with pytest.raises(ZchemError, match="two"):
        zchem.find_mcs(mols[:1])
    with pytest.raises(ValueError, match="unknown comparison"):
        zchem.find_mcs(mols, atom_compare="colour")


def test_svg() -> None:
    mol = Mol.from_smiles(ASPIRIN)
    svg = mol.to_svg()
    assert svg.startswith("<svg ") and svg.rstrip().endswith("</svg>") and "<circle" not in svg
    match = mol.substruct_matches(Query.from_smarts("C(=O)[OH]"))[0]
    assert mol.to_svg(highlight=match).count("<circle") == 3
    assert mol._repr_svg_() == svg
    assert mol.coords() is None


def test_scaffold_and_more_descriptors() -> None:
    drug = Mol.from_smiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    assert drug.murcko_scaffold().to_smiles() == "c1ccccc1"
    assert drug.murcko_scaffold(generic=True).to_smiles() == "C1CCCCC1"
    aspirin = Mol.from_smiles(ASPIRIN)
    assert aspirin.descriptor(Descriptor.QED) == pytest.approx(0.5501, abs=1e-4)
    assert aspirin.descriptor(Descriptor.BERTZ_CT) == pytest.approx(343.2229, abs=1e-3)
    assert aspirin.descriptor(Descriptor.AMIDE_BONDS) == 0


def test_more_fingerprints() -> None:
    aspirin = Mol.from_smiles(ASPIRIN)
    for kind in (FingerprintType.ATOM_PAIR, FingerprintType.TORSION, FingerprintType.FEATURE_MORGAN):
        assert aspirin.fingerprint(kind).popcount() > 0
    alanine = Mol.from_smiles("C[C@H](N)C(=O)O")
    assert alanine.fingerprint() != alanine.fingerprint(chirality=True)
    assert alanine.fingerprint(chirality=True) != Mol.from_smiles("C[C@@H](N)C(=O)O").fingerprint(chirality=True)


def test_reactions() -> None:
    coupling = Reaction("[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]")
    assert (coupling.num_reactants, coupling.num_products) == (2, 1)
    acid, amine = Mol.from_smiles("CC(=O)O"), Mol.from_smiles("CCN")
    assert [[p.to_smiles() for p in products] for products in coupling.run(acid, amine)] == [["CCNC(C)=O"]]
    assert coupling.run(acid, acid) == []
    with pytest.raises(ValueError):
        coupling.run(acid)
    with pytest.raises(ZchemError, match="reaction"):
        Reaction("CC")
    chlorination = Reaction("[C:1][OH]>>[C:1]Cl")
    assert sorted(p[0].to_smiles() for p in chlorination.run(Mol.from_smiles("OCC(O)CO"))) == [
        "OCC(Cl)CO",
        "OCC(O)CCl",
        "OCC(O)CCl",
    ]


def test_normalize_and_cxsmiles() -> None:
    assert Mol.from_smiles("CN(=O)=O").normalize().to_smiles() == "C[N+]([O-])=O"
    racemate = Mol.from_smiles("C[C@H](N)C(=O)O |&1:1|")
    assert racemate.to_smiles(cx=True).endswith("|&1:1|")
    assert "|" not in racemate.to_smiles()
    assert racemate != Mol.from_smiles("C[C@H](N)C(=O)O")
    assert Mol.from_smiles(racemate.to_smiles(cx=True)).to_smiles(cx=True) == racemate.to_smiles(cx=True)
    drawn = Mol.from_molblock(Mol.from_smiles("CO").to_molblock())
    back = Mol.from_smiles(drawn.to_smiles(coords=True))
    assert back.coords() is not None


def test_mordred() -> None:
    names = zchem.mordred_names()
    assert len(names) == 1613 and names[0] == "ABC"
    values = Mol.from_smiles(ASPIRIN).mordred()
    assert list(values) == names
    assert values["ABC"] == pytest.approx(9.549067125350073)
    assert values["nAcid"] == 1.0
    lone = Mol.from_smiles("[Na+]").mordred()
    assert any(math.isnan(v) for v in lone.values())  # some are missing for a single atom


@pytest.mark.parametrize("fmt", ["mrv", "pdb", "xyz", "mol2"])
def test_file_formats_round_trip(fmt: str) -> None:
    conformer = Mol.from_smiles("C[C@H](N)C(=O)O").embed(seed=42)
    text = getattr(conformer, f"to_{fmt}")()
    back = getattr(Mol, f"from_{fmt}")(text)
    assert back.to_smiles() == "C[C@H](N)C(=O)O"


def test_format_errors() -> None:
    mol = Mol.from_smiles("CCO")
    with pytest.raises(ZchemError, match="coordinates"):
        mol.to_xyz()
    assert "<cml" in mol.to_mrv()
    with pytest.raises(ZchemError, match="MRV"):
        Mol.from_mrv("not xml")


def test_sdf_round_trip_and_skipping() -> None:
    text = zchem.write_sdf([Mol.from_smiles("CCO"), Mol.from_smiles("c1ccccc1")])
    mols, skipped = zchem.read_sdf(text)
    assert [m.to_smiles() for m in mols] == ["CCO", "c1ccccc1"] and skipped == 0
    broken = text + "broken\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n$$$$\n"
    with pytest.raises(ZchemError, match="record 3"):
        zchem.read_sdf(broken)
    mols, skipped = zchem.read_sdf(broken, skip_bad=True)
    assert len(mols) == 2 and skipped == 1
    assert zchem.read_sdf("") == ([], 0)


def test_brics_and_recap() -> None:
    mol = Mol.from_smiles("CCOc1ccc(CC(=O)NC)cc1")
    leaves = mol.brics()
    assert leaves == sorted(leaves) and len(leaves) > 1 and any("[" in s and "*" in s for s in leaves)
    assert set(leaves) < set(mol.brics(all_nodes=True))
    assert Mol.from_smiles("CC").brics() == ["CC"]
    assert Mol.from_smiles("CCC(=O)NCC").recap() != []
    assert Mol.from_smiles("CC").recap() == []
    assert len(Mol.from_smiles("CCC(=O)NCC").recap(all_children=True)) >= len(Mol.from_smiles("CCC(=O)NCC").recap())


def test_filter_catalogs() -> None:
    rhodanine = Mol.from_smiles("O=C1C(=Cc2ccccc2)SC(=S)N1")
    hits = rhodanine.filter_matches(zchem.FilterSet.PAINS)
    assert hits and all(set_name.startswith("PAINS_") for set_name, _ in hits)
    assert Mol.from_smiles("CCO").filter_matches(zchem.FilterSet.PAINS) == []
    assert rhodanine.filter_matches(zchem.FilterSet.ALL) != []
    assert rhodanine.filter_matches(zchem.FilterSet(0)) == []
    assert zchem.FilterSet.PAINS == zchem.FilterSet.PAINS_A | zchem.FilterSet.PAINS_B | zchem.FilterSet.PAINS_C


def test_picking_and_clustering() -> None:
    smiles = ["CCCCCC", "CCCCCCC", "CCCCCCCC", "c1ccccc1", "c1ccccc1C", "c1ccccc1CC"]
    fps = [Mol.from_smiles(s).fingerprint(n_bits=1024) for s in smiles]
    picks = zchem.max_min_pick(fps, 3, seed=7)
    assert len(set(picks)) == 3 and (picks[0] < 3) != (picks[1] < 3)
    assert zchem.max_min_pick(fps, 3, seed=7) == picks
    clusters = zchem.butina_cluster(fps, 0.8)
    assert sorted(sorted(c) for c in clusters) == [[0, 1, 2], [3, 4, 5]]
    assert len(zchem.butina_cluster(fps, 0.0, reordering=True)) == 5
    assert zchem.butina_cluster([], 0.5) == []
    with pytest.raises(ZchemError):
        zchem.max_min_pick(fps, 7)
    with pytest.raises(ValueError):
        zchem.max_min_pick([fps[0], Mol.from_smiles("C").fingerprint(n_bits=512)], 1)


def test_mmff_and_alignment() -> None:
    mol = Mol.from_smiles("OCCc1ccccc1")
    conformer = mol.embed(seed=42)
    before = conformer.mmff_energy()
    assert conformer.mmff_energy(variant="mmff94s") == conformer.mmff_energy(variant="MMFF94s")
    converged, after = conformer.mmff_optimize(max_iterations=500)
    assert converged and after <= before + 1e-6
    with pytest.raises(ValueError, match="variant"):
        conformer.mmff_energy(variant="mmff")
    with pytest.raises(ZchemError, match="3D"):
        mol.mmff_energy()

    other = mol.embed(seed=7)
    rms = other.best_rms(conformer)
    assert 0 <= rms < 3
    assert conformer.best_rms(conformer) < 1e-6
    assert other.align_to(conformer) == pytest.approx(rms)
    assert other.best_rms(conformer) == pytest.approx(rms, abs=1e-6)
    with pytest.raises(ZchemError, match="coordinates"):
        mol.best_rms(conformer)
    ring = Mol.from_smiles("c1ccccc1").embed(seed=1)
    assert ring.best_rms(conformer, heavy_atoms_only=True) >= 0
