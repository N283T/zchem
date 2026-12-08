import math
import pickle
from collections.abc import Hashable

import pytest

import zchem
from zchem import Descriptor, Fingerprint, FingerprintType, Mol, Query, Reaction, ZchemError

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


def test_equality() -> None:
    assert Mol.from_smiles("OCC") == Mol.from_smiles("CCO")
    assert Mol.from_smiles("OCC") != Mol.from_smiles("CCN")
    assert Mol.from_smiles("CCO") != "CCO"


def test_mol_is_not_hashable() -> None:
    # A molecule changes in place, so it must not be a dictionary key (issue 170).
    mol = Mol.from_smiles("[13CH4]")
    assert Mol.__hash__ is None and not isinstance(mol, Hashable)
    with pytest.raises(TypeError, match="unhashable"):
        hash(mol)
    with pytest.raises(TypeError, match="unhashable"):
        dict.fromkeys([mol], "value")
    with pytest.raises(TypeError, match="unhashable"):
        set().add(mol)
    # The text equality is defined on is the key.
    mols = [Mol.from_smiles(s) for s in ["OCC", "CCO", "C(O)C", "CCN"]]
    assert len({m.to_smiles(cx=True) for m in mols}) == 2
    table = {mol.to_smiles(cx=True): "value"}
    mol.remove_isotopes()
    assert mol.to_smiles(cx=True) not in table and mol == Mol.from_smiles("C")
    for a in mols:
        for b in mols:
            assert (a == b) == (a.to_smiles(cx=True) == b.to_smiles(cx=True))
    # Enhanced stereo groups are part of equality and of the key.
    racemic, either = Mol.from_smiles("C[C@H](N)O |&1:1|"), Mol.from_smiles("C[C@H](N)O |o1:1|")
    assert racemic != either and racemic.to_smiles(cx=True) != either.to_smiles(cx=True)
    stereo = Mol.from_smiles("C[C@H](N)O")
    key = stereo.to_smiles(cx=True)
    stereo.remove_stereo()
    assert stereo.to_smiles(cx=True) != key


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
    assert len(aspirin.fingerprint(FingerprintType.MACCS)) == 167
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
    # Atoms piled on one point: a failed minimization raises.
    atoms = [f"    0.0000    0.0000    0.0000 {e}   0  0  0  0  0  0  0  0  0  0  0  0" for e in "CCO"]
    header = ["", "  zchem             3D", "", "  3  2  0  0  0  0  0  0  0  0999 V2000"]
    piled = Mol.from_molblock("\n".join([*header, *atoms, "  1  2  1  0", "  2  3  1  0", "M  END", ""]))
    with pytest.raises(ZchemError, match="no descent direction"):
        piled.uff_optimize()
    with pytest.raises(ZchemError, match="MMFF optimization failed"):
        piled.mmff_optimize()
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
    # Count simulation needs at least 5 bits.
    for kind in (FingerprintType.ATOM_PAIR, FingerprintType.TORSION):
        with pytest.raises(ZchemError, match="at least 5 bits"):
            aspirin.fingerprint(kind, n_bits=4)
        assert aspirin.fingerprint(kind, n_bits=5).popcount() > 0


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


def test_mol2_wide_coordinates_stay_apart() -> None:
    # Issue 179: the coordinates were written as -12345.0000-23456.0000.
    mol = Mol.from_smiles("CC |(-12345,-23456,;-12346,-23457,)|")
    text = mol.to_mol2()
    assert " -12345.0000 -23456.0000 " in text
    back = Mol.from_mol2(text)
    assert back.to_smiles() == "CC"
    placed = back.coords()
    assert placed is not None
    assert [c[:2] for c in placed[0]] == [(-12345.0, -23456.0), (-12346.0, -23457.0)]


def test_pdb_conect_after_the_last_model() -> None:
    # Issue 180: connectivity is given once, after the last ENDMDL. The
    # atoms are 3 A apart, so only the CONECT record can bond them.
    atoms = (
        "HETATM    1  C1  UNL     1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  O1  UNL     1       3.000   0.000   0.000  1.00  0.00           O\n"
    )
    models = f"MODEL        1\n{atoms}ENDMDL\nMODEL        2\n{atoms}ENDMDL\n"
    assert Mol.from_pdb(models + "END\n").to_smiles() == "C.O"
    assert Mol.from_pdb(models + "CONECT    1    2\nEND\n").to_smiles() == "CO"
    assert Mol.from_pdb(models + "CONECT    1    2    2\nCONECT    2    1    1\nEND\n").to_smiles() == "C=O"
    # Records after END belong to the next entry of the file.
    assert Mol.from_pdb(models + "END\n" + atoms + "CONECT    1    2\nEND\n").to_smiles() == "C.O"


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


def test_fingerprint_bit_counts() -> None:
    # The number of bits, not of bytes, is the size of a fingerprint (issue 171).
    mol = Mol.from_smiles("CCO")
    seven, eight = mol.fingerprint(n_bits=7), mol.fingerprint(n_bits=8)
    assert (len(seven), seven.n_bits, len(seven.data)) == (7, 7, 1)
    assert (len(eight), eight.n_bits, len(eight.data)) == (8, 8, 1)
    assert seven != eight
    for a, b in [(seven, eight), (eight, seven)]:
        for compare in (a.tanimoto, a.dice, a.is_subset_of):
            with pytest.raises(ValueError, match=f"different sizes \\({len(a)} and {len(b)} bits\\)"):
                compare(b)
    assert seven.tanimoto(seven) == 1.0 and seven.is_subset_of(seven)
    with pytest.raises(ValueError, match="7 bits, and 8 at index 1"):
        zchem.max_min_pick([seven, eight], 1)
    with pytest.raises(ValueError, match="8 bits, and 7 at index 2"):
        zchem.butina_cluster([eight, eight, seven], 0.5)
    assert [sorted(c) for c in zchem.butina_cluster([seven, seven], 0.5)] == [[0, 1]]

    # Padding bits are not bits: no index reaches them and none is ever set.
    assert list(seven) == [seven[i] for i in range(7)] and len(list(seven)) == 7
    assert seven.on_bits() == [i for i in range(7) if seven[i]] and len(seven.on_bits()) == seven.popcount() > 0
    assert seven[-1] == seven[6] and seven[-7] == seven[0]
    for index in (7, 8, -8, 100):
        with pytest.raises(IndexError):
            seven[index]
    with pytest.raises(TypeError):
        seven[1.0]  # ty: ignore[invalid-argument-type]
    assert seven.data[0] & 0x80 == 0

    keys = mol.fingerprint(FingerprintType.MACCS)
    assert (len(keys), len(keys.data), len(list(keys))) == (167, 21, 167)
    assert keys.data[20] & 0x80 == 0 and max(keys.on_bits()) < 167
    with pytest.raises(IndexError):
        keys[167]
    with pytest.raises(ValueError, match="167 and 168 bits"):
        keys.tanimoto(mol.fingerprint(n_bits=168))
    assert mol.fingerprint(FingerprintType.MACCS, n_bits=64) == keys  # n_bits is not used

    for kind in FingerprintType:
        for n_bits in (61, 64, 2048):
            fp = mol.fingerprint(kind, n_bits=n_bits)
            expected = 167 if kind == FingerprintType.MACCS else n_bits
            assert len(fp) == expected and len(fp.data) == (expected + 7) // 8
            assert all(i < expected for i in fp.on_bits()) and len(fp.on_bits()) == fp.popcount()
    assert len(Query.from_smarts("CO").screen(n_bits=61)) == 61
    with pytest.raises(ValueError, match="61 and 64 bits"):
        Query.from_smarts("CO").screen(n_bits=61).is_subset_of(mol.fingerprint(FingerprintType.PATTERN, n_bits=64))

    # A fingerprint built by hand follows the same rules.
    assert Fingerprint(seven.data, 7) == seven and Fingerprint(bytes.fromhex(seven.hex()), 7).tanimoto(seven) == 1.0
    assert len(Fingerprint(b"\x01\x02")) == 16 and Fingerprint(b"") == Fingerprint(b"", 0)
    with pytest.raises(ValueError, match="different sizes"):
        Fingerprint(seven.data).tanimoto(seven)
    with pytest.raises(ValueError, match="bits past the 7"):
        Fingerprint(b"\x80", 7)
    with pytest.raises(ValueError, match="7 bits take 1 bytes, not 2"):
        Fingerprint(b"\x00\x00", 7)
    with pytest.raises(ValueError, match="9 bits take 2 bytes, not 1"):
        Fingerprint(b"\x00", 9)
    with pytest.raises(ValueError, match="non-negative integer"):
        Fingerprint(b"", -2)
    assert pickle.loads(pickle.dumps(keys)) == keys and len(pickle.loads(pickle.dumps(keys))) == 167
    assert len({seven, Fingerprint(seven.data, 7), eight}) == 2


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


def test_3d_descriptors_and_surfaces() -> None:
    flat = Mol.from_smiles("OCCc1ccccc1")
    conformer = flat.embed(seed=42)
    names = zchem.descriptors3d_names()
    assert names[:5] == ["PMI1", "PMI2", "PMI3", "NPR1", "NPR2"] and len(names) == 11
    d = conformer.descriptors3d()
    assert list(d) == names
    assert 0 < d["PMI1"] <= d["PMI2"] <= d["PMI3"]
    assert d["NPR1"] == pytest.approx(d["PMI1"] / d["PMI3"])
    assert conformer.descriptors3d(use_atomic_masses=False)["PMI1"] != d["PMI1"]
    with pytest.raises(ZchemError, match="coordinates"):
        flat.descriptors3d()

    sizes = {"AUTOCORR2D": 192, "AUTOCORR3D": 80, "RDF": 210, "MORSE": 224, "WHIM": 114, "GETAWAY": 273}
    for kind in zchem.DescriptorVector:
        values = conformer.descriptor_vector(kind)
        assert len(values) == sizes[kind.name] and not any(math.isnan(v) for v in values)
    assert len(flat.descriptor_vector(zchem.DescriptorVector.AUTOCORR2D)) == 192
    with pytest.raises(ZchemError, match="coordinates"):
        flat.descriptor_vector(zchem.DescriptorVector.WHIM)
    matrix = conformer.coulomb_matrix()
    assert len(matrix) == conformer.num_atoms and all(len(row) == len(matrix) for row in matrix)
    assert matrix[0][0] == pytest.approx(0.5 * 8**2.4) and matrix[0][1] == matrix[1][0]
    # A molecule without atoms has an empty matrix (this used to free a pointer that was never allocated).
    nothing = zchem.Mol.from_molblock("\n  zchem\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n")
    assert nothing.coulomb_matrix() == []

    area = conformer.sasa()
    assert area.total > 100 and sum(area.atoms) == pytest.approx(area.total)
    assert area.polar + area.apolar == pytest.approx(area.total)
    assert conformer.sasa(probe_radius=0.0).total < area.total
    with pytest.raises(ValueError):
        conformer.sasa(points=0)
    lattice = conformer.dclv()
    assert lattice.surface_area == pytest.approx(area.total, rel=0.1)
    assert lattice.volume > lattice.vdw_volume > 0
    assert lattice.packing_density == pytest.approx(lattice.vdw_volume / lattice.volume)


def test_shape_and_conformer_comparison() -> None:
    flat = Mol.from_smiles("OCCc1ccccc1")
    a = flat.embed(seed=42)
    b = flat.embed(seed=7)
    ua, ub = a.usr(), b.usr()
    assert len(ua) == 12 and zchem.usr_score(ua, ua) == pytest.approx(1.0)
    assert 0 < zchem.usr_score(ua, ub) < 1
    ca, cb = a.usrcat(), b.usrcat()
    assert len(ca) == 60 and ca[:12] == ua
    assert zchem.usr_score(ca, cb, weights=[1, 0, 0, 0, 0]) == pytest.approx(zchem.usr_score(ua, ub))
    with pytest.raises(ValueError):
        zchem.usr_score(ua, ca)
    with pytest.raises(ZchemError):
        zchem.usr_score(ua[:5], ub[:5])
    with pytest.raises(ZchemError, match="coordinates"):
        flat.usr()

    distance = a.shape_tanimoto_distance(b)
    assert a.shape_tanimoto_distance(a) == 0 and 0 < distance <= 1
    assert a.shape_tversky_index(b, 1.0, 1.0) == pytest.approx(1 - distance)
    assert 0 <= a.shape_protrude_distance(b) <= 1
    assert a.shape_protrude_distance(b) <= a.shape_protrude_distance(b, allow_reordering=False) + 1e-12
    assert 0 <= a.shape_tanimoto_distance(b, oriented=True) < 1
    assert a.shape_tanimoto_distance(b, ignore_hs=False) != distance

    assert a.tfd(a) == 0 and 0 <= a.tfd(b) <= 1
    assert a.tfd(b, max_dev="spec", use_weights=False) >= 0
    ring = Mol.from_smiles("c1ccccc1").embed(seed=1)
    with pytest.raises(ZchemError, match="same molecule"):
        a.tfd(ring)
    with pytest.raises(ValueError):
        a.tfd(b, max_dev="most")

    coords = b.coords()
    score, rmsd = b.o3a_align_to(a, move=False)
    assert score > 0 and rmsd >= 0 and b.coords() == coords
    assert b.o3a_align_to(a) == pytest.approx((score, rmsd))
    assert b.coords() != coords and b.shape_tanimoto_distance(a) < distance
    crippen_score, _ = ring.o3a_align_to(a, crippen=True, reflect=True)
    assert crippen_score > 0
    with pytest.raises(ZchemError):
        flat.o3a_align_to(a)


def test_rascal_fraggle_and_scaffolds() -> None:
    amine = Mol.from_smiles("c1ccccc1CCN")
    alcohol = Mol.from_smiles("c1ccccc1CCO")
    found = amine.rascal_mces(alcohol, canonical_order=True)
    assert (found.num_bonds, found.num_atoms, found.timed_out) == (8, 8, False)
    assert found.similarity == pytest.approx(256 / 324)
    assert found.query is not None
    assert amine.has_substruct_match(found.query) and alcohol.has_substruct_match(found.query)
    nothing = amine.rascal_mces(alcohol, similarity_threshold=0.95)
    assert nothing.smarts == "" and nothing.num_bonds == 0 and nothing.query is None
    assert amine.rascal_mces(alcohol, exact_connections_match=True, single_largest_frag=True).num_bonds <= 8

    similarity, part = alcohol.fraggle_similarity(amine)
    assert 0.5 < similarity <= 1 and part is not None and "*" in part
    assert amine.fraggle_similarity(amine)[0] == pytest.approx(1.0)
    assert Mol.from_smiles("CCCCCCCC").fraggle_similarity(amine)[0] < 0.2
    assert amine.fraggle_similarity(Mol.from_smiles("C")) == (0.0, None)

    indole = Mol.from_smiles("c1ccc2[nH]ccc2c1CCc1ccccc1")
    tree = indole.scaffold_tree()
    assert [(level.smiles, level.num_rings) for level in tree] == [
        ("c1cc2c(cccc2[nH]1)CCc1ccccc1", 3),
        ("c1cc2ccccc2[nH]1", 2),
        ("c1cc[nH]c1", 1),
    ]
    assert tree[0].rule == "none" and tree[1].rule == "original rule 03"
    assert Mol.from_smiles("CCO").scaffold_tree(rule7=True) == []

    network = zchem.scaffold_network([indole, amine])
    assert len(network.nodes) == len(network.counts) == len(network.mol_counts) > 4
    assert "c1ccccc1" in network.nodes and network.mol_counts[network.nodes.index("c1ccccc1")] == 2
    kinds = {kind for _, _, kind in network.edges}
    assert {"Fragment", "Generic"} <= kinds
    assert all(0 <= a < len(network.nodes) and 0 <= b < len(network.nodes) for a, b, _ in network.edges)
    plain = zchem.scaffold_network([indole, amine], include_generic_scaffolds=False)
    assert len(plain.nodes) < len(network.nodes) and "Generic" not in {kind for _, _, kind in plain.edges}
    assert zchem.scaffold_network([indole], brics=True).nodes
    with pytest.raises(ZchemError, match="attachment"):
        zchem.scaffold_network(
            [indole], include_scaffolds_with_attachments=False, include_scaffolds_without_attachments=False
        )


def test_building_and_templates() -> None:
    joined = zchem.molzip(Mol.from_smiles("[*:1]CC"), Mol.from_smiles("[*:1]c1ccccc1"))
    assert joined.to_smiles() == "CCc1ccccc1"
    assert zchem.molzip(Mol.from_smiles("C[1*].[1*]O"), label="isotope").to_smiles() == "CO"
    with pytest.raises(ZchemError, match="labels"):
        zchem.molzip(Mol.from_smiles("[*:1]C.[*:1]N.[*:1]O"))
    with pytest.raises(ValueError):
        zchem.molzip(joined, label="colour")

    made = zchem.enumerate_molecules("*C1CCCCC1.CO |m:0:7.8|")
    assert [m.to_smiles() for m in made] == ["OCC1CCCCC1", "COC1CCCCC1"]
    assert zchem.enumerate_molecules("CCO") == []
    assert zchem.enumerate_molecules(Mol.from_smiles("CCO").to_molblock(), molblock=True) == []
    with pytest.raises(ZchemError, match="SMILES"):
        zchem.enumerate_molecules("C1CC")

    fluorinated = Mol.from_smiles("OC1CCC(CC1)C(F)(F)F")
    short = fluorinated.abbreviate()
    assert short.num_atoms == 8 and fluorinated.num_atoms == 11
    assert "$CF3;" in short.to_smiles(cx=True)
    small = Mol.from_smiles("CC(F)(F)F")
    assert small.abbreviate().num_atoms == 5 and small.abbreviate(max_coverage=1.0).num_atoms == 2
    assert Mol.from_smiles("CCO").abbreviate(linkers=True).num_atoms == 3

    template = zchem.extract_template("[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][NH2:6]>>[CH3:1][C:2](=[O:3])[NH:6][CH3:5]")
    assert template.startswith("[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:6]-[C;D1;H3:5]>>")
    assert zchem.retro_run(template, "CNC(C)=O") == ["CC(=O)O.CN"]
    assert zchem.retro_run(template, "CCCC") == []
    with pytest.raises(ZchemError, match="no template"):
        zchem.extract_template("[CH3:1][OH:2]>>[CH3:1][OH:2]")
    with pytest.raises(ZchemError, match="reaction SMILES"):
        zchem.extract_template("CCO")
    with pytest.raises(ZchemError, match="template"):
        zchem.retro_run("CC", "CCO")


def test_featurizer() -> None:
    featurizer = zchem.Featurizer("morgan:radius=2,size=64;maccs;desc")
    assert repr(featurizer) == "zchem.Featurizer('morgan:radius=2,size=64;maccs;desc')"
    columns = featurizer.columns
    assert len(columns) == featurizer.num_columns > 64 + 167
    assert columns[0] == "morgan2_0" and columns[64] == "maccs_0" and not featurizer.all_bits
    aspirin = Mol.from_smiles(ASPIRIN)
    row = featurizer.featurize(aspirin)
    bits = aspirin.fingerprint(FingerprintType.MORGAN, radius=2, n_bits=64)
    assert [i for i, x in enumerate(row[:64]) if x] == bits.on_bits()
    assert sum(1 for x in row[64 : 64 + 167] if x) > 10

    mols = [aspirin, Mol.from_smiles("CCO"), Mol.from_smiles("c1ccccc1")]
    matrix = featurizer.matrix(mols)
    assert matrix.shape == (3, featurizer.num_columns) and matrix.format == "d"
    assert matrix.tolist()[0] == row and matrix.tolist()[1] == featurizer.featurize(mols[1])
    with pytest.raises(ValueError):
        featurizer.matrix([])
    assert zchem.Featurizer("pattern:size=128;maccs").all_bits
    with pytest.raises(ZchemError, match="colours"):
        zchem.Featurizer("morgan;colours")
    with pytest.raises(ZchemError, match="spec"):
        zchem.Featurizer("")


def test_split() -> None:
    smiles = [
        "c1ccccc1C",
        "c1ccccc1CC",
        "c1ccccc1CCC",
        "c1ccccc1O",
        "c1ccccc1N",
        "C1CCCCC1C",
        "C1CCCCC1O",
        "c1ccncc1C",
        "c1ccncc1CC",
        "CCO",
    ]
    mols = [Mol.from_smiles(s) for s in smiles]
    sets = zchem.split(mols, seed=7)
    assert sorted(sets) == [0] * 8 + [1, 2]
    assert zchem.split(mols[::-1], seed=7) == sets[::-1]
    assert zchem.split(mols, seed=8) != sets
    assert zchem.split([Mol.from_smiles(m.to_smiles(canonical=False)) for m in mols], seed=7) == sets

    by_scaffold = zchem.split(mols, method="scaffold", fractions=(0.5, 0.5))
    assert by_scaffold[:5] == [0] * 5 and by_scaffold[5] == by_scaffold[6] != 0 and by_scaffold[7] == by_scaffold[8]
    generic = zchem.split(mols, method="scaffold_balanced", fractions=(0.5, 0.5), seed=3, generic_scaffold=True)
    assert generic[0] == generic[5] == generic[7]
    grouped = zchem.split(mols, method="groups", fractions=(0.5, 0.5), groups=[40] * 4 + [7] * 3 + [900] * 3)
    assert grouped[0] == grouped[3] == 0 and grouped[4] == grouped[6] and grouped[7] == grouped[9]
    classes = [1] * 5 + [0] * 5
    stratified = zchem.split(mols, method="stratified", fractions=(0.5, 0.5), seed=1, groups=classes)
    assert all(2 <= sum(1 for s, c in zip(stratified, classes, strict=True) if c == k and s == 0) <= 3 for k in (0, 1))
    by_time = zchem.split(mols, method="time", fractions=(0.6, 0.2, 0.2), values=range(2010, 2020))
    assert by_time == [0] * 6 + [1, 1, 2, 2]
    assert sorted(zchem.split(mols, folds=5)) == [0, 0, 1, 1, 2, 2, 3, 3, 4, 4]

    with pytest.raises(ZchemError, match="fractions"):
        zchem.split(mols, fractions=(0.5, 0.2))
    with pytest.raises(ZchemError, match="folds"):
        zchem.split(mols, folds=1)
    with pytest.raises(ZchemError, match="value"):
        zchem.split(mols, method="time")
    with pytest.raises(ValueError):
        zchem.split(mols, method="alphabetical")
    with pytest.raises(ValueError):
        zchem.split(mols, method="groups", groups=[1, 2])


def test_substruct_library_and_clusters() -> None:
    smiles = ["c1ccccc1O", "CCO", "c1ccccc1N", "CC(=O)O", "c1ccncc1", "OCCc1ccccc1"]
    library = zchem.SubstructLibrary()
    assert len(library) == 0
    for i, text in enumerate(smiles):
        assert library.add(Mol.from_smiles(text), "ethanol" if i == 1 else "") == i
    assert len(library) == 6
    benzene = Query.from_smarts("c1ccccc1")
    assert library.matches(benzene) == [0, 2, 5]
    assert library.matches(Query.from_smarts("[OH]"), max_results=2) == [0, 1]
    assert library.matches(Mol.from_smiles("I")) == [] and not library.has_match(Query.from_smarts("I"))
    assert library.count_matches(benzene) == 3 and library.has_match(benzene)
    assert library.label(1) == "ethanol" and library.label(0) == ""
    assert library[5].to_smiles() == "OCCc1ccccc1"
    with pytest.raises(IndexError):
        library[6]
    copy = pickle.loads(pickle.dumps(library))
    assert len(copy) == 6 and copy.matches(benzene) == [0, 2, 5] and copy.label(1) == "ethanol"
    with pytest.raises(ZchemError, match="library"):
        zchem.SubstructLibrary.from_bytes(b"not a library")
    as_text = zchem.SubstructLibrary(smiles=True)
    as_text.add(Mol.from_smiles("c1ccccc1O"), "phenol")
    assert as_text.matches(benzene) == [0]

    family = [
        "c1ccccc1CCN",
        "c1ccccc1CCO",
        "c1ccccc1CCC",
        "C1CCCCC1C(=O)OC",
        "C1CCCCC1C(=O)OCC",
        "C1CCCCC1C(=O)NC",
        "S",
    ]
    mols = [Mol.from_smiles(text) for text in family]
    assert zchem.rascal_cluster(mols) == [[0, 1, 2], [3, 4], [5, 6]]
    disjoint = zchem.rascal_cluster(mols, butina=True)
    assert sorted(i for cluster in disjoint for i in cluster) == list(range(7)) and len(disjoint) == 4
    assert zchem.rascal_cluster([]) == []

    phenolate = Mol.from_smiles("[O-]c1ccc(cc1)C=CC=CC=O")
    every = phenolate.resonance_structures()
    assert len(every) > 1 and not every.truncated
    some = phenolate.resonance_structures(max_steps=3)
    assert some.truncated and len(some) <= len(every)
    with pytest.raises(ValueError):
        phenolate.resonance_structures(max_steps=0)


def test_conformer_sets_and_features() -> None:
    flat = Mol.from_smiles("OCCc1ccccc1")
    found = flat.embed_multiple(6, seed=42)
    mols = [m for m, _ in found]
    energies = [e for _, e in found]
    assert 1 < len(found) <= 6 and energies == sorted(energies)
    assert mols[0].coords() == flat.embed_multiple(3, seed=42)[0][0].coords()
    assert len(flat.embed_multiple(6, seed=42, prune_rms=5.0)) == 1

    n = len(mols)
    rmsd = zchem.conformer_rmsd_matrix(mols)
    assert len(rmsd) == n * (n - 1) // 2
    assert rmsd[0] == pytest.approx(mols[1].best_rms(mols[0], heavy_atoms_only=True), abs=1e-6)
    tfd = zchem.conformer_tfd_matrix(mols)
    assert tfd[0] == pytest.approx(mols[1].tfd(mols[0])) and all(0 <= t <= 1 for t in tfd)
    assert zchem.conformer_rmsd_matrix(mols, heavy_atoms_only=False, symmetry=False)[0] >= rmsd[0] - 1e-9
    together = zchem.cluster_distances(rmsd, n, 100.0)
    assert len(together) == 1 and sorted(together[0]) == list(range(n))
    assert len(zchem.cluster_distances(rmsd, n, 0.0)) == n
    assert zchem.cluster_distances([], 0, 1.0) == [] and zchem.conformer_rmsd_matrix([]) == []
    with pytest.raises(ValueError):
        zchem.cluster_distances(rmsd, n + 1, 1.0)
    with pytest.raises(ZchemError, match="coordinates"):
        zchem.conformer_rmsd_matrix([mols[0], flat])

    features = mols[0].features()
    kinds = {(f.family, f.type, f.atoms) for f in features}
    assert ("Donor", "SingleAtomDonor", (0,)) in kinds and ("Aromatic", "Arom6", (3, 4, 5, 6, 7, 8)) in kinds
    assert all(f.position is not None and len(f.position) == 3 for f in features)
    assert flat.features(family="Aromatic") == [zchem.ChemicalFeature("Aromatic", "Arom6", (3, 4, 5, 6, 7, 8), None)]

    ring = ("Aromatic", (3, 4, 5, 6, 7, 8))
    assert mols[0].pharmacophore_matches(["Donor", "Aromatic"]) == [[("Donor", (0,)), ring]]
    assert mols[0].pharmacophore_matches(["Donor", "Aromatic"], {(0, 1): (0.0, 1.0)}) == []
    assert mols[0].pharmacophore_matches(["Donor", "Aromatic"], {(0, 1): (0.0, 20.0)}) == [[("Donor", (0,)), ring]]
    assert flat.pharmacophore_matches(["Donor", "Aromatic"], check_3d=False) == [[("Donor", (0,)), ring]]
    with pytest.raises(ZchemError, match="coordinates"):
        flat.pharmacophore_matches(["Donor", "Aromatic"])
    with pytest.raises(ZchemError, match="Colour"):
        flat.pharmacophore_matches(["Donor", "Colour"], check_3d=False)
    with pytest.raises(ZchemError, match="bound"):
        mols[0].pharmacophore_matches(["Donor", "Aromatic"], {(0, 5): (0.0, 1.0)})

    own = mols[0].featmap_score(mols[0])
    other = mols[1].featmap_score(mols[0])
    assert own > 2 and 0 <= other <= own + 1e-9
    assert mols[1].featmap_score(mols[0], mode="closest") <= other + 1e-9
    with pytest.raises(ValueError):
        mols[1].featmap_score(mols[0], mode="nearest")
    with pytest.raises(ZchemError, match="coordinates"):
        flat.featmap_score(mols[0])


def test_names_and_data_fields() -> None:
    mol = Mol.from_smiles("CCO")
    assert mol.name == "" and mol.props == {}
    mol.name = "ethanol"
    mol.props = {"ID": "E-1", "NOTE": "first\nsecond"}
    mol.set_prop("ID", "E-2")
    assert mol.props == {"ID": "E-2", "NOTE": "first\nsecond"}
    with pytest.raises(ZchemError, match="line break"):
        mol.name = "a\nb"
    with pytest.raises(ZchemError, match="line break"):
        mol.props = {"ok": "1", "bad>name": "2"}
    assert mol.props == {
        "ID": "E-2",
        "NOTE": "first\nsecond",
    }  # a failed assignment changes nothing
    assert mol.copy().name == "ethanol" and mol.copy().props == mol.props

    text = zchem.write_sdf([mol, Mol.from_smiles("c1ccccc1")])
    assert text.startswith("ethanol\n") and "<ID>" in text
    mols, skipped = zchem.read_sdf(text)
    assert skipped == 0 and [m.name for m in mols] == ["ethanol", ""]
    assert mols[0].props == mol.props and mols[1].props == {}
    # Names and fields survive pickling; equality ignores them.
    clone = pickle.loads(pickle.dumps(mol))
    assert clone == mol and clone.name == "ethanol" and clone.props == mol.props


def _sdf_round_trip(props: dict[str, str]) -> dict[str, str]:
    mol = Mol.from_smiles("CCO")
    mol.props = props
    mols, skipped = zchem.read_sdf(zchem.write_sdf([mol, Mol.from_smiles("C")]))
    assert skipped == 0 and len(mols) == 2 and mols[1].props == {}
    return mols[0].props


def test_sdf_values_that_look_like_structure() -> None:
    # A value that only begins with the record delimiter.
    for value in ("$$$$100", "a\n$$$$ b", "$$$$$"):
        assert _sdf_round_trip({"P": value, "Q": "after"}) == {"P": value, "Q": "after"}
    # Lines that begin with '>' but are not data headers.
    for value in ("first\n> comparison x < y\nlast", "> 5", ">\n> x <y> z"):
        assert _sdf_round_trip({"NOTE": value, "Q": "after"}) == {"NOTE": value, "Q": "after"}
    # What the format cannot hold: a line that is the delimiter or a data
    # header gets a space in front, blank lines go; the fields stay apart.
    assert _sdf_round_trip({"NOTE": "a\n> <Q>\nb", "Z": "1"}) == {"NOTE": "a\n > <Q>\nb", "Z": "1"}
    assert _sdf_round_trip({"NOTE": "a\n$$$$\nb", "Z": "1"}) == {"NOTE": "a\n $$$$\nb", "Z": "1"}
    assert _sdf_round_trip({"NOTE": "a\n\nb", "Z": "1"}) == {"NOTE": "a\nb", "Z": "1"}
    # A missing blank line before a well-formed header is still recovered.
    block = zchem.write_sdf([Mol.from_smiles("CCO")]).replace("$$$$\n", "")
    mols, _ = zchem.read_sdf(block + ">  <A>  (1)\n1\n> not a header\n> 7 <B>\n2\n$$$$\n")
    assert mols[0].props == {"A": "1\n> not a header", "B": "2"}


def test_documents() -> None:
    cdxml = (
        '<?xml version="1.0" encoding="UTF-8" ?>\n<CDXML BondLength="14.4"><page>'
        '<fragment id="1"><n id="2" p="100 100"/><n id="3" p="114 108"/><n id="4" p="128 100" Element="8"/>'
        '<b id="5" B="2" E="3"/><b id="6" B="3" E="4"/></fragment></page></CDXML>'
    )
    mols = zchem.read_cdxml(cdxml)
    assert [m.to_smiles() for m in mols] == ["CCO"]
    with pytest.raises(ZchemError, match="CDXML"):
        zchem.read_cdxml("not xml")
    assert [m.to_smiles() for m in zchem.read_mrv(Mol.from_smiles("CCN").to_mrv())] == ["CCN"]


requires_inchi = pytest.mark.skipif(not zchem.inchi_available(), reason="libzchem was built without -Dinchi")


@requires_inchi
def test_inchi() -> None:
    mol = Mol.from_smiles("CCO")
    assert mol.to_inchi() == "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    assert mol.to_inchikey() == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    assert zchem.inchi_key(mol.to_inchi()) == mol.to_inchikey()
    assert Mol.from_inchi(mol.to_inchi()) == mol
    assert mol.to_inchi("-FixedH").startswith("InChI=1/")
    assert zchem.inchi_version()
    alanine = Mol.from_smiles("C[C@H](N)C(=O)O")
    assert Mol.from_inchi(alanine.to_inchi()) == alanine
    with pytest.raises(ZchemError):
        Mol.from_inchi("nonsense")


@pytest.mark.skipif(zchem.inchi_available(), reason="libzchem was built with InChI")
def test_inchi_not_available() -> None:
    mol = Mol.from_smiles("CCO")
    for call in (
        mol.to_inchi,
        mol.to_inchikey,
        zchem.inchi_version,
        lambda: Mol.from_inchi("InChI=1S/CH4/h1H4"),
    ):
        with pytest.raises(ZchemError, match="without InChI"):
            call()
    with pytest.raises(ZchemError, match="without InChI"):
        zchem.inchi_key("InChI=1S/CH4/h1H4")


def test_molecular_hashes() -> None:
    a, b = Mol.from_smiles("OCC"), Mol.from_smiles("CCO")
    assert a.mol_hash() == b.mol_hash() == "CCO"
    assert Mol.from_smiles("CCN").mol_hash(zchem.MolHash.MOL_FORMULA) == "C2H7N"
    lactam, lactim = Mol.from_smiles("O=C1NC=CC=C1"), Mol.from_smiles("Oc1ccccn1")
    assert lactam.mol_hash(zchem.MolHash.HET_ATOM_TAUTOMER_V2) == lactim.mol_hash(zchem.MolHash.HET_ATOM_TAUTOMER_V2)
    tautomer_blind = zchem.RegHashScheme.TAUTOMER_INSENSITIVE_LAYERS
    assert lactam.registration_hash(tautomer_blind) == lactim.registration_hash(tautomer_blind)
    assert len(lactam.registration_hash()) == 40
    assert lactam.registration_hash() != lactim.registration_hash()
    assert lactam.registration_hash(escape="batch 7") != lactam.registration_hash()
    layers = a.registration_layers(escape="x")
    assert layers["canonical_smiles"] == "CCO" and layers["formula"] == "C2H6O" and layers["escape"] == "x"
    assert len(layers) == 7
    with pytest.raises(ZchemError, match="line break"):
        a.registration_hash(escape="a\nb")
    with pytest.raises(ZchemError, match="hash function"):
        a.mol_hash(99)  # ty: ignore[invalid-argument-type]


def test_stereoisomers_protonation_resonance() -> None:
    mol = Mol.from_smiles("CC(O)C(N)C")
    assert mol.stereoisomer_count() == 4
    isomers = mol.stereoisomers()
    assert len(isomers) == 4 and all("@" in m.to_smiles() for m in isomers)
    assert len(mol.stereoisomers(max_isomers=2)) == 2
    assert [m.to_smiles() for m in Mol.from_smiles("CC").stereoisomers()] == ["CC"]
    assert len(Mol.from_smiles("C[C@H](O)C(N)C").stereoisomers(only_unassigned=False)) == 4

    acid = Mol.from_smiles("CC(=O)O")
    states = acid.protonation_states()
    assert any("[O-]" in s for s in states.smiles) and not states.truncated and not states.fallback
    assert acid.protonation_states(1.0, 2.0).smiles == ["CC(=O)O"]
    with pytest.raises(ZchemError, match="invalid options"):
        acid.protonation_states(9.0, 3.0)

    assert len(Mol.from_smiles("[O-]c1ccccc1").resonance_structures()) == 3
    assert [m.to_smiles() for m in Mol.from_smiles("CC").resonance_structures()] == ["CC"]


def test_selfies_and_deepsmiles() -> None:
    mol = Mol.from_smiles("CCO")
    assert mol.to_selfies() == "[C][C][O]"
    assert Mol.from_selfies("[C][C][O]") == mol
    with pytest.raises(ZchemError, match="SELFIES"):
        Mol.from_selfies("[Nope]")
    benzene = Mol.from_smiles("c1ccccc1")
    assert benzene.to_deepsmiles() == "cccccc6"
    assert Mol.from_deepsmiles("cccccc6") == benzene
    assert zchem.smiles_to_deepsmiles("c1ccccc1") == "cccccc6"
    assert zchem.deepsmiles_to_smiles("cccccc6") == "c1ccccc1"
    assert "(" in zchem.smiles_to_deepsmiles("CC(C)C(=O)O", branches=False)
    with pytest.raises(ZchemError, match="DeepSMILES"):
        zchem.deepsmiles_to_smiles("C%")


def test_rgroups_and_mmpa() -> None:
    mols = [Mol.from_smiles(s) for s in ("Cc1ccccc1", "CCc1ccccc1", "CCO")]
    result = zchem.rgroup_decompose("c1ccccc1[*:1]", mols)
    assert result.unmatched == [2] and result.labels == ["R1"]
    assert [r.index for r in result.rows] == [0, 1]
    assert {r.groups["R1"] for r in result.rows} == {"[*:1]C", "[*:1]CC"}
    assert all("[*:1]" in r.core for r in result.rows)
    by_smarts = zchem.rgroup_decompose("c1ccccc1", mols, core_is_smarts=True)
    assert by_smarts.unmatched == [2] and len(by_smarts.rows) == 2
    with pytest.raises(ZchemError, match="core"):
        zchem.rgroup_decompose("c1ccccc1((", mols)
    assert zchem.rgroup_decompose("c1ccccc1", []).rows == []

    ether = Mol.from_smiles("CCOc1ccccc1")
    pairs = ether.mmpa()
    assert pairs and all("[*:1]" in chains for _, chains in pairs)
    assert any(core is None for core, _ in pairs)
    assert ether.mmpa(max_cuts=1, pattern="[#6]-[#8]")
    with pytest.raises(ZchemError, match="min_cuts"):
        ether.mmpa(min_cuts=0)
    with pytest.raises(ZchemError, match="two atoms"):
        ether.mmpa(pattern="[#6]")


CF5_CIF = """data_CF5
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
C1 C
F1 F
F2 F
F3 F
F4 F
F5 F
loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
C1 F1 SING
C1 F2 SING
C1 F3 SING
C1 F4 SING
C1 F5 SING
"""


def test_lenient_reading() -> None:
    from zchem import ReadWarning

    with pytest.raises(ZchemError, match="valence"):
        Mol.from_smiles("CC(C)(C)(C)C")
    five = Mol.from_smiles("CC(C)(C)(C)C", lenient=True)
    assert five.to_smiles() == "CC(C)(C)(C)C"
    assert five.warnings == ReadWarning.OVER_VALENCE
    assert five.atom(1).warnings == ReadWarning.OVER_VALENCE and not five.atom(0).warnings
    assert Mol.from_smiles("C1=CC=CC=C1c1ccnc1", lenient=True).warnings == ReadWarning.NOT_KEKULIZED
    assert Mol.from_smiles("cc", lenient=True).warnings == ReadWarning.AROMATIC_OUTSIDE_RING
    assert not Mol.from_smiles("CCO", lenient=True).warnings
    with pytest.raises(ZchemError):
        Mol.from_smiles("C1CC", lenient=True)
    assert Mol.from_smiles("C[S@+]1CCC(C)C1", rdkit_dialect=True, lenient=True) == Mol.from_smiles(
        "C[S@+]1CCC(C)C1", rdkit_dialect=True
    )

    block = five.to_molblock()
    with pytest.raises(ZchemError):
        Mol.from_molblock(block)
    assert Mol.from_molblock(block, lenient=True) == five

    sdf = zchem.write_sdf([five, Mol.from_smiles("CCO")])
    mols, skipped = zchem.read_sdf(sdf, skip_bad=True)
    assert len(mols) == 1 and skipped == 1
    mols, skipped = zchem.read_sdf(sdf, lenient=True)
    assert [m.warnings for m in mols] == [ReadWarning.OVER_VALENCE, ReadWarning(0)] and skipped == 0

    with pytest.raises(ZchemError, match="atom C1"):
        Mol.from_ccd(CF5_CIF)
    cf5 = Mol.from_ccd(CF5_CIF, lenient=True)
    assert cf5.to_smiles() == "FC(F)(F)(F)F" and cf5.warnings == ReadWarning.OVER_VALENCE


def test_audit_regressions() -> None:
    mol = Mol.from_smiles("CCN")
    # The RDKit fingerprint enumerates paths of at most 16 bonds.
    assert mol.fingerprint(FingerprintType.RDKIT, max_path=16).popcount() > 0
    with pytest.raises(ZchemError, match="16"):
        mol.fingerprint(FingerprintType.RDKIT, max_path=17)
    # Picking nothing gives nothing.
    fps = [Mol.from_smiles(s).fingerprint(n_bits=512) for s in ("CCO", "c1ccccc1")]
    assert zchem.max_min_pick(fps, 0) == []
    # A NUL would cut the name, the value and the SD file text.
    with pytest.raises(ZchemError, match="NUL"):
        mol.set_prop("note", "x\x00y")
    with pytest.raises(ZchemError, match="NUL"):
        mol.name = "\x00"
    record = "\n     zchem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
    record += (
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n>  <f>\nval\x00ue\n\n$$$$\n"
    )
    with pytest.raises(ZchemError, match="NUL"):
        zchem.read_sdf(record)
    assert zchem.read_sdf(record, skip_bad=True) == ([], 1)
    # Values for unsigned C parameters are checked instead of wrapped.
    with pytest.raises(IndexError):
        mol.atom(2**32)
    with pytest.raises(IndexError):
        mol.atom(-1)
    with pytest.raises(IndexError):
        mol.bond(5)
    with pytest.raises(ValueError):
        mol.embed(conformers=-1)
    with pytest.raises(ValueError):
        mol.stereoisomers(max_isomers=-1)
    with pytest.raises(ValueError):
        mol.brics(min_fragment_size=-1)
    with pytest.raises(ValueError):
        mol.fingerprint(radius=-1)
    with pytest.raises(ValueError):
        zchem.max_min_pick(fps, -1)
    # The other counts: a negative one used to wrap to a huge number.
    with pytest.raises(ValueError):
        mol.substruct_matches(zchem.Query.from_smarts("C"), max_matches=-1)
    with pytest.raises(ValueError):
        mol.mmpa(max_cuts=-1)
    with pytest.raises(ValueError):
        mol.mmpa(min_cuts=-1)
    with pytest.raises(ValueError):
        mol.mmpa(max_cut_bonds=-1)
    with pytest.raises(ValueError):
        zchem.find_mcs([mol, mol], max_steps=-1)
    with pytest.raises(ValueError):
        zchem.Reaction("[C:1][O:2]>>[C:1].[O:2]").run(mol, max_sets=-1)
    conformer = mol.embed()
    with pytest.raises(ValueError):
        conformer.uff_optimize(max_iterations=-1)
    with pytest.raises(ValueError):
        conformer.mmff_optimize(max_iterations=-1)
    # A NUL in a text the C side reads as a C string used to cut it short:
    # "CC\x00junk" was the pattern "CC".
    with pytest.raises(ValueError, match="NUL"):
        mol.mmpa(pattern="[#6]-[#7]\x00junk")
    with pytest.raises(ValueError, match="NUL"):
        mol.registration_hash(escape="a\x00b")
    with pytest.raises(ValueError, match="NUL"):
        mol.registration_layers(escape="a\x00b")
    with pytest.raises(ValueError, match="NUL"):
        conformer.features(family="Donor\x00x")
    with pytest.raises(ValueError, match="NUL"):
        conformer.pharmacophore_matches(["Donor\x00x"])
    with pytest.raises(ValueError, match="NUL"):
        zchem.SubstructLibrary().add(mol, "a\x00b")
