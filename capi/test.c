/* Exercises the C interface; run by `zig build test-c`. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "zchem.h"

static int failures = 0;

#define CHECK(cond) \
    do { \
        if (!(cond)) { \
            fprintf(stderr, "%s:%d: check failed: %s (last error: %s)\n", __FILE__, __LINE__, #cond, zchem_last_error()); \
            failures++; \
        } \
    } while (0)

static zchem_mol *mol(const char *smiles) { return zchem_mol_from_smiles(smiles, strlen(smiles)); }
static zchem_query *smarts(const char *text) { return zchem_query_from_smarts(text, strlen(text)); }

static void test_conversion(void) {
    zchem_mol *m = mol("OC(=O)c1ccccc1OC(C)=O");
    CHECK(m != NULL);
    char *smi = zchem_mol_to_smiles(m, ZCHEM_SMILES_DEFAULT);
    CHECK(smi && strcmp(smi, "CC(=O)Oc1ccccc1C(=O)O") == 0);
    zchem_free(smi);
    CHECK(zchem_mol_num_atoms(m) == 13 && zchem_mol_num_bonds(m) == 13);

    zchem_atom atom;
    zchem_bond bond;
    CHECK(zchem_mol_atom(m, 0, &atom) == 0 && atom.atomic_num == 8 && atom.hydrogens == 1 && atom.degree == 1);
    CHECK(zchem_mol_atom(m, 3, &atom) == 0 && atom.atomic_num == 6 && atom.is_aromatic);
    CHECK(zchem_mol_bond(m, 1, &bond) == 0 && bond.order == ZCHEM_BOND_DOUBLE && bond.begin == 1 && bond.end == 2);
    CHECK(zchem_mol_atom(m, 99, &atom) == -1 && strlen(zchem_last_error()) > 0);

    /* Binary and Molfile round trips. */
    size_t len = 0;
    uint8_t *bytes = zchem_mol_to_bytes(m, &len);
    CHECK(bytes && len > 0);
    zchem_mol *back = zchem_mol_from_bytes(bytes, len);
    CHECK(back != NULL);
    char *again = back ? zchem_mol_to_smiles(back, 0) : NULL;
    CHECK(again && strcmp(again, "CC(=O)Oc1ccccc1C(=O)O") == 0);
    zchem_free(again);
    CHECK(zchem_mol_from_bytes(bytes, len - 1) == NULL);
    zchem_free(bytes);
    zchem_mol_free(back);

    double xyz[3 * 13];
    CHECK(zchem_mol_coords(m, xyz) == 0);
    char *block = zchem_mol_to_molblock(m, ZCHEM_MOLBLOCK_DEFAULT);
    CHECK(block && strstr(block, "V2000"));
    zchem_mol *drawn = zchem_mol_from_molblock(block, strlen(block));
    CHECK(drawn && zchem_mol_coords(drawn, xyz) == 2);
    zchem_free(block);
    zchem_mol_free(drawn);
    CHECK(zchem_mol_compute_2d_coords(m) == 0 && zchem_mol_coords(m, xyz) == 2);

    uint32_t marked[2] = {0, 1};
    char *svg = zchem_mol_to_svg(m, marked, 2);
    CHECK(svg && strncmp(svg, "<svg ", 5) == 0 && strstr(svg, "<circle "));
    zchem_free(svg);
    svg = zchem_mol_to_svg(m, NULL, 0);
    CHECK(svg && !strstr(svg, "<circle "));
    zchem_free(svg);

    zchem_mol *copy = zchem_mol_clone(m);
    CHECK(copy && zchem_mol_num_atoms(copy) == 13);
    zchem_mol_free(copy);
    zchem_mol_free(m);

    CHECK(mol("C1CC") == NULL && strstr(zchem_last_error(), "SMILES"));
    CHECK(mol("C(C)(C)(C)(C)C") == NULL);
    zchem_mol_free(NULL);

    /* RDKit's reading of a lone-pair centre with a ring-closure digit. */
    const char *sulfonium = "C[S@+]1CCC(C)C1";
    zchem_mol *a = mol(sulfonium);
    zchem_mol *b = zchem_mol_from_rdkit_smiles(sulfonium, strlen(sulfonium));
    char *sa = zchem_mol_to_smiles(a, 0), *sb = zchem_mol_to_smiles(b, 0);
    CHECK(sa && sb && strcmp(sa, sb) != 0);
    zchem_free(sa);
    zchem_free(sb);
    zchem_mol_free(a);
    zchem_mol_free(b);
}

static void test_descriptors(void) {
    zchem_mol *m = mol("CC(=O)Oc1ccccc1C(=O)O");
    double v = 0;
    CHECK(zchem_mol_descriptor(m, ZCHEM_MOL_WEIGHT, &v) == 0 && fabs(v - 180.159) < 1e-3);
    CHECK(zchem_mol_descriptor(m, ZCHEM_CRIPPEN_LOGP, &v) == 0 && fabs(v - 1.3101) < 1e-4);
    CHECK(zchem_mol_descriptor(m, ZCHEM_TPSA, &v) == 0 && fabs(v - 63.6) < 1e-2);
    CHECK(zchem_mol_descriptor(m, ZCHEM_HBOND_ACCEPTORS, &v) == 0 && v == 3);
    CHECK(zchem_mol_descriptor(m, ZCHEM_ROTATABLE_BONDS, &v) == 0 && v == 2);
    CHECK(zchem_mol_descriptor(m, (zchem_descriptor) 999, &v) == -1);
    CHECK(zchem_mol_descriptor(m, ZCHEM_QED, &v) == 0 && fabs(v - 0.5501) < 1e-4);
    CHECK(zchem_mol_descriptor(m, ZCHEM_BERTZ_CT, &v) == 0 && fabs(v - 343.2229) < 1e-3);
    CHECK(zchem_mol_descriptor(m, ZCHEM_LABUTE_ASA, &v) == 0 && fabs(v - 74.7571) < 1e-3);
    CHECK(zchem_mol_descriptor(m, ZCHEM_AMIDE_BONDS, &v) == 0 && v == 0);
    size_t n_mordred = zchem_mordred_count();
    CHECK(n_mordred == 1613 && strcmp(zchem_mordred_name(0), "ABC") == 0 && zchem_mordred_name(n_mordred) == NULL);
    double *mordred = malloc(n_mordred * sizeof(double));
    CHECK(zchem_mol_mordred(m, mordred) == 0 && fabs(mordred[0] - 9.549067125350073) < 1e-9);
    free(mordred);
    char *formula = zchem_mol_formula(m);
    CHECK(formula && strcmp(formula, "C9H8O4") == 0);
    zchem_free(formula);
    zchem_mol_free(m);

    zchem_mol *alanine = mol("C[C@H](N)C(=O)O");
    char labels[6];
    CHECK(zchem_mol_cip_labels(alanine, labels, NULL) == 0 && labels[1] == 'S' && labels[0] == ' ');
    zchem_mol_free(alanine);
}

static void test_search(void) {
    zchem_mol *m = mol("OCCO");
    zchem_query *q = smarts("[OH]C");
    CHECK(q && zchem_query_num_atoms(q) == 2);
    CHECK(zchem_has_substruct_match(m, q, 0) == 1);
    uint32_t *atoms = NULL;
    long n = zchem_substruct_matches(m, q, 0, 100, &atoms);
    CHECK(n == 2 && atoms && atoms[0] == 0 && atoms[1] == 1 && atoms[2] == 3 && atoms[3] == 2);
    zchem_free(atoms);
    CHECK(zchem_substruct_matches(m, q, 0, 1, &atoms) == 1);
    zchem_free(atoms);
    zchem_query_free(q);

    q = smarts("N");
    CHECK(zchem_has_substruct_match(m, q, 0) == 0);
    CHECK(zchem_substruct_matches(m, q, 0, 100, &atoms) == 0 && atoms == NULL);
    zchem_query_free(q);
    CHECK(smarts("[C") == NULL && strstr(zchem_last_error(), "SMARTS"));

    zchem_mol *pattern = mol("CO");
    q = zchem_query_from_mol(pattern);
    CHECK(q && zchem_has_substruct_match(m, q, 0) == 1);
    zchem_query_free(q);
    zchem_mol_free(pattern);

    zchem_mol *l = mol("N[C@@H](C)C(=O)O"), *d = mol("N[C@H](C)C(=O)O");
    q = zchem_query_from_mol(d);
    CHECK(zchem_has_substruct_match(l, q, 0) == 1);
    CHECK(zchem_has_substruct_match(l, q, ZCHEM_MATCH_CHIRALITY) == 0);
    CHECK(zchem_has_substruct_match(d, q, ZCHEM_MATCH_CHIRALITY) == 1);
    zchem_query_free(q);
    zchem_mol_free(l);
    zchem_mol_free(d);
    zchem_mol_free(m);
    zchem_query_free(NULL);
}

static void test_fingerprints(void) {
    zchem_mol *aspirin = mol("CC(=O)Oc1ccccc1C(=O)O"), *salicylic = mol("OC(=O)c1ccccc1O");
    size_t len = zchem_fingerprint_bytes(ZCHEM_FP_MORGAN, 2048);
    CHECK(len == 256 && zchem_fingerprint_bytes(ZCHEM_FP_MACCS, 0) == 21 && zchem_fingerprint_bytes(ZCHEM_FP_MORGAN, 0) == 0);
    /* The number of bits is not the number of bytes times 8. */
    CHECK(zchem_fingerprint_bits(ZCHEM_FP_MORGAN, 2048) == 2048 && zchem_fingerprint_bits(ZCHEM_FP_MACCS, 0) == 167);
    CHECK(zchem_fingerprint_bits(ZCHEM_FP_MACCS, 2048) == 167 && zchem_fingerprint_bits(ZCHEM_FP_MORGAN, 0) == 0);
    CHECK(zchem_fingerprint_bits(ZCHEM_FP_MORGAN, 7) == 7 && zchem_fingerprint_bytes(ZCHEM_FP_MORGAN, 7) == 1);
    CHECK(zchem_fingerprint_bits(ZCHEM_FP_MORGAN, 1u << 25) == 0 && zchem_fingerprint_bits((zchem_fingerprint_type)99, 64) == 0);
    {
        /* Padding bits stay 0: 7 bits never set bit 7, MACCS keys never bit 167. */
        uint8_t small = 0xff, maccs[21];
        memset(maccs, 0xff, sizeof maccs);
        CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_MORGAN, 2, 7, &small) == 0 && (small & 0x80) == 0 && small != 0);
        CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_MACCS, 0, 0, maccs) == 0 && (maccs[20] & 0x80) == 0);
    }
    uint8_t a[256], b[256];
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_MORGAN, 2, 2048, a) == 0);
    CHECK(zchem_mol_fingerprint(salicylic, ZCHEM_FP_MORGAN, 2, 2048, b) == 0);
    CHECK(fabs(zchem_tanimoto(a, b, len) - 0.4483) < 1e-4 && fabs(zchem_dice(a, b, len) - 0.6190) < 1e-4);
    CHECK(zchem_tanimoto(a, a, len) == 1.0);
    uint8_t pairs[256], chiral[256];
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_ATOM_PAIR, 0, 2048, pairs) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_TORSION, 0, 2048, pairs) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_FEATURE_MORGAN, 2, 2048, pairs) == 0);
    zchem_mol *ala = mol("C[C@H](N)C(=O)O");
    CHECK(zchem_mol_fingerprint(ala, ZCHEM_FP_MORGAN, 2, 2048, pairs) == 0);
    CHECK(zchem_mol_fingerprint(ala, ZCHEM_FP_MORGAN | ZCHEM_FP_CHIRALITY, 2, 2048, chiral) == 0);
    CHECK(memcmp(pairs, chiral, 256) != 0);
    zchem_mol_free(ala);
    uint8_t keys[21];
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_MACCS, 0, 0, keys) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_RDKIT, 7, 2048, a) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_RDKIT, 0, 2048, a) == -1);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_RDKIT, 16, 2048, a) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_RDKIT, 17, 2048, a) == -1 && strstr(zchem_last_error(), "16"));
    /* Atom pairs and torsions need 5 bits for count simulation. */
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_ATOM_PAIR, 0, 4, a) == -1 && strstr(zchem_last_error(), "at least 5 bits"));
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_TORSION, 0, 1, a) == -1 && strstr(zchem_last_error(), "at least 5 bits"));
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_ATOM_PAIR, 0, 5, a) == 0);

    /* Screening: the acid matches and passes, benzene has no oxygen bits. */
    zchem_query *acid = smarts("c1ccccc1C(=O)[OH]");
    zchem_mol *benzene = mol("c1ccccc1");
    uint8_t screen[256], fp[256];
    CHECK(zchem_query_screen(acid, 2048, screen) == 0);
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_PATTERN, 0, 2048, fp) == 0);
    CHECK(zchem_bits_subset(screen, fp, 256) == 1 && zchem_has_substruct_match(aspirin, acid, 0) == 1);
    CHECK(zchem_mol_fingerprint(benzene, ZCHEM_FP_PATTERN, 0, 2048, fp) == 0);
    CHECK(zchem_bits_subset(screen, fp, 256) == 0);
    zchem_query_free(acid);
    zchem_mol_free(benzene);
    zchem_mol_free(aspirin);
    zchem_mol_free(salicylic);
}

static void test_standardize(void) {
    zchem_mol *salt = mol("CC(=O)[O-].[Na+].O");
    zchem_mol **parts = NULL;
    long n = zchem_mol_fragments(salt, &parts);
    CHECK(n == 3 && parts);
    for (long i = 0; i < n; i++) zchem_mol_free(parts[i]);
    zchem_free(parts);

    zchem_mol *largest = zchem_mol_largest_fragment(salt, ZCHEM_FRAGMENT_DEFAULT);
    char *smi = zchem_mol_to_smiles(largest, 0);
    CHECK(smi && strcmp(smi, "CC([O-])=O") == 0);
    zchem_free(smi);
    zchem_mol *parent = zchem_mol_charge_parent(salt);
    smi = zchem_mol_to_smiles(parent, 0);
    CHECK(smi && strcmp(smi, "CC(=O)O") == 0);
    zchem_free(smi);
    zchem_mol_free(largest);
    zchem_mol_free(parent);
    zchem_mol_free(salt);

    zchem_mol *zwitterion = mol("[NH3+][C@@H](C)C(=O)[O-]");
    zchem_mol *neutral = zchem_mol_uncharge(zwitterion, ZCHEM_UNCHARGE_DEFAULT);
    smi = zchem_mol_to_smiles(neutral, 0);
    CHECK(smi && strcmp(smi, "C[C@H](N)C(=O)O") == 0);
    zchem_free(smi);
    CHECK(zchem_mol_remove_stereo(neutral) == 0);
    smi = zchem_mol_to_smiles(neutral, 0);
    CHECK(smi && strcmp(smi, "CC(N)C(=O)O") == 0);
    zchem_free(smi);
    zchem_mol_free(neutral);
    zchem_mol_free(zwitterion);

    zchem_mol *labelled = mol("[13CH3]O");
    CHECK(zchem_mol_remove_isotopes(labelled) == 0);
    smi = zchem_mol_to_smiles(labelled, 0);
    CHECK(smi && strcmp(smi, "CO") == 0);
    zchem_free(smi);
    zchem_mol_free(labelled);

    zchem_mol *drug = mol("CC(C)Cc1ccc(cc1)C(C)C(=O)O");
    zchem_mol *scaffold = zchem_mol_murcko_scaffold(drug, 0);
    smi = zchem_mol_to_smiles(scaffold, 0);
    CHECK(smi && strcmp(smi, "c1ccccc1") == 0);
    zchem_free(smi);
    zchem_mol_free(scaffold);
    scaffold = zchem_mol_murcko_scaffold(drug, 1);
    smi = zchem_mol_to_smiles(scaffold, 0);
    CHECK(smi && strcmp(smi, "C1CCCCC1") == 0);
    zchem_free(smi);
    zchem_mol_free(scaffold);
    zchem_mol_free(drug);

    zchem_mol *empty = mol("");
    CHECK(zchem_mol_fragments(empty, &parts) == 0 && parts == NULL);
    zchem_mol_free(empty);
}

static void test_embed(void) {
    zchem_mol *alanine = mol("C[C@H](N)C(=O)O");
    double energy = -1, again = -1;
    zchem_mol *conformer = zchem_mol_embed(alanine, 42, 1, 0, &energy);
    CHECK(conformer && zchem_mol_num_atoms(conformer) == 13 && energy == energy && energy > 0 && energy < 50);
    double xyz[39];
    CHECK(zchem_mol_coords(conformer, xyz) == 3);
    CHECK(zchem_mol_uff_energy(conformer, &again) == 0 && fabs(again - energy) < 1e-6);
    CHECK(zchem_mol_uff_optimize(conformer, 200, &again) == 0 && again <= energy + 1e-6);
    /* Atoms piled on one point: a failed minimization (-1), not "call again" (1). */
    const char *piled_block = "\n  zchem             3D\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n";
    zchem_mol *piled = zchem_mol_from_molblock(piled_block, strlen(piled_block));
    CHECK(piled && zchem_mol_uff_optimize(piled, 200, NULL) == -1 && strstr(zchem_last_error(), "no descent direction"));
    CHECK(piled && zchem_mol_mmff_optimize(piled, ZCHEM_MMFF94, 200, NULL) == -1 && strstr(zchem_last_error(), "MMFF optimization failed"));
    zchem_mol_free(piled);
    /* The stereo survives the trip through a 3D Mol block. */
    char *block = zchem_mol_to_molblock(conformer, 0);
    zchem_mol *back = block ? zchem_mol_from_molblock(block, strlen(block)) : NULL;
    char *smi = back ? zchem_mol_to_smiles(back, 0) : NULL;
    CHECK(smi && strcmp(smi, "C[C@H](N)C(=O)O") == 0);
    zchem_free(smi);
    zchem_free(block);
    zchem_mol_free(back);
    /* The same seed gives the same coordinates. */
    zchem_mol *twin = zchem_mol_embed(alanine, 42, 1, 0, NULL);
    double twin_xyz[39];
    CHECK(twin && zchem_mol_coords(twin, twin_xyz) == 3);
    zchem_mol_free(conformer);
    conformer = zchem_mol_embed(alanine, 42, 1, 0, NULL);
    CHECK(conformer && zchem_mol_coords(conformer, xyz) == 3 && memcmp(xyz, twin_xyz, sizeof xyz) == 0);
    zchem_mol_free(twin);
    zchem_mol_free(conformer);

    CHECK(zchem_mol_uff_energy(alanine, &again) == -1 && strstr(zchem_last_error(), "3D"));
    CHECK(zchem_mol_add_hs(alanine) == 0 && zchem_mol_num_atoms(alanine) == 13);
    zchem_mol_free(alanine);
}

static void test_mcs(void) {
    zchem_mol *mols[3] = {mol("c1ccccc1CCO"), mol("c1ccccc1CCN"), mol("OC(=O)CCc1ccccc1")};
    uint32_t atoms = 0, bonds = 0;
    int canceled = -1;
    char *smarts = zchem_find_mcs(mols, 3, ZCHEM_MCS_DEFAULT, 1.0, 0, &atoms, &bonds, &canceled);
    CHECK(smarts && atoms == 8 && bonds == 8 && canceled == 0);
    zchem_query *common = smarts ? zchem_query_from_smarts(smarts, strlen(smarts)) : NULL;
    CHECK(common && zchem_query_num_atoms(common) == 8);
    for (int i = 0; i < 3; i++) CHECK(zchem_has_substruct_match(mols[i], common, ZCHEM_MATCH_DEFAULT) == 1);
    zchem_query_free(common);
    zchem_free(smarts);

    smarts = zchem_find_mcs(mols, 2, ZCHEM_MCS_ATOMS_ANY, 1.0, 0, &atoms, &bonds, NULL);
    CHECK(smarts && atoms == 9 && bonds == 9);
    zchem_free(smarts);
    CHECK(zchem_find_mcs(mols, 1, 0, 1.0, 0, NULL, NULL, NULL) == NULL && strstr(zchem_last_error(), "two"));
    CHECK(zchem_find_mcs(mols, 2, 3, 1.0, 0, NULL, NULL, NULL) == NULL);
    for (int i = 0; i < 3; i++) zchem_mol_free(mols[i]);
}

static void check_standardized(const char *input, int which, const char *expected) {
    zchem_mol *in = mol(input);
    zchem_mol *out = zchem_mol_standardize(in, which);
    char *smi = out ? zchem_mol_to_smiles(out, 0) : NULL;
    CHECK(smi && strcmp(smi, expected) == 0);
    zchem_free(smi);
    zchem_mol_free(out);
    zchem_mol_free(in);
}

static void test_standardize_pipeline(void) {
    check_standardized("CC(=O)O[Na].O", ZCHEM_STD_CLEANUP, "CC([O-])=O.O.[Na+]");
    check_standardized("CC(=O)O[Na]", ZCHEM_STD_DISCONNECT_METALS, "CC([O-])=O.[Na+]");
    check_standardized("CC(=O)[O-].[Na+].O", ZCHEM_STD_REMOVE_FRAGMENTS, "CC([O-])=O");
    check_standardized("C1=C(C=CC(=C1)[S]([O-])=O)[S](O)(=O)=O", ZCHEM_STD_REIONIZE, "[O-]S(=O)(=O)c1ccc(cc1)S(=O)O");
    check_standardized("Oc1ccccn1", ZCHEM_STD_CANONICAL_TAUTOMER, "O=c1cccc[nH]1");
    check_standardized("CC(=O)O[Na].O", ZCHEM_STD_FRAGMENT_PARENT, "CC([O-])=O");
    check_standardized("CC(=O)O[Na].O", ZCHEM_STD_FRAGMENT_PARENT | ZCHEM_STD_SKIP_CLEANUP, "CC(=O)[O][Na]");
    check_standardized("CC(=O)O[Na].O", ZCHEM_STD_CHARGE_PARENT, "CC(=O)O");
    check_standardized("[13CH3][C@H](N)C(=O)[O-].[Na+]", ZCHEM_STD_ISOTOPE_PARENT, "C[C@H](N)C([O-])=O.[Na+]");
    check_standardized("[13CH3][C@H](N)C(=O)[O-].[Na+]", ZCHEM_STD_SUPER_PARENT, "CC(N)C(=O)O");

    zchem_mol *pyridinol = mol("Oc1ccccn1");
    CHECK(zchem_mol_standardize(pyridinol, 99) == NULL && strstr(zchem_last_error(), "unknown"));
    zchem_mol **tautomers = NULL;
    int truncated = -1;
    long n = zchem_mol_tautomers(pyridinol, &tautomers, &truncated);
    CHECK(n >= 2 && tautomers && truncated == 0);
    int found = 0;
    for (long i = 0; i < n; i++) {
        char *smi = zchem_mol_to_smiles(tautomers[i], 0);
        if (smi && strcmp(smi, "O=c1cccc[nH]1") == 0) found = 1;
        zchem_free(smi);
        zchem_mol_free(tautomers[i]);
    }
    CHECK(found);
    zchem_free(tautomers);
    zchem_mol_free(pyridinol);
}

static void test_reactions_and_cx(void) {
    const char *smarts = "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]";
    zchem_reaction *coupling = zchem_reaction_from_smarts(smarts, strlen(smarts));
    CHECK(coupling && zchem_reaction_num_reactants(coupling) == 2 && zchem_reaction_num_products(coupling) == 1);
    zchem_mol *acid = mol("CC(=O)O"), *amine = mol("CCN");
    zchem_mol *reactants[2] = {acid, amine};
    zchem_mol **products = NULL;
    long sets = zchem_reaction_run(coupling, reactants, 1000, &products);
    CHECK(sets == 1 && products);
    char *smi = zchem_mol_to_smiles(products[0], 0);
    CHECK(smi && strcmp(smi, "CCNC(C)=O") == 0);
    zchem_free(smi);
    zchem_mol_free(products[0]);
    zchem_free(products);
    reactants[1] = acid;
    CHECK(zchem_reaction_run(coupling, reactants, 1000, &products) == 0 && products == NULL);
    zchem_reaction_free(coupling);
    zchem_reaction_free(NULL);
    CHECK(zchem_reaction_from_smarts("CC", 2) == NULL && strstr(zchem_last_error(), "reaction"));
    zchem_mol_free(acid);
    zchem_mol_free(amine);

    zchem_mol *oxide = mol("CN(=O)=O");
    zchem_mol *normal = zchem_mol_normalize(oxide);
    smi = zchem_mol_to_smiles(normal, 0);
    CHECK(smi && strcmp(smi, "C[N+]([O-])=O") == 0);
    zchem_free(smi);
    zchem_mol_free(normal);
    zchem_mol_free(oxide);

    zchem_mol *racemate = mol("C[C@H](N)C(=O)O |&1:1|");
    smi = zchem_mol_to_smiles(racemate, ZCHEM_SMILES_CX);
    CHECK(smi && strstr(smi, "|&1:1|"));
    zchem_free(smi);
    smi = zchem_mol_to_smiles(racemate, ZCHEM_SMILES_DEFAULT);
    CHECK(smi && !strchr(smi, '|'));
    zchem_free(smi);
    zchem_mol_free(racemate);
}

static char *smiles_of(zchem_mol *m) { return zchem_mol_to_smiles(m, 0); }

static void test_equality_and_formats(void) {
    zchem_mol *a = mol("OCC"), *b = mol("CCO"), *c = mol("CCN");
    CHECK(zchem_mol_equals(a, b) == 1 && zchem_mol_equals(a, c) == 0 && zchem_mol_equals(a, a) == 1);
    zchem_mol_free(b);
    zchem_mol_free(c);
    zchem_mol_free(a);

    /* A 3D molecule through every format. */
    zchem_mol *alanine = mol("C[C@H](N)C(=O)O");
    zchem_mol *conformer = zchem_mol_embed(alanine, 42, 1, 0, NULL);
    CHECK(conformer != NULL);
    const char *expected = "C[C@H](N)C(=O)O";
    int formats[] = {ZCHEM_FORMAT_MOLFILE, ZCHEM_FORMAT_MRV, ZCHEM_FORMAT_PDB, ZCHEM_FORMAT_XYZ, ZCHEM_FORMAT_MOL2};
    for (size_t i = 0; i < sizeof formats / sizeof formats[0]; i++) {
        char *text = zchem_mol_to_text(conformer, formats[i]);
        zchem_mol *back = text ? zchem_mol_from_text(text, strlen(text), formats[i]) : NULL;
        char *smi = back ? smiles_of(back) : NULL;
        CHECK(text && back && smi);
        /* The stereo of XYZ and PDB comes from the coordinates. */
        if (smi) CHECK(strcmp(smi, expected) == 0);
        zchem_free(smi);
        zchem_free(text);
        zchem_mol_free(back);
    }
    CHECK(zchem_mol_to_text(alanine, ZCHEM_FORMAT_XYZ) == NULL && strstr(zchem_last_error(), "coordinates"));
    char *mrv = zchem_mol_to_text(alanine, ZCHEM_FORMAT_MRV);
    CHECK(mrv && strstr(mrv, "<cml"));
    zchem_free(mrv);
    CHECK(zchem_mol_to_text(alanine, 99) == NULL && strstr(zchem_last_error(), "format"));
    CHECK(zchem_mol_from_text("not xml", 7, ZCHEM_FORMAT_MRV) == NULL && strstr(zchem_last_error(), "MRV"));

    /* SD files: two records and a broken one. */
    zchem_mol *two[2] = {mol("CCO"), mol("c1ccccc1")};
    char *sdf = zchem_mols_to_sdf(two, 2);
    CHECK(sdf && strstr(sdf, "$$$$"));
    zchem_mol **read = NULL;
    size_t skipped = 99;
    long n = sdf ? zchem_mols_from_sdf(sdf, strlen(sdf), 0, &read, &skipped) : -1;
    CHECK(n == 2 && read && skipped == 0);
    for (long i = 0; i < n; i++) {
        CHECK(zchem_mol_equals(read[i], two[i]) == 1);
        zchem_mol_free(read[i]);
    }
    zchem_free(read);
    const char *broken = "broken\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n$$$$\n";
    size_t sdf_len = strlen(sdf) + strlen(broken);
    char *mixed = malloc(sdf_len + 1);
    strcpy(mixed, sdf);
    strcat(mixed, broken);
    read = NULL;
    CHECK(zchem_mols_from_sdf(mixed, sdf_len, 0, &read, NULL) == -1 && strstr(zchem_last_error(), "record 3"));
    n = zchem_mols_from_sdf(mixed, sdf_len, ZCHEM_SDF_SKIP_BAD, &read, &skipped);
    CHECK(n == 2 && skipped == 1);
    for (long i = 0; i < n; i++) zchem_mol_free(read[i]);
    zchem_free(read);
    read = NULL;
    CHECK(zchem_mols_from_sdf("", 0, 0, &read, NULL) == 0 && read == NULL);
    free(mixed);
    zchem_free(sdf);
    zchem_mol_free(two[0]);
    zchem_mol_free(two[1]);
    zchem_mol_free(conformer);
    zchem_mol_free(alanine);
}

static void test_fragmentation_and_filters(void) {
    zchem_mol *m = mol("CCOc1ccc(CC(=O)NC)cc1");
    char *leaves = zchem_mol_brics(m, 0, 1);
    CHECK(leaves && strstr(leaves, "[") && strchr(leaves, '\n'));
    char *all = zchem_mol_brics(m, ZCHEM_BRICS_ALL_NODES, 1);
    CHECK(leaves && all && strlen(all) > strlen(leaves));
    zchem_free(leaves);
    zchem_free(all);
    zchem_mol *none = mol("CC");
    leaves = zchem_mol_brics(none, 0, 1);
    CHECK(leaves && strcmp(leaves, "CC") == 0);
    zchem_free(leaves);

    zchem_mol *amide = mol("CCC(=O)NCC");
    char *recap = zchem_mol_recap(amide, 0, 0);
    CHECK(recap && strlen(recap) > 0 && strstr(recap, "*"));
    zchem_free(recap);
    recap = zchem_mol_recap(none, 0, 0);
    CHECK(recap && strlen(recap) == 0);
    zchem_free(recap);
    zchem_mol_free(none);
    zchem_mol_free(amide);
    zchem_mol_free(m);

    zchem_mol *rhodanine = mol("O=C1C(=Cc2ccccc2)SC(=S)N1");
    char *hits = zchem_mol_filter_matches(rhodanine, ZCHEM_FILTER_PAINS);
    CHECK(hits && strstr(hits, "PAINS_A\t"));
    zchem_free(hits);
    zchem_mol *ethanol = mol("CCO");
    hits = zchem_mol_filter_matches(ethanol, ZCHEM_FILTER_ALL);
    CHECK(hits != NULL);
    zchem_free(hits);
    hits = zchem_mol_filter_matches(rhodanine, 0);
    CHECK(hits && strlen(hits) == 0);
    zchem_free(hits);
    zchem_mol_free(ethanol);
    zchem_mol_free(rhodanine);
}

static void test_picking(void) {
    const char *smiles[6] = {"CCCCCC", "CCCCCCC", "CCCCCCCC", "c1ccccc1", "c1ccccc1C", "c1ccccc1CC"};
    enum { N = 6, BITS = 1024, BYTES = BITS / 8 };
    uint8_t fps[N * BYTES];
    for (int i = 0; i < N; i++) {
        zchem_mol *m = mol(smiles[i]);
        CHECK(zchem_mol_fingerprint(m, ZCHEM_FP_MORGAN, 2, BITS, fps + i * BYTES) == 0);
        zchem_mol_free(m);
    }
    uint32_t picks[3] = {0};
    CHECK(zchem_max_min_pick(fps, N, BYTES, 3, 7, picks) == 3);
    CHECK(picks[0] != picks[1] && picks[0] != picks[2] && picks[1] != picks[2]);
    CHECK((picks[0] < 3) != (picks[1] < 3)); /* the second pick is from the other family */
    uint32_t again[3];
    CHECK(zchem_max_min_pick(fps, N, BYTES, 3, 7, again) == 3 && memcmp(picks, again, sizeof picks) == 0);
    CHECK(zchem_max_min_pick(fps, N, BYTES, 7, 7, picks) == -1 && strlen(zchem_last_error()) > 0);
    CHECK(zchem_max_min_pick(fps, N, BYTES, 0, 7, picks) == 0);

    uint32_t cluster_of[N], centroids[N];
    long clusters = zchem_butina_cluster(fps, N, BYTES, 0.8, 0, cluster_of, centroids);
    CHECK(clusters == 2);
    CHECK(cluster_of[0] == cluster_of[1] && cluster_of[1] == cluster_of[2]);
    CHECK(cluster_of[3] == cluster_of[4] && cluster_of[4] == cluster_of[5] && cluster_of[0] != cluster_of[3]);
    CHECK(clusters == 2 && centroids[cluster_of[0]] < 3 && centroids[cluster_of[3]] >= 3);
    CHECK(zchem_butina_cluster(fps, N, BYTES, 0.0, ZCHEM_BUTINA_REORDERING, cluster_of, NULL) == N - 1); /* heptane and octane share a fingerprint */
    CHECK(zchem_butina_cluster(fps, 0, BYTES, 0.5, 0, cluster_of, NULL) == 0);
}

static void test_mmff_and_alignment(void) {
    zchem_mol *flat = mol("OCCc1ccccc1");
    zchem_mol *conformer = zchem_mol_embed(flat, 42, 1, 0, NULL);
    CHECK(conformer != NULL);
    double e94 = 0, e94s = 0, final = 0;
    CHECK(zchem_mol_mmff_energy(conformer, ZCHEM_MMFF94, &e94) == 0 && e94 == e94);
    CHECK(zchem_mol_mmff_energy(conformer, ZCHEM_MMFF94S, &e94s) == 0 && e94s == e94s);
    CHECK(zchem_mol_mmff_optimize(conformer, ZCHEM_MMFF94, 500, &final) == 0 && final <= e94 + 1e-6);
    CHECK(zchem_mol_mmff_energy(conformer, 5, &e94) == -1 && strstr(zchem_last_error(), "variant"));
    CHECK(zchem_mol_mmff_energy(flat, ZCHEM_MMFF94, &e94) == -1 && strstr(zchem_last_error(), "3D"));

    /* The same molecule from another seed, and a ring inside it. */
    zchem_mol *other = zchem_mol_embed(flat, 7, 1, 0, NULL);
    CHECK(other != NULL);
    double rms = -1, moved = -1, same = -1;
    CHECK(zchem_mol_best_rms(other, conformer, 0, &rms) == 0 && rms >= 0 && rms < 3);
    CHECK(zchem_mol_best_rms(conformer, conformer, 0, &same) == 0 && same < 1e-6);
    CHECK(zchem_mol_align(other, conformer, 0, &moved) == 0 && fabs(moved - rms) < 1e-9);
    CHECK(zchem_mol_best_rms(flat, conformer, 0, &rms) == -1 && strstr(zchem_last_error(), "coordinates"));
    zchem_mol *benzene = mol("c1ccccc1");
    zchem_mol *ring = zchem_mol_embed(benzene, 1, 1, 0, NULL);
    CHECK(ring && zchem_mol_best_rms(ring, conformer, ZCHEM_RMS_HEAVY_ATOMS, &rms) == 0);
    zchem_mol_free(ring);
    zchem_mol_free(benzene);
    zchem_mol_free(other);
    zchem_mol_free(conformer);
    zchem_mol_free(flat);
}

static void test_names_and_fields(void) {
    zchem_mol *m = mol("CCO");
    CHECK(strcmp(zchem_mol_name(m), "") == 0 && zchem_mol_num_props(m) == 0);
    CHECK(zchem_mol_set_name(m, "ethanol", 7) == 0);
    CHECK(zchem_mol_set_prop(m, "ID", 2, "E-1", 3) == 0);
    CHECK(zchem_mol_set_prop(m, "NOTE", 4, "first\nsecond", 12) == 0);
    CHECK(zchem_mol_set_prop(m, "ID", 2, "E-2", 3) == 0); /* replaces */
    CHECK(zchem_mol_num_props(m) == 2);
    CHECK(strcmp(zchem_mol_prop_name(m, 0), "ID") == 0 && strcmp(zchem_mol_prop_value(m, 0), "E-2") == 0);
    CHECK(zchem_mol_prop_name(m, 2) == NULL && zchem_mol_prop_value(m, 2) == NULL);
    CHECK(zchem_mol_set_name(m, "a\nb", 3) == -1 && strstr(zchem_last_error(), "line break"));
    CHECK(zchem_mol_set_prop(m, "a>b", 3, "x", 1) == -1 && strstr(zchem_last_error(), "line break"));
    CHECK(zchem_mol_set_prop(m, "", 0, "x", 1) == -1);
    /* A NUL would cut the NUL-terminated name, value or SD text. */
    CHECK(zchem_mol_set_name(m, "a\0b", 3) == -1 && strstr(zchem_last_error(), "NUL"));
    CHECK(zchem_mol_set_prop(m, "a\0b", 3, "x", 1) == -1 && strstr(zchem_last_error(), "NUL"));
    CHECK(zchem_mol_set_prop(m, "X", 1, "x\0y", 3) == -1 && strstr(zchem_last_error(), "NUL"));
    CHECK(strcmp(zchem_mol_name(m), "ethanol") == 0 && zchem_mol_num_props(m) == 2);

    zchem_mol *copy = zchem_mol_clone(m);
    CHECK(copy && strcmp(zchem_mol_name(copy), "ethanol") == 0 && zchem_mol_num_props(copy) == 2);
    zchem_mol *plain = mol("c1ccccc1");
    zchem_mol *both[2] = {m, plain};
    char *sdf = zchem_mols_to_sdf(both, 2);
    CHECK(sdf && strncmp(sdf, "ethanol\n", 8) == 0 && strstr(sdf, "<ID>") && strstr(sdf, "E-2"));
    zchem_mol **read = NULL;
    long n = sdf ? zchem_mols_from_sdf(sdf, strlen(sdf), 0, &read, NULL) : -1;
    CHECK(n == 2);
    if (n == 2) {
        CHECK(strcmp(zchem_mol_name(read[0]), "ethanol") == 0 && strcmp(zchem_mol_name(read[1]), "") == 0);
        CHECK(zchem_mol_num_props(read[0]) == 2 && zchem_mol_num_props(read[1]) == 0);
        CHECK(strcmp(zchem_mol_prop_name(read[0], 1), "NOTE") == 0 && strcmp(zchem_mol_prop_value(read[0], 1), "first\nsecond") == 0);
    }
    for (long i = 0; i < n; i++) zchem_mol_free(read[i]);
    zchem_free(read);
    zchem_free(sdf);
    /* An SD record with a NUL in a field is a bad record. */
    static const char nul_sdf[] = "\n     zchem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
                                  "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
                                  "M  END\n>  <F>\nva\0lue\n\n$$$$\n";
    size_t skipped = 0;
    read = NULL;
    CHECK(zchem_mols_from_sdf(nul_sdf, sizeof nul_sdf - 1, 0, &read, NULL) == -1 && strstr(zchem_last_error(), "record 1") &&
          strstr(zchem_last_error(), "NUL"));
    CHECK(zchem_mols_from_sdf(nul_sdf, sizeof nul_sdf - 1, ZCHEM_SDF_SKIP_BAD, &read, &skipped) == 0 && skipped == 1);
    zchem_mol_clear_props(copy);
    CHECK(zchem_mol_num_props(copy) == 0 && strcmp(zchem_mol_name(copy), "ethanol") == 0);
    zchem_mol_free(copy);
    zchem_mol_free(plain);
    zchem_mol_free(m);
}

static void test_documents(void) {
    const char *cdxml =
        "<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n<CDXML BondLength=\"14.4\"><page>"
        "<fragment id=\"1\"><n id=\"2\" p=\"100 100\"/><n id=\"3\" p=\"114 108\"/><n id=\"4\" p=\"128 100\" Element=\"8\"/>"
        "<b id=\"5\" B=\"2\" E=\"3\"/><b id=\"6\" B=\"3\" E=\"4\"/></fragment>"
        "</page></CDXML>";
    zchem_mol **read = NULL;
    long n = zchem_mols_from_document(cdxml, strlen(cdxml), ZCHEM_DOC_CDXML, &read);
    CHECK(n == 1 && read);
    if (n == 1) {
        char *smi = smiles_of(read[0]);
        CHECK(smi && strcmp(smi, "CCO") == 0);
        zchem_free(smi);
        zchem_mol_free(read[0]);
    }
    zchem_free(read);
    read = NULL;
    CHECK(zchem_mols_from_document("not xml", 7, ZCHEM_DOC_CDXML, &read) == -1 && strstr(zchem_last_error(), "CDXML"));
    CHECK(zchem_mols_from_document("x", 1, 9, &read) == -1 && strstr(zchem_last_error(), "format"));

    zchem_mol *a = mol("CCO");
    char *one = zchem_mol_to_text(a, ZCHEM_FORMAT_MRV);
    CHECK(one != NULL);
    n = one ? zchem_mols_from_document(one, strlen(one), ZCHEM_DOC_MRV, &read) : -1;
    CHECK(n == 1);
    for (long i = 0; i < n; i++) zchem_mol_free(read[i]);
    zchem_free(read);
    zchem_free(one);
    zchem_mol_free(a);
}

static void test_inchi(void) {
    zchem_mol *ethanol = mol("CCO");
    if (!zchem_inchi_available()) {
        CHECK(zchem_mol_to_inchi(ethanol, NULL) == NULL && strstr(zchem_last_error(), "without InChI"));
        CHECK(zchem_mol_to_inchikey(ethanol, NULL) == NULL);
        CHECK(zchem_inchi_to_key("InChI=1S/CH4/h1H4", 17) == NULL);
        CHECK(zchem_mol_from_inchi("InChI=1S/CH4/h1H4", 17) == NULL && strstr(zchem_last_error(), "without InChI"));
        CHECK(zchem_inchi_library_version() == NULL);
        zchem_mol_free(ethanol);
        return;
    }
    char *inchi = zchem_mol_to_inchi(ethanol, NULL);
    CHECK(inchi && strcmp(inchi, "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3") == 0);
    char *key = zchem_mol_to_inchikey(ethanol, NULL);
    CHECK(key && strcmp(key, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N") == 0);
    char *again = inchi ? zchem_inchi_to_key(inchi, strlen(inchi)) : NULL;
    CHECK(again && key && strcmp(again, key) == 0);
    zchem_mol *back = inchi ? zchem_mol_from_inchi(inchi, strlen(inchi)) : NULL;
    CHECK(back && zchem_mol_equals(back, ethanol) == 1);
    char *version = zchem_inchi_library_version();
    CHECK(version && strlen(version) > 0);
    char *fixed = zchem_mol_to_inchi(ethanol, "-FixedH");
    CHECK(fixed && strncmp(fixed, "InChI=1/", 8) == 0);
    CHECK(zchem_mol_from_inchi("nonsense", 8) == NULL && strlen(zchem_last_error()) > 0);
    zchem_free(fixed);
    zchem_free(version);
    zchem_mol_free(back);
    zchem_free(again);
    zchem_free(key);
    zchem_free(inchi);
    zchem_mol_free(ethanol);
}

static void test_hashes(void) {
    zchem_mol *a = mol("OCC"), *b = mol("CCO"), *c = mol("CCN");
    char *ha = zchem_mol_molhash(a, ZCHEM_MOLHASH_CANONICAL_SMILES, 0);
    char *hb = zchem_mol_molhash(b, ZCHEM_MOLHASH_CANONICAL_SMILES, 0);
    CHECK(ha && hb && strcmp(ha, hb) == 0 && strcmp(ha, "CCO") == 0);
    char *formula = zchem_mol_molhash(c, ZCHEM_MOLHASH_MOL_FORMULA, 0);
    CHECK(formula && strcmp(formula, "C2H7N") == 0);
    CHECK(zchem_mol_molhash(a, 99, 0) == NULL && strstr(zchem_last_error(), "hash function"));
    zchem_free(ha);
    zchem_free(hb);
    zchem_free(formula);

    zchem_mol *amide = mol("O=C1NC=CC=C1"), *pyridone = mol("Oc1ccccn1");
    char *t1 = zchem_mol_molhash(amide, ZCHEM_MOLHASH_HET_ATOM_TAUTOMER_V2, 0);
    char *t2 = zchem_mol_molhash(pyridone, ZCHEM_MOLHASH_HET_ATOM_TAUTOMER_V2, 0);
    CHECK(t1 && t2 && strcmp(t1, t2) == 0);
    zchem_free(t1);
    zchem_free(t2);

    char *r1 = zchem_mol_reghash(amide, ZCHEM_REGHASH_TAUTOMER_INSENSITIVE_LAYERS, 0, NULL);
    char *r2 = zchem_mol_reghash(pyridone, ZCHEM_REGHASH_TAUTOMER_INSENSITIVE_LAYERS, 0, NULL);
    CHECK(r1 && r2 && strlen(r1) == 40 && strcmp(r1, r2) == 0);
    char *f1 = zchem_mol_reghash(amide, ZCHEM_REGHASH_ALL_LAYERS, 0, NULL);
    char *f2 = zchem_mol_reghash(pyridone, ZCHEM_REGHASH_ALL_LAYERS, 0, NULL);
    CHECK(f1 && f2 && strcmp(f1, f2) != 0);
    char *e1 = zchem_mol_reghash(amide, ZCHEM_REGHASH_ALL_LAYERS, 0, "batch 7");
    CHECK(e1 && f1 && strcmp(e1, f1) != 0);
    CHECK(zchem_mol_reghash(amide, 7, 0, NULL) == NULL && zchem_mol_reghash(amide, 0, 0, "a\nb") == NULL);
    char *layers = zchem_mol_reghash_layers(a, 0, "x");
    CHECK(layers && strstr(layers, "canonical_smiles\tCCO\n") && strstr(layers, "formula\tC2H6O") && strstr(layers, "escape\tx\n"));
    zchem_free(layers);
    zchem_free(r1);
    zchem_free(r2);
    zchem_free(f1);
    zchem_free(f2);
    zchem_free(e1);
    zchem_mol_free(amide);
    zchem_mol_free(pyridone);
    zchem_mol_free(a);
    zchem_mol_free(b);
    zchem_mol_free(c);
}

static void test_enumerations(void) {
    zchem_mol *m = mol("CC(O)C(N)C");
    uint64_t count = 0;
    CHECK(zchem_mol_stereoisomer_count(m, 0, &count) == 0 && count == 4);
    zchem_mol **isomers = NULL;
    long n = zchem_mol_stereoisomers(m, 0, 0, &isomers);
    CHECK(n == 4 && isomers);
    char *first = n > 0 ? smiles_of(isomers[0]) : NULL;
    CHECK(first && strchr(first, '@'));
    zchem_free(first);
    for (long i = 0; i < n; i++) zchem_mol_free(isomers[i]);
    zchem_free(isomers);
    isomers = NULL;
    n = zchem_mol_stereoisomers(m, 0, 2, &isomers);
    CHECK(n == 2);
    for (long i = 0; i < n; i++) zchem_mol_free(isomers[i]);
    zchem_free(isomers);
    zchem_mol *flat = mol("CC");
    isomers = NULL;
    n = zchem_mol_stereoisomers(flat, 0, 0, &isomers);
    CHECK(n == 1);
    for (long i = 0; i < n; i++) zchem_mol_free(isomers[i]);
    zchem_free(isomers);
    zchem_mol_free(flat);
    zchem_mol_free(m);

    zchem_mol *acid = mol("CC(=O)O");
    int status = -1;
    char *states = zchem_mol_protonation_states(acid, 6.4, 8.4, 1.0, 128, &status);
    CHECK(states && strstr(states, "[O-]") && status == 0);
    zchem_free(states);
    states = zchem_mol_protonation_states(acid, 1.0, 2.0, 1.0, 128, NULL);
    CHECK(states && strcmp(states, "CC(=O)O") == 0);
    zchem_free(states);
    CHECK(zchem_mol_protonation_states(acid, 9.0, 3.0, 1.0, 128, NULL) == NULL && strstr(zchem_last_error(), "invalid options"));
    zchem_mol_free(acid);

    zchem_mol *acetate = mol("[O-]c1ccccc1");
    zchem_mol **structures = NULL;
    n = zchem_mol_resonance_structures(acetate, 0, 0, &structures);
    CHECK(n == 3);
    for (long i = 0; i < n; i++) zchem_mol_free(structures[i]);
    zchem_free(structures);
    zchem_mol_free(acetate);
}

static void test_encodings(void) {
    zchem_mol *m = mol("CCO");
    char *selfies = zchem_mol_to_selfies(m);
    CHECK(selfies && strcmp(selfies, "[C][C][O]") == 0);
    zchem_mol *back = selfies ? zchem_mol_from_selfies(selfies, strlen(selfies)) : NULL;
    CHECK(back && zchem_mol_equals(back, m) == 1);
    CHECK(zchem_mol_from_selfies("[Nope]", 6) == NULL && strstr(zchem_last_error(), "SELFIES"));
    zchem_free(selfies);
    zchem_mol_free(back);
    zchem_mol_free(m);

    char *deep = zchem_smiles_to_deepsmiles("c1ccccc1", 8, 0);
    CHECK(deep && strcmp(deep, "cccccc6") == 0);
    char *smi = deep ? zchem_deepsmiles_to_smiles(deep, strlen(deep), 0) : NULL;
    CHECK(smi && strcmp(smi, "c1ccccc1") == 0);
    zchem_free(smi);
    zchem_free(deep);
    deep = zchem_smiles_to_deepsmiles("CC(C)C(=O)O", 11, ZCHEM_DEEPSMILES_NO_BRANCHES);
    CHECK(deep && strchr(deep, '(') != NULL);
    zchem_free(deep);
    CHECK(zchem_deepsmiles_to_smiles("C%", 2, 0) == NULL && strstr(zchem_last_error(), "DeepSMILES"));
}

static void test_rgroups_and_mmpa(void) {
    zchem_mol *mols[3] = {mol("Cc1ccccc1"), mol("CCc1ccccc1"), mol("CCO")};
    char *table = NULL;
    uint32_t *unmatched = NULL;
    long missed = zchem_rgroup_decompose("c1ccccc1[*:1]", 13, 0, mols, 3, &table, &unmatched);
    CHECK(missed == 1 && unmatched && unmatched[0] == 2);
    CHECK(table && strncmp(table, "index\tCore\tR1\n", 14) == 0 && strstr(table, "\n0\t") && strstr(table, "\n1\t") && !strstr(table, "\n2\t"));
    zchem_free(table);
    zchem_free(unmatched);
    missed = zchem_rgroup_decompose("c1ccccc1", 8, ZCHEM_RGD_CORE_SMARTS, mols, 3, &table, &unmatched);
    CHECK(missed == 1 && table && unmatched);
    zchem_free(table);
    zchem_free(unmatched);
    table = NULL;
    unmatched = NULL;
    CHECK(zchem_rgroup_decompose("c1ccccc1((", 10, 0, mols, 3, &table, &unmatched) == -1 && table == NULL && unmatched == NULL);
    CHECK(strstr(zchem_last_error(), "core"));
    for (int i = 0; i < 3; i++) zchem_mol_free(mols[i]);

    zchem_mol *ether = mol("CCOc1ccccc1");
    char *pairs = zchem_mol_mmpa(ether, 1, 3, 20, NULL);
    CHECK(pairs && strlen(pairs) > 0 && strstr(pairs, "[*:1]") && strchr(pairs, '\t'));
    zchem_free(pairs);
    pairs = zchem_mol_mmpa(ether, 1, 1, 20, "[#6]-[#8]");
    CHECK(pairs && strlen(pairs) > 0);
    zchem_free(pairs);
    CHECK(zchem_mol_mmpa(ether, 0, 3, 20, NULL) == NULL && strstr(zchem_last_error(), "min_cuts"));
    CHECK(zchem_mol_mmpa(ether, 1, 3, 20, "[#6]") == NULL && strstr(zchem_last_error(), "two atoms"));
    zchem_mol_free(ether);
}

static void test_3d(void) {
    zchem_mol *flat = mol("OCCc1ccccc1");
    zchem_mol *a = zchem_mol_embed(flat, 42, 1, 0, NULL);
    zchem_mol *b = zchem_mol_embed(flat, 7, 1, 0, NULL);
    CHECK(a && b);
    uint32_t n = zchem_mol_num_atoms(a);

    CHECK(zchem_descriptors3d_count() == 11 && strcmp(zchem_descriptors3d_name(3), "NPR1") == 0);
    CHECK(zchem_descriptors3d_name(11) == NULL);
    double d[11], unit[11];
    CHECK(zchem_mol_descriptors3d(a, 0, d) == 0 && d[0] > 0 && d[0] <= d[1] && d[1] <= d[2]);
    CHECK(fabs(d[3] - d[0] / d[2]) < 1e-12 && d[5] > 1 && d[10] > 0);
    CHECK(zchem_mol_descriptors3d(a, ZCHEM_DESC3D_NO_MASSES, unit) == 0 && unit[0] != d[0]);
    CHECK(zchem_mol_descriptors3d(flat, 0, d) == -1 && strstr(zchem_last_error(), "coordinates"));

    static const size_t sizes[6] = {192, 80, 210, 224, 114, 273};
    double vec[273];
    for (int kind = 0; kind < 6; kind++) {
        CHECK(zchem_descriptor_vector_size(kind) == sizes[kind]);
        CHECK(zchem_mol_descriptor_vector(a, kind, vec) == 0 && vec[0] == vec[0]);
    }
    CHECK(zchem_descriptor_vector_size(6) == 0 && zchem_mol_descriptor_vector(a, 6, vec) == -1);
    CHECK(zchem_mol_descriptor_vector(flat, ZCHEM_VECTOR_AUTOCORR2D, vec) == 0);
    CHECK(zchem_mol_descriptor_vector(flat, ZCHEM_VECTOR_RDF, vec) == -1);
    double *coulomb = NULL;
    CHECK(zchem_mol_coulomb_matrix(a, &coulomb) == (long)n && coulomb);
    /* Oxygen is atom 0: 0.5 * 8^2.4. */
    CHECK(fabs(coulomb[0] - 0.5 * pow(8, 2.4)) < 1e-9 && fabs(coulomb[1] - coulomb[n]) < 1e-12);
    zchem_free(coulomb);
    /* No atoms: nothing to free. */
    static const char no_atoms[] = "\n  zchem\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n";
    zchem_mol *nothing = zchem_mol_from_molblock(no_atoms, strlen(no_atoms));
    coulomb = (double *)&failures;
    CHECK(nothing && zchem_mol_coulomb_matrix(nothing, &coulomb) == 0 && coulomb == NULL);
    /* Nor is there anything the vectors could stumble over. */
    for (int kind = 0; kind < 6; kind++) CHECK(zchem_mol_descriptor_vector(nothing, kind, vec) == 0);
    zchem_mol_free(nothing);
    /* Atoms on one point: GETAWAY's R matrix has no eigenvalues, which is
     * not a lack of memory. */
    static const char piled[] =
        "\n  zchem\n\n  2  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    1.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.0000    0.0000    1.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "M  END\n";
    zchem_mol *pile = zchem_mol_from_molblock(piled, strlen(piled));
    CHECK(pile && zchem_mol_descriptor_vector(pile, ZCHEM_VECTOR_GETAWAY, vec) == 0 && vec[146] != vec[146]);
    zchem_mol_free(pile);

    double area[3], per_atom[64], sum = 0, lattice[7];
    CHECK(n <= 64 && zchem_mol_sasa(a, -1, 0, area, per_atom) == 0);
    for (uint32_t i = 0; i < n; i++) sum += per_atom[i];
    CHECK(area[0] > 100 && fabs(sum - area[0]) < 1e-6 && fabs(area[1] + area[2] - area[0]) < 1e-6);
    CHECK(zchem_mol_sasa(a, 1.4, 100, per_atom, NULL) == 0 && per_atom[0] == area[0]);
    CHECK(zchem_mol_dclv(a, -1, lattice) == 0 && lattice[0] > 100 && lattice[1] > lattice[2] && lattice[2] > 0);
    CHECK(fabs(lattice[0] - area[0]) / area[0] < 0.1);

    double ua[12], ub[12], ca[60], cb[60], score = 0;
    CHECK(zchem_mol_usr(a, ua) == 0 && zchem_mol_usr(b, ub) == 0 && ua[0] > 0);
    CHECK(zchem_usr_score(ua, ua, 12, NULL, &score) == 0 && fabs(score - 1) < 1e-12);
    CHECK(zchem_usr_score(ua, ub, 12, NULL, &score) == 0 && score > 0 && score < 1);
    CHECK(zchem_mol_usrcat(a, ca) == 0 && zchem_mol_usrcat(b, cb) == 0 && ca[0] == ua[0]);
    double weights[5] = {1, 0, 0, 0, 0}, weighted = 0;
    CHECK(zchem_usr_score(ca, cb, 60, weights, &weighted) == 0 && fabs(weighted - score) < 1e-12);
    CHECK(zchem_usr_score(ca, cb, 50, NULL, &score) == -1);

    double dist = -1, tversky = -1, protrude = -1, oriented = -1;
    CHECK(zchem_shape_distance(a, a, ZCHEM_SHAPE_TANIMOTO, 0, 0, 0, &dist) == 0 && dist == 0);
    CHECK(zchem_shape_distance(a, b, ZCHEM_SHAPE_TANIMOTO, 0, 0, 0, &dist) == 0 && dist > 0 && dist <= 1);
    CHECK(zchem_shape_distance(a, b, ZCHEM_SHAPE_TVERSKY, 0, 1, 1, &tversky) == 0 && fabs(tversky - (1 - dist)) < 1e-12);
    CHECK(zchem_shape_distance(a, b, ZCHEM_SHAPE_PROTRUDE, 0, 0, 0, &protrude) == 0 && protrude >= 0 && protrude <= 1);
    CHECK(zchem_shape_distance(a, b, ZCHEM_SHAPE_ORIENTED_TANIMOTO, ZCHEM_SHAPE_TRY_FLIPS, 0, 0, &oriented) == 0);
    CHECK(oriented >= 0 && oriented < 1);
    CHECK(zchem_shape_distance(a, b, 9, 0, 0, 0, &dist) == -1 && zchem_shape_distance(a, flat, 0, 0, 0, 0, &dist) == -1);

    double tfd = -1, same = -1;
    CHECK(zchem_mol_tfd(a, a, 0, &same) == 0 && same == 0);
    CHECK(zchem_mol_tfd(a, b, 0, &tfd) == 0 && tfd >= 0 && tfd <= 1);
    CHECK(zchem_mol_tfd(a, b, ZCHEM_TFD_NO_WEIGHTS | ZCHEM_TFD_MAX_DEV_SPEC, &tfd) == 0 && tfd >= 0);
    zchem_mol *benzene = mol("c1ccccc1");
    zchem_mol *ring = zchem_mol_embed(benzene, 1, 1, 0, NULL);
    CHECK(ring && zchem_mol_tfd(a, ring, 0, &tfd) == -1 && strstr(zchem_last_error(), "same molecule"));

    /* Open3DAlign brings two conformers of one molecule closer than they were. */
    double o3a_score = 0, rmsd = -1, before = 0, after = 0, kept = -1, xyz[3 * 64], moved[3 * 64];
    CHECK(zchem_shape_distance(b, a, ZCHEM_SHAPE_TANIMOTO, 0, 0, 0, &before) == 0);
    CHECK(zchem_mol_coords(b, xyz) == 3);
    CHECK(zchem_mol_o3a(b, a, ZCHEM_O3A_NO_MOVE, &o3a_score, &kept) == 0 && o3a_score > 0 && kept >= 0);
    CHECK(zchem_mol_coords(b, moved) == 3 && memcmp(xyz, moved, 3 * n * sizeof(double)) == 0);
    CHECK(zchem_mol_o3a(b, a, 0, NULL, &rmsd) == 0 && fabs(rmsd - kept) < 1e-9);
    CHECK(zchem_shape_distance(b, a, ZCHEM_SHAPE_TANIMOTO, 0, 0, 0, &after) == 0 && after < before);
    CHECK(zchem_mol_o3a(ring, a, ZCHEM_O3A_CRIPPEN | ZCHEM_O3A_REFLECT, &o3a_score, &rmsd) == 0 && o3a_score > 0);
    CHECK(zchem_mol_o3a(flat, a, 0, NULL, NULL) == -1 && strlen(zchem_last_error()) > 0);

    zchem_mol_free(ring);
    zchem_mol_free(benzene);
    zchem_mol_free(b);
    zchem_mol_free(a);
    zchem_mol_free(flat);
}

static void test_scaffolds_and_building(void) {
    zchem_mol *amine = mol("c1ccccc1CCN");
    zchem_mol *alcohol = mol("c1ccccc1CCO");
    double mces[3] = {-1, -1, -1};
    int timed_out = -1;
    char *smarts = zchem_rascal_mces(amine, alcohol, ZCHEM_RASCAL_CANONICAL_ORDER, 0.7, 0, mces, &timed_out);
    CHECK(smarts && strlen(smarts) > 0 && mces[1] == 8 && mces[2] == 8 && timed_out == 0);
    /* Johnson: (8 + 8)^2 / ((9 + 9) * (9 + 9)). */
    CHECK(fabs(mces[0] - 256.0 / 324.0) < 1e-12);
    zchem_query *common = zchem_query_from_smarts(smarts, strlen(smarts));
    CHECK(common && zchem_has_substruct_match(amine, common, 0) == 1 && zchem_has_substruct_match(alcohol, common, 0) == 1);
    zchem_query_free(common);
    zchem_free(smarts);
    smarts = zchem_rascal_mces(amine, alcohol, 0, 0.95, 0, mces, NULL);
    CHECK(smarts && strlen(smarts) == 0 && mces[1] == 0);
    zchem_free(smarts);

    double fraggle = -1;
    char *part = NULL;
    CHECK(zchem_fraggle_similarity(amine, alcohol, -1, &fraggle, &part) == 0 && fraggle > 0.5 && fraggle <= 1);
    CHECK(part && strchr(part, '*'));
    zchem_free(part);
    CHECK(zchem_fraggle_similarity(amine, amine, 0.8, &fraggle, NULL) == 0 && fabs(fraggle - 1) < 1e-12);

    zchem_mol *indole = mol("c1ccc2[nH]ccc2c1CCc1ccccc1");
    char *tree = zchem_mol_scaffold_tree(indole, 0);
    CHECK(tree && strcmp(tree, "c1cc2c(cccc2[nH]1)CCc1ccccc1\t3\tnone\n"
                               "c1cc2ccccc2[nH]1\t2\toriginal rule 03\n"
                               "c1cc[nH]c1\t1\toriginal rule 08") == 0);
    zchem_free(tree);
    zchem_mol *chain = mol("CCO");
    tree = zchem_mol_scaffold_tree(chain, ZCHEM_SCAFFOLD_TREE_RULE7);
    CHECK(tree && strlen(tree) == 0);
    zchem_free(tree);

    zchem_mol *inputs[2] = {indole, amine};
    char *nodes = NULL, *edges = NULL;
    long n_nodes = zchem_scaffold_network(inputs, 2, 0, &nodes, &edges);
    CHECK(n_nodes > 4 && nodes && edges && strstr(nodes, "c1ccccc1\t") && strstr(edges, "\tFragment"));
    CHECK(strstr(edges, "\tGeneric") && strstr(nodes, "*"));
    zchem_free(nodes);
    zchem_free(edges);
    long fewer = zchem_scaffold_network(inputs, 2, ZCHEM_NETWORK_NO_GENERIC | ZCHEM_NETWORK_NO_WITH_ATTACHMENTS, &nodes, &edges);
    CHECK(fewer > 0 && fewer < n_nodes && !strstr(edges, "Generic"));
    zchem_free(nodes);
    zchem_free(edges);
    CHECK(zchem_scaffold_network(inputs, 2, ZCHEM_NETWORK_NO_WITHOUT_ATTACHMENTS | ZCHEM_NETWORK_NO_WITH_ATTACHMENTS, &nodes, &edges) == -1);
    CHECK(nodes == NULL && edges == NULL && strstr(zchem_last_error(), "attachment"));
    CHECK(zchem_scaffold_network(inputs, 2, ZCHEM_NETWORK_BRICS, &nodes, &edges) > 0);
    zchem_free(nodes);
    zchem_free(edges);

    zchem_mol *left = mol("[*:1]CC"), *right = mol("[*:1]c1ccccc1"), *both = mol("C[1*].[1*]O");
    zchem_mol *parts[2] = {left, right}, *one[1] = {both};
    zchem_mol *joined = zchem_molzip(parts, 2, ZCHEM_MOLZIP_ATOM_MAP);
    char *smi = joined ? zchem_mol_to_smiles(joined, ZCHEM_SMILES_DEFAULT) : NULL;
    CHECK(smi && strcmp(smi, "CCc1ccccc1") == 0);
    zchem_free(smi);
    zchem_mol_free(joined);
    joined = zchem_molzip(one, 1, ZCHEM_MOLZIP_ISOTOPE);
    smi = joined ? zchem_mol_to_smiles(joined, ZCHEM_SMILES_DEFAULT) : NULL;
    CHECK(smi && strcmp(smi, "CO") == 0);
    zchem_free(smi);
    zchem_mol_free(joined);
    zchem_mol *thrice = mol("[*:1]C.[*:1]N.[*:1]O");
    zchem_mol *three[1] = {thrice};
    CHECK(zchem_molzip(three, 1, ZCHEM_MOLZIP_ATOM_MAP) == NULL && strstr(zchem_last_error(), "labels"));
    zchem_mol_free(thrice);
    CHECK(zchem_molzip(parts, 2, 7) == NULL);

    const char *variable = "*C1CCCCC1.CO |m:0:7.8|";
    zchem_mol **made = NULL;
    long n_made = zchem_enumerate(variable, strlen(variable), ZCHEM_ENUMERATE_CXSMILES, 0, &made);
    CHECK(n_made == 2 && made);
    if (n_made == 2) {
        char *first = zchem_mol_to_smiles(made[0], ZCHEM_SMILES_DEFAULT);
        char *second = zchem_mol_to_smiles(made[1], ZCHEM_SMILES_DEFAULT);
        CHECK(first && second && strcmp(first, "OCC1CCCCC1") == 0 && strcmp(second, "COC1CCCCC1") == 0);
        zchem_free(first);
        zchem_free(second);
    }
    for (long i = 0; i < n_made; i++) zchem_mol_free(made[i]);
    zchem_free(made);
    CHECK(zchem_enumerate("C1CC", 4, ZCHEM_ENUMERATE_CXSMILES, 0, &made) == -1 && made == NULL);
    CHECK(zchem_enumerate("CCO", 3, 5, 0, &made) == -1);
    zchem_mol *plain = mol("CCO");
    char *block = zchem_mol_to_molblock(plain, 0);
    /* Nothing to enumerate gives no molecule, as RDKit's empty bundle. */
    CHECK(block && zchem_enumerate(block, strlen(block), ZCHEM_ENUMERATE_MOLBLOCK, 0, &made) == 0);
    zchem_free(made);
    zchem_free(block);

    zchem_mol *fluorinated = mol("OC1CCC(CC1)C(F)(F)F");
    CHECK(zchem_mol_abbreviate(fluorinated, 0, -1) == 0 && zchem_mol_num_atoms(fluorinated) == 8);
    smi = zchem_mol_to_smiles(fluorinated, ZCHEM_SMILES_CX);
    CHECK(smi && strstr(smi, "$CF3;") && smi[0] == '*');
    zchem_free(smi);
    zchem_mol *small = mol("CC(F)(F)F");
    CHECK(zchem_mol_abbreviate(small, 0, -1) == 0 && zchem_mol_num_atoms(small) == 5);
    CHECK(zchem_mol_abbreviate(small, 0, 1.0) == 0 && zchem_mol_num_atoms(small) == 2);
    CHECK(zchem_mol_abbreviate(chain, ZCHEM_ABBREVIATE_LINKERS, -1) == 0 && zchem_mol_num_atoms(chain) == 3);

    const char *amidation = "[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][NH2:6]>>[CH3:1][C:2](=[O:3])[NH:6][CH3:5]";
    char *templ = zchem_reaction_template(amidation, strlen(amidation));
    CHECK(templ && strcmp(templ, "[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:6]-[C;D1;H3:5]>>"
                                 "[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[OH;D1;+0:4].[C;D1;H3:5]-[NH2;D1;+0:6]") == 0);
    if (templ) {
        char *precursors = zchem_retro_run(templ, strlen(templ), "CNC(C)=O", 8);
        CHECK(precursors && strcmp(precursors, "CC(=O)O.CN") == 0);
        zchem_free(precursors);
        precursors = zchem_retro_run(templ, strlen(templ), "CCCC", 4);
        CHECK(precursors && strlen(precursors) == 0);
        zchem_free(precursors);
        CHECK(zchem_retro_run(templ, strlen(templ), "C1CC", 4) == NULL && strstr(zchem_last_error(), "SMILES"));
    }
    zchem_free(templ);
    CHECK(zchem_retro_run("CC", 2, "CCO", 3) == NULL && strstr(zchem_last_error(), "template"));
    CHECK(zchem_reaction_template("CCO", 3) == NULL && strstr(zchem_last_error(), "reaction SMILES"));
    const char *unchanged = "[CH3:1][OH:2]>>[CH3:1][OH:2]";
    CHECK(zchem_reaction_template(unchanged, strlen(unchanged)) == NULL && strstr(zchem_last_error(), "no template"));

    zchem_mol_free(small);
    zchem_mol_free(fluorinated);
    zchem_mol_free(plain);
    zchem_mol_free(both);
    zchem_mol_free(right);
    zchem_mol_free(left);
    zchem_mol_free(chain);
    zchem_mol_free(indole);
    zchem_mol_free(alcohol);
    zchem_mol_free(amine);
}

static void test_dataset_tools(void) {
    const char *spec = "morgan:radius=2,size=64;maccs;desc";
    zchem_featurizer *f = zchem_featurizer_new(spec, strlen(spec));
    CHECK(f != NULL);
    size_t columns = zchem_featurizer_columns(f);
    CHECK(columns > 64 + 167 && zchem_featurizer_all_bits(f) == 0);
    char *names = zchem_featurizer_column_names(f);
    size_t lines = 1;
    for (const char *c = names; c && *c; c++) lines += *c == '\n';
    CHECK(names && lines == columns && strncmp(names, "morgan2_0\n", 10) == 0 && strstr(names, "\nmaccs_166\n"));
    zchem_free(names);
    zchem_mol *aspirin = mol("CC(=O)Oc1ccccc1C(=O)O");
    double *row = malloc(columns * sizeof(double));
    CHECK(row && zchem_featurizer_compute(f, aspirin, row) == 0);
    uint8_t bits[8];
    CHECK(zchem_mol_fingerprint(aspirin, ZCHEM_FP_MORGAN, 2, 64, bits) == 0);
    int same = 1, keys = 0;
    for (int i = 0; i < 64; i++) same &= row[i] == ((bits[i / 8] >> (i % 8)) & 1);
    for (int i = 64; i < 64 + 167; i++) keys += row[i] != 0;
    CHECK(same && keys > 10 && row[64] == 0);
    free(row);
    zchem_featurizer_free(f);
    zchem_featurizer_free(NULL);
    f = zchem_featurizer_new("pattern:size=128;maccs", 22);
    CHECK(f && zchem_featurizer_all_bits(f) == 1 && zchem_featurizer_columns(f) == 128 + 167);
    zchem_featurizer_free(f);
    CHECK(zchem_featurizer_new("morgan;colours", 14) == NULL && strstr(zchem_last_error(), "colours"));
    CHECK(zchem_featurizer_new("", 0) == NULL && strstr(zchem_last_error(), "spec"));

    static const char *const smiles[10] = {"c1ccccc1C", "c1ccccc1CC", "c1ccccc1CCC", "c1ccccc1O",   "c1ccccc1N",
                                           "C1CCCCC1C", "C1CCCCC1O", "c1ccncc1C",   "c1ccncc1CC", "CCO"};
    zchem_mol *mols[10], *reversed[10];
    for (int i = 0; i < 10; i++) mols[i] = mol(smiles[i]);
    for (int i = 0; i < 10; i++) reversed[i] = mols[9 - i];
    uint8_t set[10], again[10], back[10];
    int counts[3] = {0, 0, 0};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_RANDOM, 0, NULL, 0, 7, 0, NULL, NULL, set) == 0);
    for (int i = 0; i < 10; i++) counts[set[i] < 3 ? set[i] : 0]++;
    CHECK(counts[0] == 8 && counts[1] == 1 && counts[2] == 1);
    CHECK(zchem_split(reversed, 10, ZCHEM_SPLIT_RANDOM, 0, NULL, 0, 7, 0, NULL, NULL, back) == 0);
    same = 1;
    for (int i = 0; i < 10; i++) same &= back[9 - i] == set[i];
    CHECK(same);
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_RANDOM, 0, NULL, 0, 8, 0, NULL, NULL, again) == 0);
    CHECK(memcmp(set, again, 10) != 0);

    /* Scaffolds stay together: the five benzenes, the two cyclohexanes, the two pyridines. */
    static const double half[2] = {0.5, 0.5};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_SCAFFOLD, 0, half, 2, 0, 0, NULL, NULL, set) == 0);
    CHECK(set[0] == 0 && set[1] == 0 && set[2] == 0 && set[3] == 0 && set[4] == 0);
    CHECK(set[5] == set[6] && set[7] == set[8] && set[5] != 0 && set[5] < 3);
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_SCAFFOLD_BALANCED, ZCHEM_SPLIT_GENERIC_SCAFFOLD, half, 2, 3, 0, NULL, NULL, set) == 0);
    /* Generic scaffolds: all six-membered rings are one group. */
    CHECK(set[0] == set[5] && set[0] == set[7]);

    static const uint32_t groups[10] = {40, 40, 40, 40, 7, 7, 7, 900, 900, 900};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_GROUPS, 0, half, 2, 0, 0, groups, NULL, set) == 0);
    CHECK(set[0] == set[3] && set[4] == set[6] && set[7] == set[9] && set[0] == 0);
    static const uint32_t classes[10] = {1, 1, 1, 1, 1, 0, 0, 0, 0, 0};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_STRATIFIED, 0, half, 2, 1, 0, classes, NULL, set) == 0);
    int in_train[2] = {0, 0};
    for (int i = 0; i < 10; i++) in_train[classes[i]] += set[i] == 0;
    CHECK(in_train[0] >= 2 && in_train[0] <= 3 && in_train[1] >= 2 && in_train[1] <= 3);
    static const double when[10] = {2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018, 2019};
    static const double thirds[3] = {0.6, 0.2, 0.2};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_TIME, 0, thirds, 3, 0, 0, NULL, when, set) == 0);
    CHECK(set[0] == 0 && set[5] == 0 && set[6] == 1 && set[7] == 1 && set[8] == 2 && set[9] == 2);

    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_RANDOM, 0, NULL, 0, 0, 5, NULL, NULL, set) == 0);
    int fold[5] = {0, 0, 0, 0, 0};
    for (int i = 0; i < 10; i++) fold[set[i] < 5 ? set[i] : 0]++;
    CHECK(fold[0] == 2 && fold[1] == 2 && fold[2] == 2 && fold[3] == 2 && fold[4] == 2);

    static const double bad[2] = {0.5, 0.2};
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_RANDOM, 0, bad, 2, 0, 0, NULL, NULL, set) == -1 && strstr(zchem_last_error(), "fractions"));
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_RANDOM, 0, NULL, 0, 0, 1, NULL, NULL, set) == -1 && strstr(zchem_last_error(), "folds"));
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_TIME, 0, NULL, 0, 0, 0, NULL, NULL, set) == -1 && strstr(zchem_last_error(), "value"));
    CHECK(zchem_split(mols, 10, ZCHEM_SPLIT_GROUPS, 0, NULL, 0, 0, 0, NULL, NULL, set) == -1 && strstr(zchem_last_error(), "group"));
    CHECK(zchem_split(mols, 10, 9, 0, NULL, 0, 0, 0, NULL, NULL, set) == -1);
    for (int i = 0; i < 10; i++) zchem_mol_free(mols[i]);
    zchem_mol_free(aspirin);
}

static void test_libraries(void) {
    static const char *const smiles[6] = {"c1ccccc1O", "CCO", "c1ccccc1N", "CC(=O)O", "c1ccncc1", "OCCc1ccccc1"};
    zchem_sublib *lib = zchem_sublib_new(0);
    CHECK(lib && zchem_sublib_size(lib) == 0);
    for (int i = 0; i < 6; i++) {
        zchem_mol *m = mol(smiles[i]);
        CHECK(zchem_sublib_add(lib, m, i == 1 ? "ethanol" : NULL) == i);
        zchem_mol_free(m);
    }
    CHECK(zchem_sublib_size(lib) == 6);
    zchem_query *benzene = zchem_query_from_smarts("c1ccccc1", 8);
    zchem_query *hydroxyl = zchem_query_from_smarts("[OH]", 4);
    zchem_query *iodine = zchem_query_from_smarts("I", 1);
    uint32_t *hits = NULL;
    CHECK(zchem_sublib_matches(lib, benzene, 0, 0, &hits) == 3 && hits && hits[0] == 0 && hits[1] == 2 && hits[2] == 5);
    zchem_free(hits);
    CHECK(zchem_sublib_matches(lib, hydroxyl, 0, 2, &hits) == 2 && hits && hits[0] == 0 && hits[1] == 1);
    zchem_free(hits);
    CHECK(zchem_sublib_matches(lib, iodine, 0, 0, &hits) == 0 && hits == NULL);
    char *label = zchem_sublib_label(lib, 1);
    CHECK(label && strcmp(label, "ethanol") == 0);
    zchem_free(label);
    label = zchem_sublib_label(lib, 0);
    CHECK(label && strlen(label) == 0 && zchem_sublib_label(lib, 6) == NULL);
    zchem_free(label);
    zchem_mol *stored = zchem_sublib_mol(lib, 5);
    char *smi = stored ? zchem_mol_to_smiles(stored, ZCHEM_SMILES_DEFAULT) : NULL;
    CHECK(smi && strcmp(smi, "OCCc1ccccc1") == 0 && zchem_sublib_mol(lib, 6) == NULL);
    zchem_free(smi);
    zchem_mol_free(stored);

    size_t len = 0;
    uint8_t *bytes = zchem_sublib_to_bytes(lib, &len);
    zchem_sublib *copy = bytes ? zchem_sublib_from_bytes(bytes, len) : NULL;
    CHECK(bytes && len > 64 && copy && zchem_sublib_size(copy) == 6);
    CHECK(copy && zchem_sublib_matches(copy, benzene, 0, 0, &hits) == 3);
    zchem_free(hits);
    CHECK(zchem_sublib_from_bytes(bytes, 10) == NULL && strstr(zchem_last_error(), "library"));
    zchem_free(bytes);
    zchem_sublib_free(copy);
    zchem_sublib_free(lib);
    zchem_sublib_free(NULL);
    lib = zchem_sublib_new(ZCHEM_SUBLIB_SMILES);
    zchem_mol *phenol = mol("c1ccccc1O");
    CHECK(lib && zchem_sublib_add(lib, phenol, "phenol") == 0 && zchem_sublib_matches(lib, hydroxyl, 0, 0, &hits) == 1);
    zchem_free(hits);
    zchem_sublib_free(lib);
    zchem_query_free(iodine);
    zchem_query_free(hydroxyl);
    zchem_query_free(benzene);

    /* Two families, and two molecules without a neighbour. */
    static const char *const family[7] = {"c1ccccc1CCN", "c1ccccc1CCO", "c1ccccc1CCC", "C1CCCCC1C(=O)OC",
                                          "C1CCCCC1C(=O)OCC", "C1CCCCC1C(=O)NC", "S"};
    zchem_mol *mols[7];
    for (int i = 0; i < 7; i++) mols[i] = mol(family[i]);
    char *clusters = zchem_rascal_cluster(mols, 7, 0, -1);
    CHECK(clusters && strcmp(clusters, "0 1 2\n3 4\n5 6") == 0);
    zchem_free(clusters);
    clusters = zchem_rascal_cluster(mols, 7, ZCHEM_RASCAL_CLUSTER_BUTINA, 0.7);
    int seen[7] = {0, 0, 0, 0, 0, 0, 0}, lines = 1;
    for (const char *c = clusters; c && *c; c++) {
        if (*c >= '0' && *c <= '6') seen[*c - '0']++;
        lines += *c == '\n';
    }
    CHECK(clusters && lines == 4 && seen[0] == 1 && seen[1] == 1 && seen[2] == 1 && seen[3] == 1 && seen[4] == 1 && seen[5] == 1 && seen[6] == 1);
    zchem_free(clusters);
    for (int i = 0; i < 7; i++) zchem_mol_free(mols[i]);

    /* A search cut short says so. */
    zchem_mol *phenolate = mol("[O-]c1ccc(cc1)C=CC=CC=O");
    zchem_mol **structures = NULL;
    int truncated = -1;
    long all = zchem_mol_resonance_structures_limited(phenolate, 0, 0, 0, &truncated, &structures);
    CHECK(all > 1 && truncated == 0);
    for (long i = 0; i < all; i++) zchem_mol_free(structures[i]);
    zchem_free(structures);
    long some = zchem_mol_resonance_structures_limited(phenolate, 0, 0, 3, &truncated, &structures);
    CHECK(some >= 0 && some <= all && truncated == 1);
    for (long i = 0; i < some; i++) zchem_mol_free(structures[i]);
    zchem_free(structures);
    zchem_mol_free(phenolate);
    zchem_mol_free(phenol);
}

static void test_conformers_and_features(void) {
    zchem_mol *flat = mol("OCCc1ccccc1");
    zchem_mol **confs = NULL;
    double *energies = NULL;
    long n = zchem_mol_embed_multiple(flat, 42, 6, 0, 0, &confs, &energies);
    CHECK(n > 1 && n <= 6 && confs && energies);
    if (n > 1) {
        for (long i = 1; i < n; i++) CHECK(energies[i - 1] <= energies[i] + 1e-9);
        CHECK(zchem_mol_num_atoms(confs[0]) > zchem_mol_num_atoms(flat));
        /* The first conformer of a set does not depend on how many were asked for. */
        double pair = -1, rms[15], tfd[15], best = -1;
        size_t m = (size_t)n * ((size_t)n - 1) / 2;
        CHECK(zchem_conformer_rmsd_matrix(confs, (size_t)n, 0, rms) == 0);
        CHECK(zchem_mol_best_rms(confs[1], confs[0], ZCHEM_RMS_HEAVY_ATOMS, &best) == 0 && fabs(rms[0] - best) < 1e-6);
        CHECK(zchem_conformer_tfd_matrix(confs, (size_t)n, 0, tfd) == 0);
        CHECK(zchem_mol_tfd(confs[1], confs[0], 0, &pair) == 0 && fabs(tfd[0] - pair) < 1e-9);
        for (size_t i = 0; i < m; i++) CHECK(rms[i] >= 0 && tfd[i] >= 0 && tfd[i] <= 1);
        double all_atoms[15];
        CHECK(zchem_conformer_rmsd_matrix(confs, (size_t)n, ZCHEM_CONFORMER_RMS_ALL_ATOMS | ZCHEM_CONFORMER_RMS_NO_SYMMETRY, all_atoms) == 0);
        CHECK(all_atoms[0] >= rms[0] - 1e-9);
        uint32_t cluster_of[6], centroids[6];
        long everything = zchem_cluster_distances(rms, (size_t)n, 100, 0, cluster_of, centroids);
        long nothing = zchem_cluster_distances(rms, (size_t)n, 0, 0, cluster_of, centroids);
        CHECK(everything == 1 && nothing == n);
        zchem_mol *pair_of[2] = {confs[0], flat};
        CHECK(zchem_conformer_rmsd_matrix(pair_of, 2, 0, rms) == -1 && strstr(zchem_last_error(), "coordinates"));
    }
    /* Nothing is 5 Angstrom from the first conformer: pruning leaves it alone. */
    zchem_mol **kept = NULL;
    long pruned = zchem_mol_embed_multiple(flat, 42, 6, 5.0, 0, &kept, NULL);
    CHECK(pruned == 1 && kept);
    for (long i = 0; i < pruned; i++) zchem_mol_free(kept[i]);
    zchem_free(kept);

    zchem_mol *conformer = n > 0 ? confs[0] : NULL;
    char *features = conformer ? zchem_mol_features(conformer, NULL) : NULL;
    CHECK(features && strstr(features, "Donor\tSingleAtomDonor\t0\t") && strstr(features, "Aromatic\tArom6\t3,4,5,6,7,8\t"));
    CHECK(features && strstr(features, "Acceptor\tSingleAtomAcceptor\t0\t"));
    zchem_free(features);
    features = zchem_mol_features(flat, "Aromatic");
    CHECK(features && strcmp(features, "Aromatic\tArom6\t3,4,5,6,7,8\t\t\t") == 0);
    zchem_free(features);

    /* A donor and a ring: found whatever the distance, and within the right one. */
    char *matches = conformer ? zchem_mol_pharmacophore_matches(conformer, "Donor,Aromatic", NULL, 0, 0, 0) : NULL;
    CHECK(matches && strcmp(matches, "Donor@0 Aromatic@3,4,5,6,7,8") == 0);
    zchem_free(matches);
    static const double near[4] = {0, 1, 0.0, 1.0}, anywhere[4] = {0, 1, 0.0, 20.0}, bad[4] = {0, 5, 0.0, 1.0};
    matches = conformer ? zchem_mol_pharmacophore_matches(conformer, "Donor,Aromatic", near, 1, 0, 0) : NULL;
    CHECK(matches && strlen(matches) == 0);
    zchem_free(matches);
    matches = conformer ? zchem_mol_pharmacophore_matches(conformer, "Donor,Aromatic", anywhere, 1, 0, 0) : NULL;
    CHECK(matches && strlen(matches) > 0);
    zchem_free(matches);
    matches = zchem_mol_pharmacophore_matches(flat, "Donor,Aromatic", NULL, 0, ZCHEM_PHARMACOPHORE_NO_3D, 0);
    CHECK(matches && strlen(matches) > 0);
    zchem_free(matches);
    CHECK(zchem_mol_pharmacophore_matches(flat, "Donor,Aromatic", NULL, 0, 0, 0) == NULL && strstr(zchem_last_error(), "coordinates"));
    CHECK(zchem_mol_pharmacophore_matches(flat, "Donor,Colour", NULL, 0, 0, 0) == NULL && strstr(zchem_last_error(), "Colour"));
    CHECK(conformer && zchem_mol_pharmacophore_matches(conformer, "Donor,Aromatic", bad, 1, 0, 0) == NULL);

    double self = -1, other = -1, closest = -1;
    if (n > 1) {
        CHECK(zchem_featmap_score(confs[0], confs[0], ZCHEM_FEATMAP_ALL, &self) == 0 && self > 2);
        CHECK(zchem_featmap_score(confs[0], confs[1], ZCHEM_FEATMAP_ALL, &other) == 0 && other >= 0 && other <= self + 1e-9);
        CHECK(zchem_featmap_score(confs[0], confs[1], ZCHEM_FEATMAP_CLOSEST, &closest) == 0 && closest <= other + 1e-9);
        CHECK(zchem_featmap_score(confs[0], flat, 0, &other) == -1 && zchem_featmap_score(confs[0], confs[1], 7, &other) == -1);
    }
    for (long i = 0; i < n; i++) zchem_mol_free(confs[i]);
    zchem_free(confs);
    zchem_free(energies);
    zchem_mol_free(flat);
}

static void test_lenient(void) {
    const char *five = "CC(C)(C)(C)C";
    CHECK(zchem_mol_from_smiles_flags(five, strlen(five), 0) == NULL && strstr(zchem_last_error(), "valence"));
    zchem_mol *m = zchem_mol_from_smiles_flags(five, strlen(five), ZCHEM_READ_LENIENT);
    CHECK(m != NULL);
    CHECK(zchem_mol_warnings(m) == ZCHEM_WARN_OVER_VALENCE);
    CHECK(zchem_mol_atom_warnings(m, 1) == ZCHEM_WARN_OVER_VALENCE && zchem_mol_atom_warnings(m, 0) == 0);
    CHECK(zchem_mol_atom_warnings(m, 99) == -1 && strstr(zchem_last_error(), "range"));
    char *smi = zchem_mol_to_smiles(m, 0);
    CHECK(smi && strcmp(smi, five) == 0);
    zchem_free(smi);

    const char *pyrrole = "C1=CC=CC=C1c1ccnc1";
    zchem_mol *p = zchem_mol_from_smiles_flags(pyrrole, strlen(pyrrole), ZCHEM_READ_LENIENT);
    CHECK(p && zchem_mol_warnings(p) == ZCHEM_WARN_NOT_KEKULIZED);
    CHECK(p && zchem_mol_atom_warnings(p, 0) == 0);
    zchem_mol *clean = mol("CCO");
    CHECK(zchem_mol_warnings(clean) == 0);
    const char *sulfonium = "C[S@+]1CCC(C)C1";
    zchem_mol *rd = zchem_mol_from_smiles_flags(sulfonium, strlen(sulfonium), ZCHEM_READ_RDKIT_SMILES);
    zchem_mol *rd_old = zchem_mol_from_rdkit_smiles(sulfonium, strlen(sulfonium));
    CHECK(rd && rd_old && zchem_mol_equals(rd, rd_old) == 1);

    /* Molfiles and SD files. */
    char *block = zchem_mol_to_molblock(m, 0);
    CHECK(block && zchem_mol_from_molblock(block, strlen(block)) == NULL);
    zchem_mol *back = block ? zchem_mol_from_molblock_flags(block, strlen(block), ZCHEM_READ_LENIENT) : NULL;
    CHECK(back && zchem_mol_equals(back, m) == 1 && zchem_mol_warnings(back) == ZCHEM_WARN_OVER_VALENCE);
    zchem_free(block);
    zchem_mol *both[2] = {m, clean};
    char *sdf = zchem_mols_to_sdf(both, 2);
    zchem_mol **read = NULL;
    size_t skipped = 0;
    CHECK(sdf && zchem_mols_from_sdf(sdf, strlen(sdf), ZCHEM_SDF_SKIP_BAD, &read, &skipped) == 1 && skipped == 1);
    if (read) zchem_mol_free(read[0]);
    zchem_free(read);
    read = NULL;
    CHECK(sdf && zchem_mols_from_sdf(sdf, strlen(sdf), ZCHEM_READ_LENIENT, &read, &skipped) == 2 && skipped == 0);
    if (read) {
        CHECK(zchem_mol_warnings(read[0]) == ZCHEM_WARN_OVER_VALENCE && zchem_mol_warnings(read[1]) == 0);
        zchem_mol_free(read[0]);
        zchem_mol_free(read[1]);
    }
    zchem_free(read);
    zchem_free(sdf);

    /* A CCD component. */
    const char *cif =
        "data_CF5\n"
        "loop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
        "C1 C\nF1 F\nF2 F\nF3 F\nF4 F\nF5 F\n"
        "loop_\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n"
        "C1 F1 SING\nC1 F2 SING\nC1 F3 SING\nC1 F4 SING\nC1 F5 SING\n";
    CHECK(zchem_mol_from_ccd(cif, strlen(cif), 0) == NULL && strstr(zchem_last_error(), "atom C1"));
    zchem_mol *cf5 = zchem_mol_from_ccd(cif, strlen(cif), ZCHEM_READ_LENIENT);
    smi = cf5 ? zchem_mol_to_smiles(cf5, 0) : NULL;
    CHECK(smi && strcmp(smi, "FC(F)(F)(F)F") == 0 && zchem_mol_atom_warnings(cf5, 0) == ZCHEM_WARN_OVER_VALENCE);
    zchem_free(smi);
    CHECK(zchem_mol_from_ccd("data_A\n", 7, 0) == NULL && strstr(zchem_last_error(), "chem_comp_atom"));

    zchem_mol_free(cf5);
    zchem_mol_free(back);
    zchem_mol_free(rd);
    zchem_mol_free(rd_old);
    zchem_mol_free(clean);
    zchem_mol_free(p);
    zchem_mol_free(m);
}

int main(void) {
    CHECK(strlen(zchem_version()) > 0);
    test_conversion();
    test_descriptors();
    test_search();
    test_fingerprints();
    test_standardize();
    test_standardize_pipeline();
    test_embed();
    test_mcs();
    test_reactions_and_cx();
    test_equality_and_formats();
    test_fragmentation_and_filters();
    test_picking();
    test_mmff_and_alignment();
    test_names_and_fields();
    test_documents();
    test_inchi();
    test_hashes();
    test_enumerations();
    test_encodings();
    test_rgroups_and_mmpa();
    test_3d();
    test_scaffolds_and_building();
    test_dataset_tools();
    test_libraries();
    test_conformers_and_features();
    test_lenient();
    if (failures == 0) printf("C interface: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
