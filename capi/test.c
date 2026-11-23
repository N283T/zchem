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
    if (failures == 0) printf("C interface: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
