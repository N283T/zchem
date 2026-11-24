#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <zchem.h>

int main(void) {
    const char *text = "OC(=O)c1ccccc1OC(C)=O";
    // region: c_mol
    zchem_mol *mol = zchem_mol_from_smiles(text, strlen(text));
    if (!mol) {
        fprintf(stderr, "%s\n", zchem_last_error());
        return 1;
    }
    char *smiles = zchem_mol_to_smiles(mol, ZCHEM_SMILES_DEFAULT); /* canonical */
    double logp;
    zchem_mol_descriptor(mol, ZCHEM_CRIPPEN_LOGP, &logp);
    printf("%s logP=%.3f atoms=%u\n", smiles, logp, zchem_mol_num_atoms(mol));
    // endregion

    // region: c_match
    const char *pattern = "C(=O)[OH]";
    zchem_query *acid = zchem_query_from_smarts(pattern, strlen(pattern));
    int found = zchem_has_substruct_match(mol, acid, ZCHEM_MATCH_DEFAULT);
    printf("carboxylic acid: %d\n", found);
    // endregion

    // region: c_fp
    uint8_t fp[256]; /* 2048 bits */
    size_t size = zchem_fingerprint_bytes(ZCHEM_FP_MORGAN, 2048);
    zchem_mol_fingerprint(mol, ZCHEM_FP_MORGAN, 2, 2048, fp);
    printf("fingerprint bytes: %zu, self similarity %.1f\n", size, zchem_tanimoto(fp, fp, size));
    // endregion

    zchem_free(smiles);
    zchem_query_free(acid);
    zchem_mol_free(mol);
    return 0;
}
