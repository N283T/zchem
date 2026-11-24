// region: js
import { init, Mol, FingerprintType } from "./zchem.js";

await init();

const mol = Mol.fromSmiles("OC(=O)c1ccccc1OC(C)=O");
console.log(mol.toSmiles(), mol.formula);
console.log(mol.hasSubstructMatch("C(=O)[OH]"));

const other = Mol.fromSmiles("OC(=O)c1ccccc1O");
const fp = mol.fingerprint(FingerprintType.MORGAN);
console.log(fp.tanimoto(other.fingerprint()).toFixed(4));

mol.free();
other.free();
// endregion
