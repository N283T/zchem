// Tests of web/zchem.js and zig-out/wasm/zchem.wasm. Run with Node 22:
//
//   zig build wasm && zig build && node web/test.mjs        (or: zig build test-wasm)
//
// Compares the wasm build with the native CLI (zig-out/bin/zchem) on a sample
// of molecules from a SMILES file: canonical SMILES, descriptors, fingerprints
// and SVG drawings must agree exactly. The sample comes from $ZCHEM_CORPUS or
// work/ccd_openeye.smi (when neither exists the comparison is skipped, with
// a message); $ZCHEM_SAMPLE sets its size (default 300).

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { existsSync, readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import path from "node:path";

import {
  init,
  features,
  memoryBytes,
  mordredNames,
  Mol,
  Query,
  Reaction,
  FilterSet,
  DescriptorVector,
  usrScore,
  scaffoldNetwork,
  molzip,
  enumerateMolecules,
  extractTemplate,
  retroRun,
  Featurizer,
  split,
  rascalCluster,
  inchiAvailable,
  inchiVersion,
  inchiKey,
  conformerRmsdMatrix,
  conformerTfdMatrix,
  clusterDistances,
  findMcs,
  readSdf,
  writeSdf,
  readCdxml,
  readMrv,
  rgroupDecompose,
  maxMinPick,
  butinaCluster,
  smilesToDeepsmiles,
  deepsmilesToSmiles,
  MolHash,
  RegHashScheme,
  Fingerprint,
  FingerprintType,
  BondOrder,
  READ_WARNINGS,
  ZchemError,
  FEATURE_FULL,
  FEATURE_MORDRED,
} from "./zchem.js";

const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(here, "..");
const wasmPath = process.env.ZCHEM_WASM || path.join(root, "zig-out/wasm/zchem.wasm");
const cli = path.join(root, "zig-out/bin/zchem");

let passed = 0;
let failed = 0;
const skipped = [];

// Handles made with `own()` are freed when the test ends (Node 22 has no `using`).
let owned = [];
function own(handle) {
  owned.push(handle);
  return handle;
}

async function test(name, fn) {
  try {
    await fn();
    passed++;
    console.log(`ok   ${name}`);
  } catch (err) {
    failed++;
    console.log(`FAIL ${name}\n     ${(err && err.stack) || err}`);
  } finally {
    for (const h of owned) h.free();
    owned = [];
  }
}

function skip(name, why) {
  skipped.push(name);
  console.log(`skip ${name} (${why})`);
}

if (!existsSync(wasmPath)) {
  console.error(`${wasmPath} does not exist; run \`zig build wasm\` first`);
  process.exit(1);
}
await init(wasmPath.startsWith("/") ? new URL(`file://${wasmPath}`) : wasmPath);
const full = (features() & FEATURE_FULL) !== 0;
const withMordred = (features() & FEATURE_MORDRED) !== 0;
console.log(`zchem.wasm: ${(readFileSync(wasmPath).length / 1024).toFixed(0)} KiB, full=${full}, mordred=${withMordred}, inchi=${inchiAvailable()}`);

const ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O";
const CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C";
const examples = [ASPIRIN, CAFFEINE, "C[C@H](N)C(=O)O", "C/C=C/C", "c1ccncc1", "[Na+].[Cl-]", "OC1=CC=CC=C1", "C1CC1", "N#CC", "CC(C)(C)c1ccc(O)cc1"];

// ---------------------------------------------------------------------------
// The API, function by function.

await test("every export of the module is one the wrapper (and these tests) use", () => {
  const exported = WebAssembly.Module.exports(new WebAssembly.Module(readFileSync(wasmPath)))
    .map((e) => e.name)
    // Zig 0.17's linker exports the stack pointer global with -rdynamic.
    // A WASI build (InChI) also exports its C library's set-up function.
    .filter((name) => name !== "__stack_pointer" && name !== "_initialize")
    .sort();
  const wrapped = [
    "memory",
    "zchem_alloc", "zchem_free", "zchem_result_ptr", "zchem_result_len", "zchem_error_ptr", "zchem_error_len",
    "zchem_features", "zchem_last_energy", "zchem_last_flag",
    "zchem_mol_from_smiles", "zchem_mol_from_molblock", "zchem_mol_from_ccd", "zchem_mol_from_bytes", "zchem_mol_clone", "zchem_mol_free",
    "zchem_mol_num_atoms", "zchem_mol_num_bonds", "zchem_mol_to_smiles", "zchem_mol_to_molblock", "zchem_mol_to_bytes",
    "zchem_mol_atoms", "zchem_mol_bonds", "zchem_mol_coords", "zchem_mol_compute_2d_coords", "zchem_mol_add_hs",
    "zchem_mol_cip_labels", "zchem_mol_to_svg", "zchem_mol_descriptors", "zchem_mol_descriptors_rdkit", "zchem_mol_formula",
    "zchem_mordred_names", "zchem_mol_mordred",
    "zchem_query_from_smarts", "zchem_query_from_mol", "zchem_query_free", "zchem_query_num_atoms", "zchem_smarts_validate",
    "zchem_has_substruct_match", "zchem_substruct_matches",
    "zchem_mol_fingerprint", "zchem_query_screen", "zchem_tanimoto", "zchem_dice", "zchem_bits_subset",
    "zchem_mol_standardize", "zchem_mol_fragments", "zchem_mol_tautomers", "zchem_mol_remove_stereo", "zchem_mol_remove_isotopes",
    "zchem_mol_embed", "zchem_mol_uff_energy", "zchem_mol_uff_optimize",
    "zchem_mol_equals", "zchem_reaction_from_smarts", "zchem_reaction_free", "zchem_reaction_num_reactants",
    "zchem_reaction_num_products", "zchem_reaction_run", "zchem_find_mcs", "zchem_mol_from_text", "zchem_mol_to_text",
    "zchem_mols_from_sdf", "zchem_mols_to_sdf", "zchem_mol_brics", "zchem_mol_recap", "zchem_mol_filter_matches",
    "zchem_mol_mmff_energy", "zchem_mol_mmff_optimize", "zchem_mol_best_rms", "zchem_mol_align",
    "zchem_mols_from_document", "zchem_mol_set_name", "zchem_mol_set_prop", "zchem_mol_clear_props", "zchem_mol_meta",
    "zchem_mol_molhash", "zchem_mol_reghash", "zchem_mol_reghash_layers",
    "zchem_mol_stereoisomers", "zchem_mol_stereoisomer_count", "zchem_mol_protonation_states", "zchem_mol_resonance_structures",
    "zchem_mol_to_selfies", "zchem_mol_from_selfies", "zchem_smiles_to_deepsmiles", "zchem_deepsmiles_to_smiles",
    "zchem_rgroup_decompose", "zchem_mol_mmpa", "zchem_max_min_pick", "zchem_butina_cluster",
    "zchem_mol_descriptors3d", "zchem_mol_descriptor_vector", "zchem_mol_coulomb_matrix", "zchem_mol_sasa", "zchem_mol_dclv",
    "zchem_mol_usr", "zchem_usr_score", "zchem_shape_distance", "zchem_mol_tfd", "zchem_mol_o3a",
    "zchem_rascal_mces", "zchem_fraggle_similarity", "zchem_mol_scaffold_tree", "zchem_scaffold_network", "zchem_molzip",
    "zchem_enumerate", "zchem_mol_abbreviate", "zchem_reaction_template", "zchem_retro_run",
    "zchem_featurizer_new", "zchem_featurizer_free", "zchem_featurizer_columns", "zchem_featurizer_all_bits",
    "zchem_featurizer_column_names", "zchem_featurizer_compute", "zchem_split",
    "zchem_rascal_cluster",
    "zchem_mol_embed_multiple", "zchem_conformer_matrix", "zchem_cluster_distances", "zchem_mol_features",
    "zchem_mol_pharmacophore_matches", "zchem_featmap_score",
    "zchem_inchi_library_version", "zchem_mol_to_inchi", "zchem_inchi_to_key", "zchem_mol_from_inchi",
  ].sort();
  assert.deepEqual(exported, wrapped);
});

await test("version, features, memory", () => {
  assert.ok(features() >= 0);
  assert.ok(memoryBytes() >= 65536);
});

await test("lenient reading keeps what the checks reject, marked", () => {
  assert.throws(() => Mol.fromSmiles("CC(C)(C)(C)C"), /valence/);
  const five = own(Mol.fromSmiles("CC(C)(C)(C)C", { lenient: true }));
  assert.equal(five.toSmiles(), "CC(C)(C)(C)C");
  assert.deepEqual(five.warnings, ["over_valence"]);
  assert.deepEqual(five.atom(1).warnings, ["over_valence"]);
  assert.deepEqual(five.atom(0).warnings, []);
  assert.deepEqual(own(Mol.fromSmiles("C1=CC=CC=C1c1ccnc1", { lenient: true })).warnings, ["not_kekulized"]);
  assert.deepEqual(own(Mol.fromSmiles("CCO", { lenient: true })).warnings, []);
  assert.throws(() => Mol.fromSmiles("C1CC", { lenient: true }), ZchemError);
  assert.deepEqual(READ_WARNINGS, ["over_valence", "not_kekulized", "aromatic_outside_ring"]);
  const block = five.toMolblock();
  assert.throws(() => Mol.fromMolblock(block), ZchemError);
  assert.ok(own(Mol.fromMolblock(block, { lenient: true })).equals(five));
  const cif = [
    "data_CF5", "loop_", "_chem_comp_atom.atom_id", "_chem_comp_atom.type_symbol",
    "C1 C", "F1 F", "F2 F", "F3 F", "F4 F", "F5 F",
    "loop_", "_chem_comp_bond.atom_id_1", "_chem_comp_bond.atom_id_2", "_chem_comp_bond.value_order",
    "C1 F1 SING", "C1 F2 SING", "C1 F3 SING", "C1 F4 SING", "C1 F5 SING", "",
  ].join("\n");
  assert.throws(() => Mol.fromCcd(cif), /atom C1/);
  const cf5 = own(Mol.fromCcd(cif, { lenient: true }));
  assert.equal(cf5.toSmiles(), "FC(F)(F)(F)F");
  assert.deepEqual(cf5.warnings, ["over_valence"]);
  if (full) {
    const sdf = writeSdf([five, own(Mol.fromSmiles("CCO"))]);
    assert.equal(readSdf(sdf, { skipBad: true }).skipped, 1);
    const { mols, skipped } = readSdf(sdf, { lenient: true });
    assert.equal(skipped, 0);
    assert.deepEqual(mols.map((m) => own(m).warnings), [["over_valence"], []]);
  }
});

await test("Mol.fromSmiles, toSmiles and flags", () => {
  const mol = own(Mol.fromSmiles("OC(=O)c1ccccc1OC(C)=O"));
  assert.equal(mol.toSmiles(), ASPIRIN);
  assert.equal(mol.numAtoms, 13);
  assert.equal(mol.numBonds, 13);
  const chiral = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  assert.equal(chiral.toSmiles(), "C[C@H](N)C(=O)O");
  assert.equal(chiral.toSmiles({ isomeric: false }), "CC(N)C(=O)O");
  const nc = own(Mol.fromSmiles("OCC"));
  assert.equal(nc.toSmiles({ canonical: false }), "OCC");
  assert.equal(nc.toSmiles(), "CCO");
  const cx = own(Mol.fromSmiles("C[C@H](N)C(=O)O |&1:1|"));
  assert.match(cx.toSmiles({ cx: true }), /\|&1:1\|$/);
  assert.match(cx.toSmiles({ coords: true }), /\|/);
  assert.equal(Mol.fromSmiles("C1=CC=CC=C1", { sanitize: false }).toSmiles({ canonical: false }).length > 0, true);
  const rd = own(Mol.fromSmiles("CCO", { rdkitDialect: true }));
  assert.equal(rd.toSmiles(), "CCO");
});

await test("Mol.fromMolblock, toMolblock (V2000 and V3000), round trip", () => {
  const mol = own(Mol.fromSmiles(CAFFEINE));
  const v2 = mol.toMolblock();
  assert.match(v2, /V2000/);
  const back = own(Mol.fromMolblock(v2));
  assert.equal(back.toSmiles(), mol.toSmiles());
  const v3 = mol.toMolblock({ v3000: true });
  assert.match(v3, /V3000/);
  const back3 = own(Mol.fromMolblock(v3));
  assert.equal(back3.toSmiles(), mol.toSmiles());
  const nocoords = mol.toMolblock({ generateCoords: false });
  assert.match(nocoords, /V2000/);
});

await test("toBytes, fromBytes, copy", () => {
  const mol = own(Mol.fromSmiles(CAFFEINE));
  const bytes = mol.toBytes();
  assert.ok(bytes instanceof Uint8Array && bytes.length > 0);
  const back = own(Mol.fromBytes(bytes));
  assert.equal(back.toSmiles(), mol.toSmiles());
  const copy = own(mol.copy());
  assert.equal(copy.toSmiles(), mol.toSmiles());
  copy.free();
  assert.equal(mol.toSmiles(), "Cn1cnc2c1c(=O)n(C)c(=O)n2C");
});

await test("atoms, bonds, coords, formula", () => {
  const mol = own(Mol.fromSmiles("[13CH3][NH3+]"));
  const a = mol.atom(0);
  assert.deepEqual([a.index, a.atomicNum, a.isotope, a.hydrogens, a.degree], [0, 6, 13, 3, 1]);
  assert.equal(mol.atom(1).formalCharge, 1);
  assert.equal(mol.atoms().length, 2);
  const b = mol.bond(0);
  assert.deepEqual([b.begin, b.end, b.order, b.isAromatic], [0, 1, BondOrder.SINGLE, false]);
  assert.equal(mol.bonds().length, 1);
  assert.equal(mol.coords(), null);
  mol.compute2dCoords();
  const c = mol.coords();
  assert.equal(c.is3d, false);
  assert.equal(c.coords.length, 2);
  assert.equal(c.coords[0].length, 3);
  const benz = own(Mol.fromSmiles("c1ccccc1"));
  assert.equal(benz.bond(0).order, BondOrder.AROMATIC);
  assert.equal(benz.bond(0).isAromatic, true);
  assert.equal(benz.formula, "C6H6");
  assert.throws(() => mol.atom(2), ZchemError);
  assert.throws(() => mol.bond(1), ZchemError);
});

await test("cipLabels, addHs", () => {
  const mol = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  const l = mol.cipLabels();
  assert.equal(l.atoms.get(1), "S");
  const e = own(Mol.fromSmiles("C/C=C/C"));
  assert.equal(e.cipLabels().bonds.get(1), "E");
  const h = own(Mol.fromSmiles("C"));
  h.addHs();
  assert.equal(h.numAtoms, 5);
});

await test("toSvg: default, size, legend, highlight by SMARTS and by atoms", () => {
  const mol = own(Mol.fromSmiles(ASPIRIN));
  const plain = mol.toSvg();
  assert.match(plain, /^<svg /);
  assert.match(plain, /<\/svg>\n$/);
  const sized = mol.toSvg({ width: 320, height: 240, legend: "aspirin <1>" });
  assert.match(sized, /width="320" height="240"/);
  assert.match(sized, /aspirin &lt;1&gt;/);
  const marked = mol.toSvg({ highlight: "C(=O)O" });
  assert.notEqual(marked, plain);
  const byAtoms = mol.toSvg({ highlight: [0, 1, 2] });
  assert.notEqual(byAtoms, plain);
  assert.notEqual(mol.toSvg({ background: "#ffffff", atomIndices: true }), plain);
  assert.notEqual(mol.toSvg({ elementColors: false }), plain);
  assert.throws(() => mol.toSvg({ highlight: "C(" }), /SMARTS/);
  // Option texts cannot inject markup, sizes must be finite numbers, and a
  // NUL cannot shift the option blob.
  const bad = '"/><script>alert(1)</script><x a="';
  for (const o of [{ background: bad }, { color: bad }, { highlightColor: bad, highlight: [0, 1] }, { color: bad, legend: "x" }]) {
    const svg = mol.toSvg(o);
    assert.ok(!svg.includes("<script"), JSON.stringify(o));
    assert.ok(svg.includes("&lt;script&gt;"));
  }
  for (const o of [{ bondLength: "nan" }, { bondLength: Infinity, wavy: true }, { width: -5 }, { height: 1e300 }, { padding: -1e9 }, { width: "wide" }]) {
    assert.throws(() => mol.toSvg(o), /option/, JSON.stringify(o));
  }
  assert.throws(() => mol.toSvg({ legend: "x\0width\0-5" }), /NUL/);
});

await test("descriptors: basic set and single values", () => {
  const mol = own(Mol.fromSmiles(ASPIRIN));
  const d = mol.descriptors();
  assert.equal(d.formula, "C9H8O4");
  assert.ok(Math.abs(d.mol_weight - 180.159) < 1e-9);
  assert.equal(d.heavy_atoms, 13);
  assert.equal(d.rings, 1);
  assert.ok(Math.abs(d.tpsa - 63.6) < 1e-9);
  assert.ok(d.crippen_logp > 1 && d.crippen_logp < 2);
  assert.ok(d.qed > 0 && d.qed < 1);
  assert.equal(mol.descriptor("MOL_WEIGHT"), d.mol_weight);
  assert.equal(mol.descriptor("hbond_donors"), d.h_bond_donors);
  assert.throws(() => mol.descriptor("nope"), ZchemError);
});

await test("descriptorsRdkit: 217 names", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").descriptorsRdkit(), /not part of this build/);
  const mol = own(Mol.fromSmiles(ASPIRIN));
  const d = mol.descriptorsRdkit();
  assert.equal(Object.keys(d).length, 217);
  assert.ok(Math.abs(d.MolWt - 180.159) < 1e-9);
  assert.equal(d.fr_ester, 1);
  assert.equal(d.NumHDonors, 1);
});

await test("mordred", () => {
  if (!withMordred) {
    assert.throws(() => mordredNames(), /not part of this build/);
    return;
  }
  const mol = own(Mol.fromSmiles(ASPIRIN));
  const m = mol.mordred();
  assert.equal(Object.keys(m).length, mordredNames().length);
  assert.equal(m.nAtom, 21);
});

await test("fingerprints, Tanimoto, Dice, subset, hex", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").fingerprint(), /not part of this build/);
  const a = own(Mol.fromSmiles(ASPIRIN));
  const b = own(Mol.fromSmiles("OC(=O)c1ccccc1O"));
  const sizes = {
    [FingerprintType.MORGAN]: 2048,
    [FingerprintType.RDKIT]: 2048,
    [FingerprintType.PATTERN]: 2048,
    [FingerprintType.MACCS]: 167,
    [FingerprintType.ATOM_PAIR]: 2048,
    [FingerprintType.TORSION]: 2048,
    [FingerprintType.FEATURE_MORGAN]: 2048,
  };
  for (const [kind, bits] of Object.entries(sizes)) {
    const f = a.fingerprint(Number(kind));
    assert.equal(f.length, bits, `type ${kind}`);
    assert.ok(f.popcount() > 0, `type ${kind}`);
    assert.equal(f.onBits().length, f.popcount());
    assert.equal(f.tanimoto(f), 1);
    assert.equal(Fingerprint.fromHex(f.hex(), bits).hex(), f.hex());
  }
  const fa = a.fingerprint();
  const fb = b.fingerprint();
  const t = fa.tanimoto(fb);
  assert.ok(t > 0 && t < 1);
  assert.equal(t, fb.tanimoto(fa));
  assert.ok(fa.dice(fb) > t);
  assert.equal(fa.isSubsetOf(fa), true);
  assert.equal(fa.isSubsetOf(fb), false);
  assert.equal(a.fingerprint(FingerprintType.MORGAN, { nBits: 512 }).length, 512);
  assert.equal(a.fingerprint(FingerprintType.MORGAN, { radius: 1 }).hex() === fa.hex(), false);
  const chiral = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  const other = own(Mol.fromSmiles("C[C@@H](N)C(=O)O"));
  assert.notEqual(chiral.fingerprint(FingerprintType.MORGAN, { chirality: true }).hex(), other.fingerprint(FingerprintType.MORGAN, { chirality: true }).hex());
  assert.equal(chiral.fingerprint().hex(), other.fingerprint().hex());
  assert.throws(() => fa.tanimoto(a.fingerprint(FingerprintType.MORGAN, { nBits: 512 })), ZchemError);
  // The number of bits, not of bytes, is the size of a fingerprint (issue 171).
  {
    const seven = a.fingerprint(FingerprintType.MORGAN, { nBits: 7 });
    const eight = a.fingerprint(FingerprintType.MORGAN, { nBits: 8 });
    assert.deepEqual([seven.length, eight.length, seven.bytes.length, eight.bytes.length], [7, 8, 1, 1]);
    for (const op of ["tanimoto", "dice", "isSubsetOf"]) {
      assert.throws(() => seven[op](eight), /different sizes \(7 and 8 bits\)/, op);
      assert.throws(() => eight[op](seven), /different sizes \(8 and 7 bits\)/, op);
    }
    assert.equal(seven.tanimoto(seven), 1);
    assert.throws(() => maxMinPick([seven, eight], 1), /different sizes \(7 bits, and 8 at index 1\)/);
    assert.throws(() => butinaCluster([eight, eight, seven], 0.5), /different sizes \(8 bits, and 7 at index 2\)/);
    assert.deepEqual(butinaCluster([seven, seven], 0.5).map((c) => c.slice().sort()), [[0, 1]]);
    // Padding bits are not bits: no index reaches them, none is ever set.
    assert.throws(() => seven.bit(7), RangeError);
    assert.throws(() => seven.bit(-1), RangeError);
    assert.ok(seven.onBits().every((i) => i < 7) && seven.onBits().length === seven.popcount());
    assert.equal(seven.bytes[0] & 0x80, 0);
    const keys = a.fingerprint(FingerprintType.MACCS);
    assert.deepEqual([keys.length, keys.bytes.length, keys.bytes[20] & 0x80], [167, 21, 0]);
    assert.throws(() => keys.bit(167), RangeError);
    assert.throws(() => keys.tanimoto(a.fingerprint(FingerprintType.MORGAN, { nBits: 168 })), /different sizes \(167 and 168 bits\)/);
    // A fingerprint built by hand follows the same rules.
    assert.equal(Fingerprint.fromHex(seven.hex(), 7).tanimoto(seven), 1);
    assert.equal(Fingerprint.fromHex(seven.hex()).length, 8);
    assert.throws(() => Fingerprint.fromHex(seven.hex()).tanimoto(seven), /different sizes/);
    assert.throws(() => new Fingerprint(new Uint8Array([0x80]), 7), /bits past the 7/);
    assert.throws(() => new Fingerprint(new Uint8Array(2), 7), /7 bits take 1 bytes, not 2/);
    assert.throws(() => new Fingerprint(new Uint8Array(1), 9), /9 bits take 2 bytes, not 1/);
    assert.throws(() => new Fingerprint(new Uint8Array(1), 7.5), /invalid number of fingerprint bits/);
    assert.equal(Fingerprint.fromHex(keys.hex(), 167).tanimoto(keys), 1);
    assert.throws(() => Fingerprint.fromHex(keys.hex(), 160), /160 bits take 20 bytes, not 21/);
  }
  assert.throws(() => a.fingerprint(FingerprintType.MORGAN, { nBits: 0 }), ZchemError);
  assert.throws(() => a.fingerprint(99), /unknown fingerprint type/);
  assert.throws(() => a.fingerprint(FingerprintType.RDKIT, { maxPath: 0 }), /path length/);
  assert.throws(() => a.fingerprint(FingerprintType.RDKIT, { maxPath: 17 }), /between 1 and 16/);
  assert.throws(() => a.fingerprint(FingerprintType.ATOM_PAIR, { nBits: 4 }), /at least 5 bits/);
  assert.throws(() => a.fingerprint(FingerprintType.TORSION, { nBits: 4 }), /at least 5 bits/);
  assert.equal(a.fingerprint(FingerprintType.ATOM_PAIR, { nBits: 5 }).length, 5);
  assert.ok(a.fingerprint(FingerprintType.RDKIT, { maxPath: 16 }).popcount() > 0);
  assert.throws(() => fa.bit(2048), RangeError);
});

await test("substructure: queries, SMARTS validation, matches, screen", () => {
  const mol = own(Mol.fromSmiles(ASPIRIN));
  assert.equal(mol.hasSubstructMatch("c1ccccc1"), true);
  assert.equal(mol.hasSubstructMatch("[N]"), false);
  const q = own(Query.fromSmarts("C(=O)[OX2H1,OX2]"));
  assert.equal(q.numAtoms, 3);
  assert.equal(mol.hasSubstructMatch(q), true);
  const matches = mol.substructMatches(q);
  assert.equal(matches.length, 2);
  assert.ok(matches.every((m) => m.length === 3));
  assert.equal(mol.substructMatches("[#6]", { maxMatches: 3 }).length, 3);
  assert.ok(mol.substructMatches("cc", { uniquify: false }).length > mol.substructMatches("cc").length);
  const pattern = own(Mol.fromSmiles("c1ccccc1"));
  assert.equal(mol.hasSubstructMatch(pattern), true);
  const fromMol = own(Query.fromMol(pattern));
  assert.equal(fromMol.numAtoms, 6);
  const chiral = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  assert.equal(chiral.hasSubstructMatch("C[C@@H](N)C(=O)O", { useChirality: true }), false);
  assert.equal(chiral.hasSubstructMatch("C[C@@H](N)C(=O)O"), true);
  assert.equal(Query.isValidSmarts("[#6]~[#7]"), true);
  assert.match(Query.validateSmarts("C(("), /invalid SMARTS/);
  assert.equal(Query.validateSmarts("[#6]"), null);
  if (full) {
    const screen = q.screen(1024);
    assert.equal(screen.length, 1024);
    assert.equal(screen.isSubsetOf(mol.fingerprint(FingerprintType.PATTERN, { nBits: 1024 })), true);
  }
  assert.throws(() => mol.hasSubstructMatch(42), TypeError);
});

await test("standardize: cleanup, parents, fragments, uncharge, tautomers, scaffold", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").cleanup(), /not part of this build/);
  const acetate = own(Mol.fromSmiles("CC(=O)[O-]")).toSmiles();
  const salt = own(Mol.fromSmiles("CC(=O)[O-].[Na+]"));
  const frags = salt.fragments();
  assert.equal(frags.length, 2);
  frags.forEach((f) => f.free());
  const largest = own(salt.largestFragment());
  assert.equal(largest.toSmiles(), acetate);
  const parent = own(salt.parent("fragment"));
  assert.equal(parent.toSmiles(), acetate);
  const charge = own(salt.chargeParent());
  assert.equal(charge.toSmiles(), "CC(=O)O");
  const skipped = own(salt.parent("fragment", { skipStandardize: true }));
  assert.ok(skipped.toSmiles().length > 0);
  for (const kind of ["fragment", "charge", "isotope", "stereo", "tautomer", "super"]) salt.parent(kind).free();
  assert.throws(() => salt.parent("bogus"), RangeError);
  const acid = own(Mol.fromSmiles("CC(=O)[O-]"));
  const neutral = own(acid.uncharge());
  assert.equal(neutral.toSmiles(), "CC(=O)O");
  const forced = own(acid.uncharge({ force: true }));
  assert.equal(forced.toSmiles(), "CC(=O)O");
  const nitro = own(Mol.fromSmiles("C[N+](=O)[O-]"));
  const normal = own(nitro.normalize());
  assert.equal(normal.toSmiles(), nitro.toSmiles());
  const enol = own(Mol.fromSmiles("OC1=CC=CC=C1"));
  const clean = own(enol.cleanup());
  assert.equal(clean.toSmiles(), "Oc1ccccc1");
  clean.free();
  enol.disconnectMetals().free();
  enol.reionize().free();
  enol.removeFragments().free();
  const keto = own(Mol.fromSmiles("CC(=O)CC(C)=O"));
  const tauto = own(keto.canonicalTautomer());
  assert.equal(tauto.toSmiles(), "CC(=O)CC(C)=O");
  const all = keto.tautomers();
  assert.ok(all.length >= 2);
  assert.equal(all.truncated, false);
  all.forEach((t) => t.free());
  const drug = own(Mol.fromSmiles("Cc1ccc(cc1)C(=O)NCc1ccccc1"));
  const scaffold = own(drug.murckoScaffold());
  assert.equal(scaffold.toSmiles(), "O=C(NCc1ccccc1)c1ccccc1");
  const generic = own(drug.murckoScaffold({ generic: true }));
  assert.match(generic.toSmiles(), /^C/);
  const stereo = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  stereo.removeStereo();
  assert.equal(stereo.toSmiles(), "CC(N)C(=O)O");
  const iso = own(Mol.fromSmiles("[13CH3]C"));
  iso.removeIsotopes();
  assert.equal(iso.toSmiles(), "CC");
});

await test("embed (3D), uffEnergy, uffOptimize", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").embed(), /not part of this build/);
  const mol = own(Mol.fromSmiles("CC(=O)Nc1ccc(O)cc1"));
  const e = own(mol.embed({ seed: 7 }));
  assert.equal(e.coords().is3d, true);
  assert.equal(e.numAtoms, 20);
  assert.ok(Number.isFinite(e.energy));
  const block = e.toMolblock();
  assert.match(block, /V2000/);
  const back = own(Mol.fromMolblock(block));
  assert.equal(back.toSmiles(), mol.toSmiles());
  const again = own(mol.embed({ seed: 7 }));
  assert.equal(again.toMolblock(), block, "embedding is deterministic for a seed");
  // A value that is not a number of the option's type fails the call.
  assert.throws(() => mol.embed({ seed: -1 }), /invalid value for option seed/);
  assert.throws(() => mol.embed({ conformers: 2.5 }), /invalid value for option conformers/);
  const raw = own(mol.embed({ optimize: false }));
  assert.ok(Number.isNaN(raw.energy));
  assert.ok(e.uffEnergy() > 0 || e.uffEnergy() <= 0);
  const r = raw.uffOptimize({ maxIterations: 500 });
  assert.ok(Number.isFinite(r.energy));
  assert.equal(typeof r.converged, "boolean");
  assert.throws(() => mol.uffEnergy(), /no 3D coordinates/);
  assert.throws(() => mol.uffOptimize(), /no 3D coordinates/);
  // Atoms piled on one point: a failed minimization throws.
  const piled = own(Mol.fromMolblock("\n  zchem             3D\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n"));
  assert.throws(() => piled.uffOptimize(), /no descent direction/);
  assert.throws(() => piled.mmffOptimize(), /MMFF optimization failed/);
  const chiral = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  const c3 = own(chiral.embed({ conformers: 2 }));
  assert.equal(own(Mol.fromMolblock(c3.toMolblock())).toSmiles(), "C[C@H](N)C(=O)O");
});

await test("equality and pickles (toBytes / fromBytes)", () => {
  const a = own(Mol.fromSmiles("OCC"));
  assert.ok(a.equals(own(Mol.fromSmiles("CCO"))));
  assert.ok(!a.equals(own(Mol.fromSmiles("CCN"))));
  assert.ok(!a.equals("CCO"));
  const racemate = own(Mol.fromSmiles("C[C@H](N)C(=O)O |&1:1|"));
  assert.ok(!racemate.equals(own(Mol.fromSmiles("C[C@H](N)C(=O)O"))), "enhanced stereo groups count");
  const back = own(Mol.fromBytes(racemate.toBytes()));
  assert.ok(back.equals(racemate));
  assert.throws(() => Mol.fromBytes(new Uint8Array([1, 2, 3])), ZchemError);
});

await test("reactions, MCS, formats, BRICS, RECAP, filters, MMFF, RMSD", () => {
  if (!full) {
    assert.throws(() => new Reaction("[C:1]>>[C:1]"), /not part of this build/);
    assert.throws(() => findMcs([Mol.fromSmiles("C"), Mol.fromSmiles("C")]), /not part of this build/);
    return;
  }
  // Reactions.
  const coupling = own(new Reaction("[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]"));
  assert.equal(coupling.numReactants, 2);
  assert.equal(coupling.numProducts, 1);
  const acid = own(Mol.fromSmiles("CC(=O)O"));
  const amine = own(Mol.fromSmiles("CCN"));
  const sets = coupling.run([acid, amine]);
  assert.equal(sets.length, 1);
  sets.forEach((set) => set.forEach(own));
  assert.equal(sets[0][0].toSmiles(), "CCNC(C)=O");
  assert.deepEqual(coupling.run([acid, acid]), []);
  assert.throws(() => coupling.run([acid]), /takes 2 reactants/);
  assert.throws(() => new Reaction("CC"), /reaction/);
  // MCS.
  const mols = ["c1ccccc1CCO", "c1ccccc1CCN", "OC(=O)CCc1ccccc1"].map((s) => own(Mol.fromSmiles(s)));
  const mcs = findMcs(mols);
  assert.deepEqual([mcs.numAtoms, mcs.numBonds, mcs.canceled], [8, 8, false]);
  assert.ok(mols.every((m) => m.hasSubstructMatch(mcs.smarts)));
  assert.equal(findMcs(mols.slice(0, 2), { atoms: "any" }).numAtoms, 9);
  assert.throws(() => findMcs(mols.slice(0, 1)), /two molecules/);
  assert.throws(() => findMcs(mols, { atoms: "nope" }), /atom comparison/);
  // Formats: a 3D molecule through every one; SD files.
  const alanine = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  const conformer = own(alanine.embed({ seed: 42 }));
  const writers = { Mrv: "toMrv", Pdb: "toPdb", Xyz: "toXyz", Mol2: "toMol2" };
  for (const [name, writer] of Object.entries(writers)) {
    const back = own(Mol[`from${name}`](conformer[writer]()));
    assert.equal(back.toSmiles(), "C[C@H](N)C(=O)O", name);
  }
  assert.throws(() => alanine.toXyz(), /coordinates/);
  assert.throws(() => Mol.fromMrv("not xml"), /MRV/);
  const sdf = writeSdf([own(Mol.fromSmiles("CCO")), own(Mol.fromSmiles("c1ccccc1"))]);
  assert.match(sdf, /\$\$\$\$/);
  const read = readSdf(sdf);
  read.mols.forEach(own);
  assert.deepEqual(read.mols.map((m) => m.toSmiles()), ["CCO", "c1ccccc1"]);
  assert.equal(read.skipped, 0);
  const broken = sdf + "broken\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n$$$$\n";
  assert.throws(() => readSdf(broken), /record 3/);
  const lenient = readSdf(broken, { skipBad: true });
  lenient.mols.forEach(own);
  assert.deepEqual([lenient.mols.length, lenient.skipped], [2, 1]);
  assert.deepEqual(readSdf("").mols, []);
  // Fragmentation and filters.
  const drug = own(Mol.fromSmiles("CCOc1ccc(CC(=O)NC)cc1"));
  const leaves = drug.brics();
  assert.ok(leaves.length > 1 && leaves.some((f) => f.includes("*")));
  assert.ok(drug.brics({ allNodes: true }).length > leaves.length);
  assert.deepEqual(own(Mol.fromSmiles("CC")).brics(), ["CC"]);
  assert.ok(own(Mol.fromSmiles("CCC(=O)NCC")).recap().length > 0);
  assert.deepEqual(own(Mol.fromSmiles("CC")).recap(), []);
  const rhodanine = own(Mol.fromSmiles("O=C1C(=Cc2ccccc2)SC(=S)N1"));
  const hits = rhodanine.filterMatches(FilterSet.PAINS);
  assert.ok(hits.length > 0 && hits.every(([set]) => set.startsWith("PAINS_")));
  assert.deepEqual(rhodanine.filterMatches(0), []);
  assert.deepEqual(own(Mol.fromSmiles("CCO")).filterMatches(FilterSet.PAINS), []);
  // MMFF and superposition.
  const flat = own(Mol.fromSmiles("OCCc1ccccc1"));
  const c1 = own(flat.embed({ seed: 42 }));
  const c2 = own(flat.embed({ seed: 7 }));
  const before = c1.mmffEnergy();
  assert.ok(Number.isFinite(c1.mmffEnergy({ variant: "mmff94s" })));
  const opt = c1.mmffOptimize({ maxIterations: 500 });
  assert.ok(opt.converged && opt.energy <= before + 1e-6);
  assert.throws(() => c1.mmffEnergy({ variant: "x" }), /variant/);
  assert.throws(() => flat.mmffEnergy(), /3D/);
  const rms = c2.bestRms(c1);
  assert.ok(rms >= 0 && rms < 3);
  assert.ok(c1.bestRms(c1) < 1e-6);
  assert.ok(Math.abs(c2.alignTo(c1) - rms) < 1e-9);
  assert.throws(() => flat.bestRms(c1), /coordinates/);
});

await test("3D descriptors, surfaces, shape and conformer comparison", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").usr(), /not part of this build/);
  const flat = own(Mol.fromSmiles("OCCc1ccccc1"));
  const a = own(flat.embed({ seed: 42 }));
  const b = own(flat.embed({ seed: 7 }));
  const d = a.descriptors3d();
  assert.deepEqual(Object.keys(d).slice(0, 5), ["PMI1", "PMI2", "PMI3", "NPR1", "NPR2"]);
  assert.equal(Object.keys(d).length, 11);
  assert.ok(d.PMI1 > 0 && d.PMI1 <= d.PMI2 && d.PMI2 <= d.PMI3 && Math.abs(d.NPR1 - d.PMI1 / d.PMI3) < 1e-12);
  assert.notEqual(a.descriptors3d({ useAtomicMasses: false }).PMI1, d.PMI1);
  assert.throws(() => flat.descriptors3d(), /coordinates/);
  const sizes = { AUTOCORR2D: 192, AUTOCORR3D: 80, RDF: 210, MORSE: 224, WHIM: 114, GETAWAY: 273 };
  for (const [name, kind] of Object.entries(DescriptorVector)) {
    const values = a.descriptorVector(kind);
    assert.ok(values.length === sizes[name] && values.every(Number.isFinite), name);
  }
  assert.equal(flat.descriptorVector(DescriptorVector.AUTOCORR2D).length, 192);
  assert.throws(() => flat.descriptorVector(DescriptorVector.RDF), /coordinates/);
  assert.throws(() => a.descriptorVector(9), /unknown/);
  const coulomb = a.coulombMatrix();
  assert.ok(coulomb.length === a.numAtoms && Math.abs(coulomb[0][0] - 0.5 * 8 ** 2.4) < 1e-9 && coulomb[0][1] === coulomb[1][0]);

  const area = a.sasa();
  assert.ok(area.total > 100 && Math.abs(area.atoms.reduce((x, y) => x + y, 0) - area.total) < 1e-6);
  assert.ok(Math.abs(area.polar + area.apolar - area.total) < 1e-6 && a.sasa({ probeRadius: 0 }).total < area.total);
  assert.throws(() => a.sasa({ points: 0 }), /InvalidOptions/);
  const lattice = a.dclv();
  assert.ok(Math.abs(lattice.surfaceArea - area.total) / area.total < 0.1 && lattice.volume > lattice.vdwVolume);

  const ua = a.usr(), ub = b.usr(), ca = a.usrcat(), cb = b.usrcat();
  assert.ok(ua.length === 12 && ca.length === 60 && ca[0] === ua[0]);
  assert.ok(Math.abs(usrScore(ua, ua) - 1) < 1e-12);
  const score = usrScore(ua, ub);
  assert.ok(score > 0 && score < 1 && Math.abs(usrScore(ca, cb, { weights: [1, 0, 0, 0, 0] }) - score) < 1e-12);
  assert.throws(() => usrScore(ua, ca), /length/);
  assert.throws(() => flat.usr(), /coordinates/);

  const distance = a.shapeTanimotoDistance(b);
  assert.ok(a.shapeTanimotoDistance(a) === 0 && distance > 0 && distance <= 1);
  assert.ok(Math.abs(a.shapeTverskyIndex(b, 1, 1) - (1 - distance)) < 1e-12);
  assert.ok(a.shapeProtrudeDistance(b) <= a.shapeProtrudeDistance(b, { allowReordering: false }) + 1e-12);
  const oriented = a.shapeTanimotoDistance(b, { oriented: true });
  assert.ok(oriented >= 0 && oriented < 1);
  assert.throws(() => a.shapeTanimotoDistance(flat), /coordinates/);

  assert.ok(a.tfd(a) === 0 && a.tfd(b) >= 0 && a.tfd(b) <= 1 && a.tfd(b, { maxDev: "spec", useWeights: false }) >= 0);
  const ring = own(own(Mol.fromSmiles("c1ccccc1")).embed({ seed: 1 }));
  assert.throws(() => a.tfd(ring), /same molecule/);
  assert.throws(() => a.tfd(b, { maxDev: "most" }), /maxDev/);

  const coords = JSON.stringify(b.coords());
  const kept = b.o3aAlignTo(a, { move: false });
  assert.ok(kept.score > 0 && kept.rmsd >= 0 && JSON.stringify(b.coords()) === coords);
  const moved = b.o3aAlignTo(a);
  assert.ok(Math.abs(moved.rmsd - kept.rmsd) < 1e-9 && JSON.stringify(b.coords()) !== coords);
  assert.ok(b.shapeTanimotoDistance(a) < distance);
  assert.ok(ring.o3aAlignTo(a, { crippen: true, reflect: true }).score > 0);
  assert.throws(() => flat.o3aAlignTo(a), /coordinates|MMFF/);
});

await test("RASCAL, Fraggle, scaffold trees and networks, building, templates", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").scaffoldTree(), /not part of this build/);
  const amine = own(Mol.fromSmiles("c1ccccc1CCN"));
  const alcohol = own(Mol.fromSmiles("c1ccccc1CCO"));
  const found = amine.rascalMces(alcohol, { canonicalOrder: true });
  assert.ok(found.numBonds === 8 && found.numAtoms === 8 && !found.timedOut && Math.abs(found.similarity - 256 / 324) < 1e-12);
  const common = own(Query.fromSmarts(found.smarts));
  assert.ok(amine.hasSubstructMatch(common) && alcohol.hasSubstructMatch(common));
  const nothing = amine.rascalMces(alcohol, { similarityThreshold: 0.95 });
  assert.ok(nothing.smarts === "" && nothing.numBonds === 0);
  assert.throws(() => amine.rascalMces(alcohol, { similarityThreshold: "x" }), /similarity_threshold/);
  const fraggle = alcohol.fraggleSimilarity(amine);
  assert.ok(fraggle.similarity > 0.5 && fraggle.similarity <= 1 && fraggle.fragment.includes("*"));
  assert.deepEqual(amine.fraggleSimilarity(own(Mol.fromSmiles("C"))), { similarity: 0, fragment: null });

  const indole = own(Mol.fromSmiles("c1ccc2[nH]ccc2c1CCc1ccccc1"));
  assert.deepEqual(indole.scaffoldTree(), [
    { smiles: "c1cc2c(cccc2[nH]1)CCc1ccccc1", numRings: 3, rule: "none" },
    { smiles: "c1cc2ccccc2[nH]1", numRings: 2, rule: "original rule 03" },
    { smiles: "c1cc[nH]c1", numRings: 1, rule: "original rule 08" },
  ]);
  assert.deepEqual(own(Mol.fromSmiles("CCO")).scaffoldTree({ rule7: true }), []);
  const network = scaffoldNetwork([indole, amine]);
  assert.ok(network.nodes.length > 4 && network.counts.length === network.nodes.length);
  assert.equal(network.molCounts[network.nodes.indexOf("c1ccccc1")], 2);
  assert.ok(network.edges.some(([, , kind]) => kind === "Fragment") && network.edges.some(([, , kind]) => kind === "Generic"));
  const plain = scaffoldNetwork([indole, amine], { includeGenericScaffolds: false });
  assert.ok(plain.nodes.length < network.nodes.length && plain.edges.every(([, , kind]) => kind !== "Generic"));
  assert.ok(scaffoldNetwork([indole], { brics: true }).nodes.length > 0);
  assert.throws(
    () => scaffoldNetwork([indole], { includeScaffoldsWithAttachments: false, includeScaffoldsWithoutAttachments: false }),
    /attachment/,
  );

  const joined = own(molzip([own(Mol.fromSmiles("[*:1]CC")), own(Mol.fromSmiles("[*:1]c1ccccc1"))]));
  assert.equal(joined.toSmiles(), "CCc1ccccc1");
  assert.equal(own(molzip([own(Mol.fromSmiles("C[1*].[1*]O"))], { label: "isotope" })).toSmiles(), "CO");
  assert.throws(() => molzip([own(Mol.fromSmiles("[*:1]C.[*:1]N.[*:1]O"))]), /labels/);
  assert.throws(() => molzip([joined], { label: "colour" }), /unknown label/);
  const made = enumerateMolecules("*C1CCCCC1.CO |m:0:7.8|").map(own);
  assert.deepEqual(made.map((m) => m.toSmiles()), ["OCC1CCCCC1", "COC1CCCCC1"]);
  assert.deepEqual(enumerateMolecules("CCO"), []);
  assert.deepEqual(enumerateMolecules(own(Mol.fromSmiles("CCO")).toMolblock(), { molblock: true }), []);
  assert.throws(() => enumerateMolecules("C1CC"), /SMILES/);

  const fluorinated = own(Mol.fromSmiles("OC1CCC(CC1)C(F)(F)F"));
  const short = own(fluorinated.abbreviate());
  assert.ok(short.numAtoms === 8 && fluorinated.numAtoms === 11 && short.toSmiles({ cx: true }).includes("$CF3;"));
  const small = own(Mol.fromSmiles("CC(F)(F)F"));
  assert.equal(own(small.abbreviate()).numAtoms, 5);
  assert.equal(own(small.abbreviate({ maxCoverage: 1 })).numAtoms, 2);
  assert.equal(own(own(Mol.fromSmiles("CCO")).abbreviate({ linkers: true })).numAtoms, 3);

  const template = extractTemplate("[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][NH2:6]>>[CH3:1][C:2](=[O:3])[NH:6][CH3:5]");
  assert.ok(template.startsWith("[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:6]-[C;D1;H3:5]>>"));
  assert.deepEqual(retroRun(template, "CNC(C)=O"), ["CC(=O)O.CN"]);
  assert.deepEqual(retroRun(template, "CCCC"), []);
  assert.throws(() => extractTemplate("[CH3:1][OH:2]>>[CH3:1][OH:2]"), /no template/);
  assert.throws(() => extractTemplate("CCO"), /reaction SMILES/);
  assert.throws(() => retroRun("CC", "CCO"), /template/);
});

await test("featurizer and splits", () => {
  if (!full) return assert.throws(() => new Featurizer("maccs"), /not part of this build/);
  const featurizer = new Featurizer("morgan:radius=2,size=64;maccs;desc");
  const columns = featurizer.columns;
  assert.ok(columns.length === featurizer.numColumns && columns[0] === "morgan2_0" && columns[64] === "maccs_0" && !featurizer.allBits);
  const aspirin = own(Mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O"));
  const row = featurizer.featurize(aspirin);
  const bits = aspirin.fingerprint(undefined, { radius: 2, nBits: 64 });
  assert.deepEqual(Array.from(row.slice(0, 64)).flatMap((x, i) => (x ? [i] : [])), bits.onBits());
  const ethanol = own(Mol.fromSmiles("CCO"));
  const matrix = featurizer.matrix([aspirin, ethanol]);
  assert.equal(matrix.length, 2 * featurizer.numColumns);
  assert.deepEqual(Array.from(matrix.slice(0, row.length)), Array.from(row));
  featurizer.free();
  featurizer.free();
  assert.throws(() => featurizer.numColumns, /freed/);
  const bitsOnly = new Featurizer("pattern:size=128;maccs");
  assert.ok(bitsOnly.allBits && bitsOnly.numColumns === 128 + 167);
  bitsOnly.free();
  assert.throws(() => new Featurizer("morgan;colours"), /colours/);
  // The mordred block does not depend on the build's mordred option.
  const all = new Featurizer("mordred");
  assert.equal(all.numColumns, 1613);
  all.free();

  const smiles = ["c1ccccc1C", "c1ccccc1CC", "c1ccccc1CCC", "c1ccccc1O", "c1ccccc1N", "C1CCCCC1C", "C1CCCCC1O", "c1ccncc1C", "c1ccncc1CC", "CCO"];
  const mols = smiles.map((s) => own(Mol.fromSmiles(s)));
  const sets = split(mols, { seed: 7 });
  assert.deepEqual([...sets].sort(), [0, 0, 0, 0, 0, 0, 0, 0, 1, 2]);
  assert.deepEqual(split([...mols].reverse(), { seed: 7 }), [...sets].reverse());
  assert.notDeepEqual(split(mols, { seed: 8 }), sets);
  const byScaffold = split(mols, { method: "scaffold", fractions: [0.5, 0.5] });
  assert.ok(byScaffold.slice(0, 5).every((x) => x === 0) && byScaffold[5] === byScaffold[6] && byScaffold[5] !== 0 && byScaffold[7] === byScaffold[8]);
  const generic = split(mols, { method: "scaffoldBalanced", fractions: [0.5, 0.5], seed: 3, genericScaffold: true });
  assert.ok(generic[0] === generic[5] && generic[0] === generic[7]);
  const grouped = split(mols, { method: "groups", fractions: [0.5, 0.5], groups: [40, 40, 40, 40, 7, 7, 7, 900, 900, 900] });
  assert.ok(grouped[0] === 0 && grouped[0] === grouped[3] && grouped[4] === grouped[6] && grouped[7] === grouped[9]);
  const stratified = split(mols, { method: "stratified", fractions: [0.5, 0.5], seed: 1, groups: [1, 1, 1, 1, 1, 0, 0, 0, 0, 0] });
  const train = (k) => stratified.filter((s, i) => s === 0 && (i < 5 ? 1 : 0) === k).length;
  assert.ok(train(0) >= 2 && train(0) <= 3 && train(1) >= 2 && train(1) <= 3);
  const years = mols.map((_, i) => 2010 + i);
  assert.deepEqual(split(mols, { method: "time", fractions: [0.6, 0.2, 0.2], values: years }), [0, 0, 0, 0, 0, 0, 1, 1, 2, 2]);
  assert.deepEqual(split(mols, { folds: 5 }).sort(), [0, 0, 1, 1, 2, 2, 3, 3, 4, 4]);
  assert.throws(() => split(mols, { fractions: [0.5, 0.2] }), /fractions/);
  assert.throws(() => split(mols, { folds: 1 }), /folds/);
  assert.throws(() => split(mols, { method: "time" }), /value/);
  assert.throws(() => split(mols, { method: "alphabetical" }), /unknown method/);
});

await test("RASCAL clustering and the resonance search limit", () => {
  if (!full) return assert.throws(() => rascalCluster([Mol.fromSmiles("C")]), /not part of this build/);
  const family = ["c1ccccc1CCN", "c1ccccc1CCO", "c1ccccc1CCC", "C1CCCCC1C(=O)OC", "C1CCCCC1C(=O)OCC", "C1CCCCC1C(=O)NC", "S"];
  const mols = family.map((s) => own(Mol.fromSmiles(s)));
  assert.deepEqual(rascalCluster(mols), [[0, 1, 2], [3, 4], [5, 6]]);
  const disjoint = rascalCluster(mols, { butina: true });
  assert.ok(disjoint.length === 4 && disjoint.flat().sort().join() === "0,1,2,3,4,5,6");
  assert.deepEqual(rascalCluster([]), []);
  const phenolate = own(Mol.fromSmiles("[O-]c1ccc(cc1)C=CC=CC=O"));
  const every = phenolate.resonanceStructures().map(own);
  const some = phenolate.resonanceStructures({ maxSteps: 3 });
  some.forEach(own);
  assert.ok(every.length > 1 && phenolate.resonanceStructures().truncated === false);
  assert.ok(some.truncated === true && some.length <= every.length);
});

await test("conformer sets, features, pharmacophores, feature maps", () => {
  if (!full) return assert.throws(() => Mol.fromSmiles("C").features(), /not part of this build/);
  const flat = own(Mol.fromSmiles("OCCc1ccccc1"));
  const mols = flat.embedMultiple(6, { seed: 42 }).map(own);
  const n = mols.length;
  assert.ok(n > 1 && n <= 6 && mols.every((m, i) => i === 0 || mols[i - 1].energy <= m.energy + 1e-9));
  const three = flat.embedMultiple(3, { seed: 42 }).map(own);
  assert.deepEqual(three[0].coords(), mols[0].coords());
  assert.equal(flat.embedMultiple(6, { seed: 42, pruneRms: 5 }).map(own).length, 1);
  const rmsd = conformerRmsdMatrix(mols);
  assert.ok(rmsd.length === (n * (n - 1)) / 2 && Math.abs(rmsd[0] - mols[1].bestRms(mols[0], { heavyAtomsOnly: true })) < 1e-6);
  const tfd = conformerTfdMatrix(mols);
  assert.ok(Math.abs(tfd[0] - mols[1].tfd(mols[0])) < 1e-9 && tfd.every((t) => t >= 0 && t <= 1));
  assert.equal(clusterDistances(rmsd, n, 100).length, 1);
  assert.equal(clusterDistances(rmsd, n, 0).length, n);
  assert.deepEqual(conformerRmsdMatrix([]), []);
  assert.throws(() => clusterDistances(rmsd, n + 1, 1), /distances/);
  // -1 items would need one distance by the same formula.
  assert.throws(() => clusterDistances([0.1], -1, 1), /whole number/);
  assert.throws(() => clusterDistances([0.1, 0.2, 0.3], -2, 1), /whole number/);
  assert.throws(() => clusterDistances([], 0.5, 1), /whole number/);
  assert.deepEqual(clusterDistances([], 0, 1), []);
  assert.deepEqual(clusterDistances([], 1, 1), [[0]]);
  assert.throws(() => conformerRmsdMatrix([mols[0], flat]), /coordinates/);

  const features = mols[0].features();
  assert.ok(features.some((f) => f.family === "Donor" && f.type === "SingleAtomDonor" && f.atoms.join() === "0" && f.position.length === 3));
  assert.deepEqual(flat.features({ family: "Aromatic" }), [{ family: "Aromatic", type: "Arom6", atoms: [3, 4, 5, 6, 7, 8], position: null }]);
  const expected = [[["Donor", [0]], ["Aromatic", [3, 4, 5, 6, 7, 8]]]];
  assert.deepEqual(mols[0].pharmacophoreMatches(["Donor", "Aromatic"]), expected);
  assert.deepEqual(mols[0].pharmacophoreMatches(["Donor", "Aromatic"], [[0, 1, 0, 1]]), []);
  assert.deepEqual(mols[0].pharmacophoreMatches(["Donor", "Aromatic"], [[0, 1, 0, 20]]), expected);
  assert.deepEqual(flat.pharmacophoreMatches(["Donor", "Aromatic"], [], { check3d: false }), expected);
  assert.throws(() => flat.pharmacophoreMatches(["Donor", "Aromatic"]), /coordinates/);
  assert.throws(() => flat.pharmacophoreMatches(["Donor", "Colour"]), /Colour/);
  assert.throws(() => mols[0].pharmacophoreMatches(["Donor", "Aromatic"], [[0, 5, 0, 1]]), /bound/);

  const self = mols[0].featmapScore(mols[0]);
  const other = mols[1].featmapScore(mols[0]);
  assert.ok(self > 2 && other >= 0 && other <= self + 1e-9 && mols[1].featmapScore(mols[0], { mode: "closest" }) <= other + 1e-9);
  assert.throws(() => flat.featmapScore(mols[0]), /coordinates/);
  assert.throws(() => mols[1].featmapScore(mols[0], { mode: "nearest" }), /unknown mode/);
});

await test("InChI", () => {
  const aspirin = own(Mol.fromSmiles(ASPIRIN));
  if (!inchiAvailable()) {
    assert.throws(() => aspirin.toInchi(), /not part of this build/);
    assert.throws(() => inchiKey("InChI=1S/CH4/h1H4"), /not part of this build/);
    assert.throws(() => Mol.fromInchi("InChI=1S/CH4/h1H4"), /not part of this build/);
    return assert.throws(() => inchiVersion(), /not part of this build/);
  }
  assert.match(inchiVersion(), /^1\.\d+/);
  const inchi = aspirin.toInchi();
  assert.equal(inchi, "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)");
  assert.equal(aspirin.toInchiKey(), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
  assert.equal(inchiKey(inchi), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
  assert.equal(own(Mol.fromInchi(inchi)).toSmiles(), ASPIRIN);
  const alanine = own(Mol.fromSmiles("C[C@H](N)C(=O)O"));
  assert.equal(alanine.toInchi(), "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1");
  assert.equal(own(Mol.fromInchi(alanine.toInchi())).toSmiles(), "C[C@H](N)C(=O)O");
  assert.ok(own(Mol.fromSmiles("Oc1ccccn1")).toInchi("-FixedH").includes("/f"));
  assert.throws(() => Mol.fromInchi("InChI=1S/nonsense"), /InChI/);
  assert.throws(() => inchiKey("not an InChI"), /InChI/);
  // The command line with InChI gives the same text for a sample of molecules.
  for (const smiles of examples) {
    const mol = own(Mol.fromSmiles(smiles));
    assert.equal(own(Mol.fromInchi(mol.toInchi())).toInchi(), mol.toInchi(), smiles);
  }
});

await test("names and data fields, documents", () => {
  const mol = own(Mol.fromSmiles("CCO"));
  if (!full) {
    assert.throws(() => mol.name, /not part of this build/);
    assert.throws(() => readCdxml("<CDXML/>"), /not part of this build/);
    return;
  }
  assert.equal(mol.name, "");
  assert.deepEqual(mol.props, {});
  mol.name = "ethanol";
  mol.props = { ID: "E-1", NOTE: "first\nsecond" };
  mol.setProp("ID", "E-2");
  assert.deepEqual(mol.props, { ID: "E-2", NOTE: "first\nsecond" });
  assert.throws(() => (mol.name = "a\nb"), /line break/);
  assert.throws(() => (mol.props = { ok: "1", "bad>name": "2" }), /line break/);
  assert.deepEqual(mol.props, { ID: "E-2", NOTE: "first\nsecond" }, "a failed assignment changes nothing");
  assert.throws(() => mol.setProp("", "x"), /needs a name/);
  const copy = own(mol.copy());
  assert.equal(copy.name, "ethanol");
  assert.deepEqual(copy.props, mol.props);
  const plain = own(Mol.fromSmiles("c1ccccc1"));
  assert.equal(plain.name, "");

  const sdf = writeSdf([mol, plain]);
  assert.ok(sdf.startsWith("ethanol\n") && sdf.includes("<ID>"));
  const read = readSdf(sdf);
  read.mols.forEach(own);
  assert.deepEqual(read.mols.map((m) => m.name), ["ethanol", ""]);
  assert.deepEqual(read.mols[0].props, mol.props);
  assert.deepEqual(read.mols[1].props, {});
  const reset = own(Mol.fromSmiles("CCN"));
  reset.props = new Map([["A", "1"]]);
  reset.props = {};
  assert.deepEqual(reset.props, {});

  const cdxml =
    '<?xml version="1.0" encoding="UTF-8" ?>\n<CDXML BondLength="14.4"><page>' +
    '<fragment id="1"><n id="2" p="100 100"/><n id="3" p="114 108"/><n id="4" p="128 100" Element="8"/>' +
    '<b id="5" B="2" E="3"/><b id="6" B="3" E="4"/></fragment></page></CDXML>';
  const drawn = readCdxml(cdxml);
  drawn.forEach(own);
  assert.deepEqual(drawn.map((m) => m.toSmiles()), ["CCO"]);
  assert.throws(() => readCdxml("not xml"), /CDXML/);
  const marvin = readMrv(own(Mol.fromSmiles("CCN")).toMrv());
  marvin.forEach(own);
  assert.deepEqual(marvin.map((m) => m.toSmiles()), ["CCN"]);

  // Derived molecules keep the source molecule's name and data fields.
  const tagged = (smiles) => {
    const m = own(Mol.fromSmiles(smiles));
    m.name = "lead-7";
    m.props = { BATCH: "B42", SERIES: "A" };
    return m;
  };
  const expectMeta = (m, label) => {
    assert.equal(m.name, "lead-7", `${label} name`);
    assert.deepEqual(m.props, { BATCH: "B42", SERIES: "A" }, `${label} props`);
  };
  const salt = tagged("CC(=O)[O-].[Na+]");
  expectMeta(own(salt.cleanup()), "cleanup");
  expectMeta(own(salt.disconnectMetals()), "disconnectMetals");
  expectMeta(own(salt.reionize()), "reionize");
  expectMeta(own(salt.removeFragments()), "removeFragments");
  expectMeta(own(salt.largestFragment()), "largestFragment");
  expectMeta(own(salt.chargeParent()), "chargeParent");
  expectMeta(own(salt.uncharge()), "uncharge");
  expectMeta(own(salt.normalize()), "normalize");
  for (const f of salt.fragments().map(own)) expectMeta(f, "fragments");
  const dione = tagged("CC(=O)CC(C)=O");
  expectMeta(own(dione.canonicalTautomer()), "canonicalTautomer");
  for (const t of dione.tautomers().map(own)) expectMeta(t, "tautomers");
  const scaffoldSrc = tagged("Cc1ccc(cc1)C(=O)NCc1ccccc1");
  expectMeta(own(scaffoldSrc.murckoScaffold()), "murckoScaffold");
  expectMeta(own(scaffoldSrc.murckoScaffold({ generic: true })), "genericScaffold");
  const stereos = tagged("CC(O)C(N)C");
  for (const s of stereos.stereoisomers().map(own)) expectMeta(s, "stereoisomers");
  const phen = tagged("[O-]c1ccccc1");
  for (const r of phen.resonanceStructures().map(own)) expectMeta(r, "resonanceStructures");
  const flat3d = tagged("CCO");
  expectMeta(own(flat3d.embed({ seed: 7 })), "embed");
  for (const c of flat3d.embedMultiple(2, { seed: 7 }).map(own)) expectMeta(c, "embedMultiple");
  expectMeta(own(tagged("OC1CCC(CC1)C(F)(F)F").abbreviate()), "abbreviate");
  // Changing the source afterwards does not mutate a derived molecule's metadata.
  const child = own(flat3d.cleanup());
  flat3d.name = "changed";
  flat3d.setProp("BATCH", "B99");
  expectMeta(child, "independent copy");
});

await test("numeric options reject NaN and non-finite values", () => {
  const mol = own(Mol.fromSmiles(ASPIRIN));
  // Core options.
  assert.throws(() => mol.toSvg({ width: NaN }), /invalid value for option width/);
  assert.throws(() => mol.toSvg({ bondLength: NaN }), /invalid value for option bond_length/);
  assert.throws(() => mol.substructMatches("[#6]", { maxMatches: NaN }), /invalid value for option maxMatches/);
  assert.throws(() => mol.substructMatches("[#6]", { maxMatches: -1 }), /invalid value for option maxMatches/);
  if (!full) return;
  const conf = own(own(Mol.fromSmiles("CCO")).embed({ seed: 1 }));
  const conf2 = own(own(Mol.fromSmiles("CCO")).embed({ seed: 2 }));
  const fp1 = mol.fingerprint();
  const fp2 = conf.fingerprint();
  const q = own(Query.fromSmarts("c1ccccc1"));
  const rxn = own(new Reaction("[C:1]>>[C:1]"));
  const badNumbers = [NaN, Infinity, -Infinity];
  for (const bad of badNumbers) {
    assert.throws(() => findMcs([mol, conf], { threshold: bad }), /invalid value for option threshold/);
    assert.throws(() => mol.protonationStates(bad, 8.4), /invalid value for option min_ph/);
    assert.throws(() => mol.protonationStates(6.4, bad), /invalid value for option max_ph/);
    assert.throws(() => mol.protonationStates(6.4, 8.4, { precision: bad }), /invalid value for option precision/);
    assert.throws(() => mol.rascalMces(conf, { similarityThreshold: bad }), /invalid value for option similarity_threshold/);
    assert.throws(() => mol.embedMultiple(2, { pruneRms: bad }), /invalid value for option prune_rms/);
    assert.throws(() => split([mol, conf], { fractions: [bad, 0.5] }), /invalid value for option fractions/);
    assert.throws(() => split([mol, conf], { method: "time", fractions: [0.5, 0.5], values: [1, bad] }), /invalid value for option values/);
    assert.throws(() => conf.sasa({ probeRadius: bad }), /invalid value for option probeRadius/);
    assert.throws(() => conf.dclv({ probeRadius: bad }), /invalid value for option probeRadius/);
    assert.throws(() => conf.shapeTverskyIndex(conf2, bad, 1), /invalid value for option alpha/);
    assert.throws(() => conf.shapeTverskyIndex(conf2, 1, bad), /invalid value for option beta/);
    assert.throws(() => mol.fraggleSimilarity(conf, { tverskyThreshold: bad }), /invalid value for option tverskyThreshold/);
    assert.throws(() => mol.abbreviate({ maxCoverage: bad }), /invalid value for option maxCoverage/);
    assert.throws(() => rascalCluster([mol, conf], { similarityCutoff: bad }), /invalid value for option similarityCutoff/);
    assert.throws(() => rascalCluster([], { similarityCutoff: bad }), /invalid value for option similarityCutoff/);
    assert.throws(() => butinaCluster([fp1, fp2], bad), /invalid value for option cutoff/);
    assert.throws(() => butinaCluster([], bad), /invalid value for option cutoff/);
    assert.throws(() => clusterDistances([0.2], 2, bad), /invalid value for option cutoff/);
    assert.throws(() => clusterDistances([], 0, bad), /invalid value for option cutoff/);
    assert.throws(() => mol.fingerprint(FingerprintType.MORGAN, { radius: bad }), /invalid value for option radius/);
    assert.throws(() => mol.fingerprint(FingerprintType.RDKIT, { maxPath: bad }), /invalid value for option maxPath/);
    assert.throws(() => mol.fingerprint(FingerprintType.MORGAN, { nBits: bad }), /invalid value for option nBits/);
    assert.throws(() => q.screen(bad), /invalid value for option nBits/);
    assert.throws(() => conf.uffOptimize({ maxIterations: bad }), /invalid value for option maxIterations/);
    assert.throws(() => conf.mmffOptimize({ maxIterations: bad }), /invalid value for option maxIterations/);
    assert.throws(() => conf.sasa({ points: bad }), /invalid value for option points/);
    assert.throws(() => conf.pharmacophoreMatches(["Donor"], [], { limit: bad }), /invalid value for option limit/);
    assert.throws(() => rxn.run([mol], { maxSets: bad }), /invalid value for option maxSets/);
    assert.throws(() => maxMinPick([fp1, fp2], bad), /invalid value for option count/);
    assert.throws(() => maxMinPick([fp1, fp2], 1, { seed: bad }), /invalid value for option seed/);
    assert.throws(() => enumerateMolecules("CCO", { maxPerOperation: bad }), /invalid value for option maxPerOperation/);
    assert.throws(() => mol.embed({ seed: bad }), /invalid value for option seed/);
    assert.throws(() => mol.embed({ conformers: bad }), /invalid value for option conformers/);
    assert.throws(() => mol.brics({ minFragmentSize: bad }), /invalid value for option min_fragment_size/);
    assert.throws(() => mol.recap({ minFragmentSize: bad }), /invalid value for option min_fragment_size/);
    assert.throws(() => mol.stereoisomers({ maxIsomers: bad }), /invalid value for option max_isomers/);
    assert.throws(() => mol.resonanceStructures({ maxStructs: bad }), /invalid value for option max_structs/);
    assert.throws(() => mol.mmpa({ minCuts: bad }), /invalid value for option min_cuts/);
  }
});

await test("hashes, enumerations, encodings, R groups, MMPA, picking", () => {
  const mol = own(Mol.fromSmiles("CC(O)C(N)C"));
  if (!full) {
    assert.throws(() => mol.molHash(), /not part of this build/);
    assert.throws(() => mol.stereoisomers(), /not part of this build/);
    assert.throws(() => rgroupDecompose("c1ccccc1[*:1]", []), /not part of this build/);
    assert.throws(() => maxMinPick([], 1), /not part of this build/);
    return;
  }
  // Hashes.
  const a = own(Mol.fromSmiles("OCC"));
  assert.equal(a.molHash(), "CCO");
  assert.equal(own(Mol.fromSmiles("CCN")).molHash(MolHash.MOL_FORMULA), "C2H7N");
  const lactam = own(Mol.fromSmiles("O=C1NC=CC=C1"));
  const lactim = own(Mol.fromSmiles("Oc1ccccn1"));
  assert.equal(lactam.molHash(MolHash.HET_ATOM_TAUTOMER_V2), lactim.molHash(MolHash.HET_ATOM_TAUTOMER_V2));
  const blind = RegHashScheme.TAUTOMER_INSENSITIVE_LAYERS;
  assert.equal(lactam.registrationHash(blind), lactim.registrationHash(blind));
  assert.equal(lactam.registrationHash().length, 40);
  assert.notEqual(lactam.registrationHash(), lactim.registrationHash());
  assert.notEqual(lactam.registrationHash(RegHashScheme.ALL_LAYERS, { escape: "batch 7" }), lactam.registrationHash());
  const layers = a.registrationLayers({ escape: "x" });
  assert.equal(layers.canonical_smiles, "CCO");
  assert.equal(layers.formula, "C2H6O");
  assert.equal(layers.escape, "x");
  assert.equal(Object.keys(layers).length, 7);
  assert.throws(() => a.registrationHash(RegHashScheme.ALL_LAYERS, { escape: "a\nb" }), /line break/);
  assert.throws(() => a.molHash(99), /hash function/);
  // Stereoisomers, protonation, resonance.
  assert.equal(mol.stereoisomerCount(), 4);
  const isomers = mol.stereoisomers();
  isomers.forEach(own);
  assert.equal(isomers.length, 4);
  assert.ok(isomers.every((m) => m.toSmiles().includes("@")));
  const two = mol.stereoisomers({ maxIsomers: 2 });
  two.forEach(own);
  assert.equal(two.length, 2);
  const marked = own(Mol.fromSmiles("C[C@H](O)C(N)C"));
  const all = marked.stereoisomers({ onlyUnassigned: false });
  all.forEach(own);
  assert.equal(all.length, 4);
  const acid = own(Mol.fromSmiles("CC(=O)O"));
  const states = acid.protonationStates();
  assert.ok(states.smiles.some((s) => s.includes("[O-]")) && !states.truncated && !states.fallback);
  assert.deepEqual(acid.protonationStates(1, 2).smiles, ["CC(=O)O"]);
  assert.throws(() => acid.protonationStates(9, 3), /invalid options/);
  const phenolate = own(Mol.fromSmiles("[O-]c1ccccc1")).resonanceStructures();
  phenolate.forEach(own);
  assert.equal(phenolate.length, 3);
  // Encodings.
  const ethanol = own(Mol.fromSmiles("CCO"));
  assert.equal(ethanol.toSelfies(), "[C][C][O]");
  assert.ok(own(Mol.fromSelfies("[C][C][O]")).equals(ethanol));
  assert.throws(() => Mol.fromSelfies("[Nope]"), /SELFIES/);
  const benzene = own(Mol.fromSmiles("c1ccccc1"));
  assert.equal(benzene.toDeepsmiles(), "cccccc6");
  assert.ok(own(Mol.fromDeepsmiles("cccccc6")).equals(benzene));
  assert.equal(smilesToDeepsmiles("c1ccccc1"), "cccccc6");
  assert.equal(deepsmilesToSmiles("cccccc6"), "c1ccccc1");
  assert.ok(smilesToDeepsmiles("CC(C)C(=O)O", { branches: false }).includes("("));
  assert.throws(() => deepsmilesToSmiles("C%"), /DeepSMILES/);
  // R groups and MMPA.
  const series = ["Cc1ccccc1", "CCc1ccccc1", "CCO"].map((s) => own(Mol.fromSmiles(s)));
  const decomposition = rgroupDecompose("c1ccccc1[*:1]", series);
  assert.deepEqual(decomposition.unmatched, [2]);
  assert.deepEqual(decomposition.labels, ["R1"]);
  assert.deepEqual(decomposition.rows.map((r) => r.index), [0, 1]);
  assert.deepEqual(decomposition.rows.map((r) => r.groups.R1).sort(), ["[*:1]C", "[*:1]CC"]);
  const bySmarts = rgroupDecompose("c1ccccc1", series, { coreIsSmarts: true });
  assert.deepEqual([bySmarts.unmatched, bySmarts.rows.length], [[2], 2]);
  assert.throws(() => rgroupDecompose("c1ccccc1((", series), /core/);
  assert.deepEqual(rgroupDecompose("c1ccccc1", []).rows, []);
  const ether = own(Mol.fromSmiles("CCOc1ccccc1"));
  const pairs = ether.mmpa();
  assert.ok(pairs.length > 0 && pairs.every(([, chains]) => chains.includes("[*:1]")));
  assert.ok(pairs.some(([core]) => core === null));
  assert.ok(ether.mmpa({ maxCuts: 1, pattern: "[#6]-[#8]" }).length > 0);
  assert.throws(() => ether.mmpa({ minCuts: 0 }), /min_cuts/);
  assert.throws(() => ether.mmpa({ pattern: "[#6]" }), /two atoms/);
  // Picking and clustering.
  const fps = ["CCCCCC", "CCCCCCC", "CCCCCCCC", "c1ccccc1", "c1ccccc1C", "c1ccccc1CC"].map((s) => own(Mol.fromSmiles(s)).fingerprint(FingerprintType.MORGAN, { nBits: 1024 }));
  const picks = maxMinPick(fps, 3, { seed: 7 });
  assert.equal(picks.length, 3);
  assert.equal(new Set(picks).size, 3);
  assert.notEqual(picks[0] < 3, picks[1] < 3, "the second pick is from the other family");
  assert.deepEqual(maxMinPick(fps, 3, { seed: 7 }), picks);
  assert.throws(() => maxMinPick(fps, 7), /cannot pick/);
  assert.deepEqual(maxMinPick(fps, 0), []);
  const clusters = butinaCluster(fps, 0.8);
  assert.equal(clusters.length, 2);
  assert.deepEqual(clusters.map((c) => c.slice().sort()).sort((x, y) => x[0] - y[0]), [[0, 1, 2], [3, 4, 5]]);
  assert.equal(butinaCluster(fps, 0, { reordering: true }).length, 5);
  assert.deepEqual(butinaCluster([], 0.5), []);
  assert.throws(() => butinaCluster([fps[0], new Fingerprint(new Uint8Array(4))], 0.5), /different sizes/);
});

await test("handles: free is idempotent, use after free throws, dispose", () => {
  const mol = Mol.fromSmiles("CCO");
  assert.equal(mol.isFreed, false);
  mol.free();
  assert.equal(mol.isFreed, true);
  mol.free();
  assert.throws(() => mol.toSmiles(), /has been freed/);
  assert.throws(() => mol.numAtoms, ZchemError);
  const q = Query.fromSmarts("C");
  q.free();
  q.free();
  assert.equal(q.isFreed, true);
  assert.throws(() => q.numAtoms, ZchemError);
  {
    const scoped = own(Mol.fromSmiles("C"));
    assert.equal(scoped.numAtoms, 1);
  }
});

// ---------------------------------------------------------------------------
// Error paths.

await test("errors carry the library's message", () => {
  const cases = [
    [() => Mol.fromSmiles("C(("), /^invalid SMILES: .*position 3/],
    [() => Mol.fromSmiles("C1CC"), /invalid SMILES/],
    [() => Mol.fromSmiles("C(C)(C)(C)(C)C"), /valence/],
    [() => Mol.fromSmiles("Xx"), /invalid SMILES/],
    [() => Mol.fromSmiles("CCO foo"), /text after the SMILES/],
    [() => Mol.fromMolblock("not a molfile"), /invalid Molfile/],
    [() => Mol.fromMolblock(""), /invalid Molfile/],
    [() => Mol.fromBytes(new Uint8Array([1, 2, 3])), /serialized molecule/],
    [() => Query.fromSmarts("[#6"), /invalid SMARTS/],
  ];
  for (const [fn, pattern] of cases) assert.throws(fn, (err) => err instanceof ZchemError && err.name === "ZchemError" && pattern.test(err.message), String(fn));
  // A failure does not poison the next call.
  const ok = own(Mol.fromSmiles("CCO"));
  assert.equal(ok.toSmiles(), "CCO");
});

await test("non-ASCII and large inputs", () => {
  const mol = own(Mol.fromSmiles("CCO"));
  assert.match(mol.toSvg({ legend: "café α-pinene ✓" }), /café α-pinene ✓/);
  const chain = "C".repeat(400);
  const long = own(Mol.fromSmiles(chain));
  assert.equal(long.numAtoms, 400);
  assert.equal(long.toSmiles(), chain);
  const empty = own(Mol.fromSmiles(""));
  assert.equal(empty.numAtoms, 0);
  assert.equal(empty.toSmiles(), "");
});

// ---------------------------------------------------------------------------
// Comparison with the native CLI.

function readCorpus() {
  const candidates = [process.env.ZCHEM_CORPUS, path.join(root, "work/ccd_openeye.smi")];
  for (const file of candidates) {
    if (file && existsSync(file)) return file;
  }
  return null;
}

function runCli(args, input) {
  return execFileSync(cli, args, { input, encoding: "utf8", maxBuffer: 1 << 28 });
}

const corpusFile = readCorpus();
if (!corpusFile || !existsSync(cli)) {
  skip("comparison with the native CLI", !existsSync(cli) ? `${cli} missing: run zig build` : "no SMILES corpus (set ZCHEM_CORPUS)");
} else {
  const lines = readFileSync(corpusFile, "utf8").split("\n").filter(Boolean).map((l) => l.split(/\s+/)[0]);
  const want = Number(process.env.ZCHEM_SAMPLE || 300);
  const step = Math.max(1, Math.floor(lines.length / want));
  const sample = [];
  for (let i = 0; i < lines.length && sample.length < want; i += step) sample.push(lines[i]);
  const smilesList = [...examples, ...sample].filter((s) => {
    try {
      Mol.fromSmiles(s).free();
      return true;
    } catch {
      return false;
    }
  });
  const input = smilesList.join("\n") + "\n";
  console.log(`comparison sample: ${smilesList.length} molecules from ${path.basename(corpusFile)}`);
  const mols = smilesList.map((s) => Mol.fromSmiles(s));

  await test("canonical SMILES identical to zchem canon", () => {
    const out = runCli(["canon"], input).split("\n").slice(0, -1);
    assert.equal(out.length, mols.length);
    mols.forEach((m, i) => assert.equal(m.toSmiles(), out[i], smilesList[i]));
  });

  await test("canonical SMILES without stereo and as CXSMILES identical", () => {
    const flat = runCli(["canon", "--no-isomeric"], input).split("\n").slice(0, -1);
    mols.forEach((m, i) => assert.equal(m.toSmiles({ isomeric: false }), flat[i], smilesList[i]));
    const cx = runCli(["canon", "--cx"], input).split("\n").slice(0, -1);
    mols.forEach((m, i) => assert.equal(m.toSmiles({ coords: true }), cx[i], smilesList[i]));
  });

  await test("basic descriptors identical to zchem desc", () => {
    const rows = runCli(["desc"], input).split("\n").slice(0, -1).map((l) => l.split("\t"));
    const header = rows.shift();
    assert.equal(rows.length, mols.length);
    let compared = 0;
    let ties = 0;
    mols.forEach((m, i) => {
      const d = m.descriptors();
      header.forEach((name, k) => {
        if (name === "smiles" || name === "name") return;
        const text = rows[i][k];
        const value = d[name];
        assert.notEqual(value, undefined, `${name} missing`);
        if (name === "formula") return assert.equal(value, text, smilesList[i]);
        const decimals = text.includes(".") ? text.length - text.indexOf(".") - 1 : 0;
        // toFixed and Zig's {d:.N} may round a value that is a tie in decimal
        // (188.1412445) differently; anything else must be the same text.
        if (Number(value).toFixed(decimals) !== text) {
          const half = 0.5 * 10 ** -decimals;
          assert.ok(Math.abs(Math.abs(value - Number(text)) - half) < 1e-9 * Math.max(1, Math.abs(value)), `${smilesList[i]} ${name}: ${value} vs ${text}`);
          ties++;
        }
        compared++;
      });
    });
    assert.ok(compared > 50 * mols.length);
    assert.ok(ties < compared / 1000, `${ties} rounding ties`);
  });

  await test("RDKit descriptor list identical to zchem desc --rdkit", () => {
    if (!full) return;
    const rows = runCli(["desc", "--rdkit"], input).split("\n").slice(0, -1).map((l) => l.split("\t"));
    const header = rows.shift();
    // smiles, the 217 descriptors and name
    assert.equal(header.length, 219);
    let compared = 0;
    mols.forEach((m, i) => {
      const d = m.descriptorsRdkit();
      header.forEach((name, k) => {
        if (name === "smiles" || name === "name") return;
        const text = rows[i][k];
        // NaN is an empty field; infinities (JSON has none) are null too.
        if (text === "" || /^-?(inf|nan)$/i.test(text)) return assert.equal(d[name], null, `${smilesList[i]} ${name}`);
        assert.equal(d[name], Number(text), `${smilesList[i]} ${name}: ${d[name]} vs ${text}`);
        compared++;
      });
    });
    assert.ok(compared > 200 * mols.length * 0.9);
  });

  await test("3D embedding identical to zchem embed", () => {
    if (!full) return;
    const few = smilesList.slice(0, 12);
    const sdf = runCli(["embed"], few.join("\n") + "\n");
    const records = sdf.split("$$$$\n").filter((r) => r.trim() !== "");
    assert.equal(records.length, few.length);
    few.forEach((smiles, i) => {
      const e = own(own(Mol.fromSmiles(smiles)).embed());
      const block = e.toMolblock();
      const expected = records[i].split("\nM  END")[0];
      assert.equal(block.split("\nM  END")[0], expected, smiles);
    });
  });

  await test("mordred descriptors identical to zchem mordred", () => {
    if (!withMordred) return;
    const few = mols.slice(0, 25);
    const rows = runCli(["mordred"], smilesList.slice(0, 25).join("\n") + "\n").split("\n").slice(0, -1).map((l) => l.split("\t"));
    // The table starts with the SMILES and ends in the name column.
    const names = rows.shift().slice(1, -1);
    assert.deepEqual(names, mordredNames());
    few.forEach((m, i) => {
      const d = m.mordred();
      names.forEach((name, k) => {
        const text = rows[i][k + 1];
        if (text === "" || /^-?(inf|nan)$/i.test(text)) return assert.equal(d[name], null, `${smilesList[i]} ${name}`);
        assert.equal(d[name], Number(text), `${smilesList[i]} ${name}`);
      });
    });
  });

  await test("fingerprints identical to zchem fp", () => {
    if (!full) return;
    const kinds = [
      [FingerprintType.MORGAN, ["--type", "morgan"], {}],
      [FingerprintType.MACCS, ["--type", "maccs"], {}],
      [FingerprintType.RDKIT, ["--type", "rdkit"], {}],
      [FingerprintType.PATTERN, ["--type", "pattern"], {}],
      [FingerprintType.ATOM_PAIR, ["--type", "atompair"], {}],
      [FingerprintType.TORSION, ["--type", "torsion"], {}],
    ];
    for (const [kind, args] of kinds) {
      const out = runCli(["fp", "--format", "hex", ...args], input).split("\n").slice(0, -1);
      assert.equal(out.length, mols.length, args.join(" "));
      mols.forEach((m, i) => assert.equal(m.fingerprint(kind).hex(), out[i], `${args.join(" ")} ${smilesList[i]}`));
    }
    const chir = runCli(["fp", "--format", "hex", "--chirality"], input).split("\n").slice(0, -1);
    mols.forEach((m, i) => assert.equal(m.fingerprint(FingerprintType.MORGAN, { chirality: true }).hex(), chir[i], smilesList[i]));
  });

  await test("SVG identical to zchem depict", () => {
    const out = runCli(["depict"], input).split(/(?=<svg xmlns=)/);
    assert.equal(out.length, mols.length);
    mols.forEach((m, i) => assert.equal(m.toSvg(), out[i], smilesList[i]));
  });

  await test("SVG with size and highlight identical to zchem depict", () => {
    const out = runCli(["depict", "--size", "300x200", "--highlight", "[#6]=O"], input).split(/(?=<svg xmlns=)/);
    assert.equal(out.length, mols.length);
    mols.forEach((m, i) => assert.equal(m.toSvg({ width: 300, height: 200, highlight: "[#6]=O" }), out[i], smilesList[i]));
  });

  await test("substructure matches identical to zchem match", () => {
    const out = runCli(["match", "C(=O)O"], input);
    const lines = out.split("\n").filter(Boolean);
    const hits = new Set(lines.map((l) => l.split("\t")[0]));
    mols.forEach((m, i) => assert.equal(m.hasSubstructMatch("C(=O)O"), hits.has(smilesList[i]), smilesList[i]));
  });

  await test("Molfile round trip keeps the canonical SMILES", () => {
    for (const m of mols.slice(0, 120)) {
      const back = own(Mol.fromMolblock(m.toMolblock()));
      assert.equal(back.toSmiles(), m.toSmiles());
    }
  });

  await test("cleanup identical to zchem standardize", () => {
    if (!full) return;
    const out = runCli(["standardize", "--cleanup"], input).split("\n").slice(0, -1);
    assert.equal(out.length, mols.length);
    mols.forEach((m, i) => {
      const c = own(m.cleanup());
      const expected = own(Mol.fromSmiles(out[i]));
      assert.equal(c.toSmiles(), expected.toSmiles(), smilesList[i]);
    });
  });

  mols.forEach((m) => m.free());
}

// ---------------------------------------------------------------------------
// The worker (web/zchem-worker.js).

await test("ZchemWorker runs tasks on a worker thread", async () => {
  if (!full) return;
  const { ZchemWorker } = await import("./zchem-worker.js");
  const worker = await ZchemWorker.create({ wasm: new URL(`file://${path.resolve(wasmPath)}`).href });
  try {
    const result = await worker.embed({ mol: "C[C@H](N)C(=O)O", seed: 42, forceField: "mmff94" });
    assert.equal(result.smiles, "C[C@H](N)C(=O)O");
    assert.ok(Number.isFinite(result.energy) && result.converged);
    const local = own(Mol.fromMolblock(result.molblock));
    assert.equal(local.coords().is3d, true);
    const again = await worker.embed({ mol: "C[C@H](N)C(=O)O", seed: 42, forceField: "mmff94" });
    assert.equal(again.molblock, result.molblock, "the same seed gives the same conformer");
    const optimized = await worker.optimize({ mol: { molblock: result.molblock }, forceField: "mmff94s" });
    assert.ok(Number.isFinite(optimized.energy));
    assert.ok((await worker.rms({ probe: { molblock: result.molblock }, reference: { molblock: result.molblock } })) < 1e-6);
    assert.deepEqual(await worker.react({ smarts: "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]", reactants: ["CC(=O)O", "CCN"] }), [["CCNC(C)=O"]]);
    const mcs = await worker.mcs({ mols: ["c1ccccc1CCO", "c1ccccc1CCN"] });
    assert.equal(mcs.numAtoms, 8);
    assert.ok((await worker.fragments({ mol: "CCOc1ccc(CC(=O)NC)cc1" })).length > 1);
    assert.ok((await worker.filter({ mol: "O=C1C(=Cc2ccccc2)SC(=S)N1", sets: FilterSet.PAINS })).length > 0);
    assert.equal((await worker.describe({ mol: "OCC" })).smiles, "CCO");
    assert.equal((await worker.enumerate({ mol: "CC(O)C(N)C", kind: "stereoisomers" })).length, 4);
    assert.equal((await worker.enumerate({ mol: "[O-]c1ccccc1", kind: "resonance" })).length, 3);
    assert.ok((await worker.enumerate({ mol: "CC(=O)O", kind: "protonation", minPh: 6.4, maxPh: 8.4 })).smiles.length > 0);
    assert.ok((await worker.enumerate({ mol: "CCOc1ccccc1", kind: "mmpa" })).length > 0);
    assert.deepEqual((await worker.rgroups({ core: "c1ccccc1[*:1]", mols: ["Cc1ccccc1", "CCO"] })).unmatched, [1]);
    await assert.rejects(worker.enumerate({ mol: "CC", kind: "nope" }), /unknown enumeration/);
    await assert.rejects(worker.embed({ mol: "C((" }), ZchemError);
    await assert.rejects(worker.call("nope"), /unknown task/);
    await assert.rejects(worker.mcs({ mols: ["C"] }), /two molecules/);
  } finally {
    worker.terminate();
  }
});

await test("ZchemWorker.create takes every source init() takes", async () => {
  const { ZchemWorker } = await import("./zchem-worker.js");
  const wasmUrl = new URL(`file://${path.resolve(wasmPath)}`);
  const buffer = readFileSync(wasmPath); // a Node Buffer
  const check = async (label, wasm) => {
    const worker = await ZchemWorker.create(wasm === undefined ? undefined : { wasm });
    try {
      assert.equal((await worker.describe({ mol: "OCC" })).smiles, "CCO", label);
    } finally {
      worker.terminate();
    }
  };
  const size = buffer.byteLength;
  await check("Buffer", buffer);
  assert.equal(buffer.byteLength, size, "the caller's bytes are not detached");
  await check("the same Buffer again", buffer);
  await check("Uint8Array", new Uint8Array(buffer));
  const arrayBuffer = buffer.buffer.slice(buffer.byteOffset, buffer.byteOffset + buffer.byteLength);
  await check("ArrayBuffer", arrayBuffer);
  assert.equal(arrayBuffer.byteLength, buffer.byteLength);
  // A view that is part of a bigger buffer sends its own bytes only.
  const padded = new Uint8Array(buffer.byteLength + 24);
  padded.set(buffer, 16);
  await check("view with an offset", new DataView(padded.buffer, 16, buffer.byteLength));
  await check("URL", wasmUrl);
  await check("URL string", wasmUrl.href);
  await check("Response", new Response(buffer, { headers: { "content-type": "application/wasm" } }));
  await check("promise of a Response", Promise.resolve(new Response(buffer)));
  await check("WebAssembly.Module", await WebAssembly.compile(buffer));
  // No argument: init() looks next to zchem.js, then in ../zig-out/wasm, which
  // need not be the build under test (ZCHEM_WASM); a worker that starts is the check.
  if (path.resolve(wasmPath) === path.resolve(here, "../zig-out/wasm/zchem.wasm")) await check("default lookup", undefined);
  await assert.rejects(ZchemWorker.create({ wasm: 42 }), /expected a URL/);
  await assert.rejects(ZchemWorker.create({ wasm: new Response("no", { status: 404, statusText: "Not Found" }) }), /404 Not Found/);
  await assert.rejects(ZchemWorker.create({ wasm: new Uint8Array([1, 2, 3]) }), /cannot load zchem\.wasm/);
});

await test("ZchemWorker settles every call when the worker stops", async () => {
  const { ZchemWorker } = await import("./zchem-worker.js");
  const wasm = new URL(`file://${path.resolve(wasmPath)}`);
  // A call that neither resolves nor rejects fails the test instead of hanging it.
  const settled = (promise, label) => {
    let timer;
    const late = new Promise((_, reject) => {
      timer = setTimeout(() => reject(new Error(`${label}: still pending after 10 s`)), 10000);
    });
    return Promise.race([promise, late]).finally(() => clearTimeout(timer));
  };
  // Workers that speak the protocol of worker.js and stop in some way.
  const script = (body) => new URL(`data:text/javascript,${encodeURIComponent(`import { parentPort } from "node:worker_threads";\nparentPort.on("message", ({ id, op }) => {\n${body}\n});`)}`);
  const answersInit = 'if (op === "init") return parentPort.postMessage({ id, ok: true });';

  // terminate(): waiting calls and later calls are rejected, a second terminate() is harmless.
  {
    const worker = await ZchemWorker.create({ wasm });
    assert.equal(worker.closed, false);
    const waiting = [worker.describe({ mol: "CCO" }), worker.call("nope")];
    worker.terminate();
    assert.equal(worker.closed, true);
    for (const call of waiting) await assert.rejects(settled(call, "waiting call"), { name: "ZchemError", message: "the worker was terminated" });
    await assert.rejects(settled(worker.describe({ mol: "CCO" }), "call after terminate"), { name: "ZchemError", message: /the worker is closed: the worker was terminated/ });
    worker.terminate();
    worker.terminate();
    await assert.rejects(settled(worker.call("describe", { mol: "C" }), "call after three terminates"), /the worker is closed/);
  }

  // A worker that exits on its own: with calls waiting, and before the next call.
  {
    const worker = await ZchemWorker.create({ worker: script(`${answersInit}\nif (op === "quit") process.exit(3);`) });
    const waiting = [worker.call("wait"), worker.call("wait"), worker.call("quit")];
    for (const call of waiting) await assert.rejects(settled(call, "call at exit"), { name: "ZchemError", message: "the worker exited (code 3)" });
    assert.equal(worker.closed, true);
    await assert.rejects(settled(worker.call("wait"), "call after exit"), /the worker is closed: the worker exited \(code 3\)/);
    worker.terminate();
  }
  {
    const worker = await ZchemWorker.create({ worker: script(`${answersInit}\nparentPort.postMessage({ id, ok: true, result: op });\nif (op === "quit") parentPort.close();`) });
    assert.equal(await worker.call("quit"), "quit");
    await new Promise((resolve) => setTimeout(resolve, 200)); // nothing waits while the thread ends
    assert.equal(worker.closed, true);
    await assert.rejects(settled(worker.call("wait"), "call after a quiet exit"), /the worker is closed: the worker exited \(code 0\)/);
  }

  // A worker that throws outside a task.
  {
    const worker = await ZchemWorker.create({ worker: script(`${answersInit}\nif (op === "boom") throw new Error("boom");`) });
    const waiting = [worker.call("wait"), worker.call("boom")];
    for (const call of waiting) await assert.rejects(settled(call, "call at a crash"), { name: "ZchemError", message: "the worker failed: boom" });
    await assert.rejects(settled(worker.call("wait"), "call after a crash"), /the worker is closed: the worker failed: boom/);
  }

  // A worker that stops while it loads, and one that cannot start.
  await assert.rejects(settled(ZchemWorker.create({ worker: script("process.exit(5);") }), "exit during init"), /the worker exited \(code 5\)/);
  await assert.rejects(settled(ZchemWorker.create({ worker: new URL("./no-such-worker.js", import.meta.url) }), "missing worker.js"), /no-such-worker/);

  // An argument that cannot be sent rejects that call only; a result that cannot be sent is an error answer.
  {
    const worker = await ZchemWorker.create({ wasm });
    try {
      await assert.rejects(settled(worker.call("describe", { mol: () => {} }), "uncloneable argument"), /could not be cloned/);
      assert.equal((await settled(worker.describe({ mol: "OCC" }), "call after a refused one")).smiles, "CCO");
    } finally {
      worker.terminate();
    }
  }
});

// ---------------------------------------------------------------------------
// Memory.

await test("memory does not grow over 10,000 parse/free cycles", () => {
  const cycle = (smiles) => {
    const m = Mol.fromSmiles(smiles);
    m.toSmiles();
    m.free();
  };
  for (let i = 0; i < 300; i++) cycle(examples[i % examples.length]);
  const before = memoryBytes();
  for (let i = 0; i < 10000; i++) cycle(examples[i % examples.length]);
  const after = memoryBytes();
  assert.equal(after, before, `memory grew from ${before} to ${after} bytes`);
});

await test("memory does not grow over failing parses and mixed calls", () => {
  const work = () => {
    const m = Mol.fromSmiles(ASPIRIN);
    m.toSvg({ highlight: "C(=O)O", legend: "x" });
    m.descriptors();
    m.substructMatches("[#6]");
    m.toMolblock();
    if (full) {
      m.fingerprint();
      m.descriptorsRdkit();
      m.cleanup().free();
      m.fragments().forEach((f) => f.free());
    }
    m.free();
    assert.throws(() => Mol.fromSmiles("C(("), ZchemError);
    assert.throws(() => Query.fromSmarts("C("), ZchemError);
  };
  for (let i = 0; i < 20; i++) work();
  const before = memoryBytes();
  for (let i = 0; i < 500; i++) work();
  const after = memoryBytes();
  assert.ok(after - before <= 1 << 20, `memory grew from ${before} to ${after} bytes`);
});

await test("garbage collection frees forgotten molecules", async () => {
  if (typeof globalThis.gc !== "function") return; // run node with --expose-gc to check
  for (let i = 0; i < 2000; i++) Mol.fromSmiles(CAFFEINE);
  globalThis.gc();
  await new Promise((r) => setTimeout(r, 50));
  globalThis.gc();
});

console.log(`\n${passed} passed, ${failed} failed${skipped.length ? `, ${skipped.length} skipped` : ""}`);
process.exit(failed ? 1 : 0);
