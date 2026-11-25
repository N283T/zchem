# zchem documentation

This directory is the source of zchem's documentation. It is plain Markdown
for now; a website can be generated from it later.

## Guide

Task-oriented pages for the command line, the Zig library and the bindings.
Every example on them is run by `zig build check-docs` or
`zig build test-guide`. Start at [guide/README.md](guide/README.md) or
[guide/getting-started.md](guide/getting-started.md).

## Reference

- [features.md](features.md) — what zchem does, by area
- [validation.md](validation.md) — how each area is checked against RDKit
  and other tools
- [performance.md](performance.md) — speed and memory against RDKit;
  [benchmarks.md](benchmarks.md) is the generated table
- [rdkit-differences.md](rdkit-differences.md) — where zchem differs from
  RDKit, and why
- [mordred-differences.md](mordred-differences.md),
  [other-tools-differences.md](other-tools-differences.md) — the same for
  mordred and other tools
- Topic notes: [fpindex.md](fpindex.md) (fingerprint index files),
  [mass-spec.md](mass-spec.md), [property-models.md](property-models.md),
  [dataset-tools.md](dataset-tools.md)

## Elsewhere

- [../pg/README.md](../pg/README.md) — PostgreSQL extension
- [../web/README.md](../web/README.md) — WebAssembly module
- [../python/README.md](../python/README.md) — Python package
- [../THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) — sources and licences
