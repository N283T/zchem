//! The version of zchem, the one place it is written in Zig code.
//! `build.zig` refuses to build when it differs from `build.zig.zon`; a
//! release also changes `python/pyproject.toml` and the module magic in
//! `pg/src/zchem_pg.c`.

pub const string = "0.1.0";
