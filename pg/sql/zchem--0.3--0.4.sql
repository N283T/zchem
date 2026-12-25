-- zchem 0.3 to 0.4: zchem_version() volatility and 64-bit mol hashing.
\echo Use "ALTER EXTENSION zchem UPDATE TO '0.4'" to load this file. \quit

-- zchem_version() changes when the extension is upgraded, so it must not
-- be IMMUTABLE (constant-folded or allowed in generated columns).
ALTER FUNCTION zchem_version() STABLE;

-- Extended (64-bit) hash function for mol_hash_ops, enabling hash
-- partitioning on mol columns.
CREATE FUNCTION mol_hash_extended(mol, bigint) RETURNS bigint
    AS 'MODULE_PATHNAME' LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

ALTER OPERATOR FAMILY mol_hash_ops USING hash ADD
    FUNCTION 2 mol_hash_extended(mol, bigint);

-- Note: the comment on mol_embed in zchem--0.1.sql saying the call cannot
-- be cancelled has been stale since 0.3; mol_embed runs under the
-- extension's interrupt watch like every other function.
