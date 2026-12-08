-- Cases an audit of the extension found: interrupts, memory, sizes and
-- schemas. The extension lives in a schema of its own here.
CREATE SCHEMA chem;
CREATE EXTENSION zchem SCHEMA chem;
SET search_path = chem, public;

-- An interrupt while mol_filter_matches runs. The function gives up between
-- two catalogs when one is pending; what it then reported was the message
-- of whatever had failed last in the session, or none. A request to log the
-- memory contexts is an interrupt the call survives; a cancel is a cancel.
CREATE TABLE one AS SELECT 'O=C1C(=Cc2ccccc2)SC(=S)N1'::mol AS m;
SELECT 'not SMILES'::mol;
SELECT pg_log_backend_memory_contexts(pg_backend_pid()) AS asked, mol_filter_matches(m, 'PAINS') FROM one;
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, mol_filter_matches(m, 'ALL') FROM one;
SELECT mol_filter_matches(m, 'PAINS') FROM one;

