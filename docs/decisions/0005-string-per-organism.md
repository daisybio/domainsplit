# 0005: STRING links are fetched per organism
Date: 2026-12-12 · Status: accepted · Task: none

## Context
The all-organism STRING links file is 138 GB and almost entirely irrelevant, and a column affinity bug once broke domainbenchmark.

## Decision
The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- **STRING is fetched per organism, never as the monolith.** `protein.links.v12.0.txt.gz` (all organisms) is 138 GB and >99 % irrelevant, so `FETCH_STRING_LINKS` downloads `<taxid>.protein.links.v<rel>.txt.gz` per taxon and drops every edge whose endpoints are not both in this run's `protein` table — `insert_ppi.py` therefore sees a small file and streams it. **The taxon list comes from the STRING id prefixes (`9606.ENSP…`), not from `protein.taxon_id`**: UniProt's `OX` can be strain-level with no STRING file, while the prefix is STRING's own species id, so the join is exact by construction. A 404 per taxon is counted in `reports/string_taxa_report.tsv`, never fatal; _every_ taxon 404ing is. Setting `url_string` pins one explicit links file and skips the fetch, which is how `-profile test` stays offline. **TrEMBL proteins get no PPI enrichment and no links file changes that** — UniProt does not cross-reference STRING for unreviewed entries (measured: 4,616 `uniprot_trembl_human` entries carried 15 `DR STRING;` lines), so both parsers report the gap rather than leaving it to be re-investigated. **`score` is `REAL` in the schema and `float()`-parsed on insert**, and a non-numeric third field is fatal in `insert_ppi.py`. Both halves are needed and both were missing: the column used to be declared typeless (BLOB affinity, no conversion) while the streaming rewrite bound `parts[2]` verbatim — the earlier `pd.read_csv` version had parsed it — so `score` reached consumers as TEXT `'400'` and domainbenchmark's confidence filter raised `'>=' not supported between instances of 'str' and 'int'` mid-run. Same failure mode as the `start_pos`/`end_pos` affinity note in `INIT_DOMAINSPLIT_DB`.

## Consequences
AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
