# 0004: Domain instances come from the Pfam regions file; UniProt flat files have five consumers
Date: 2026-12-12 · Status: accepted · Task: none

## Context
Pfam publishes a redundancy-reduced FASTA that loses human family members, and the UniProt flat files are parsed by several steps with different needs.

## Decision
The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- The UniProt flat files in `uniprot_dat_urls` feed **five** consumers: GO terms, the accession→Pfam map, the protein FASTA, the STRING-id map (`DR STRING;`, which replaced the per-organism `url_uniprot_id_mapping` download) and `FETCH_DOMAIN_META`'s protein universe. `--dat` is repeatable and **Swiss-Prot must be listed first** — an accession promoted from TrEMBL to Swiss-Prot between releases is in both files and both parsers take the first writer. The accession→Pfam map is written for **reviewed entries only** (`--pfam-map-reviewed-only`, default on): it (`swissprot_pfam.tsv.gz`, `Entry\tPfam`) is read directly by `parse_single_domain_ppi.py`, which infers a DDI from a HIPPIE PPI between two _single-domain_ proteins, and on a TrEMBL entry "exactly one domain" is not a claim an automatic annotation over a possible fragment can support. HIPPIE is read by **UniProt accession only**; a file without `uniprot_accession_A/B` columns is rejected rather than silently yielding zero DDIs.

- **Domain instances come from `Pfam-A.regions.tsv.gz`, never `Pfam-A.fasta`.** Pfam publishes the FASTA 90 % non-redundant, which drops the human member of every well-conserved family — a 12,769-family human request kept only 2,140. The regions file has no redundancy reduction; it carries coordinates only, so the UniProt flat files supply sequence (`SQ`), taxon (`OX`) and the review flag (the `ID` line's `Reviewed;`/`Unreviewed;` token). That fix lives in the submodule's `bin/fetch_domains.py`.

## Consequences
AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
