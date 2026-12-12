# 0003: instance_tier selects the protein universe
Date: 2026-12-12 · Status: accepted · Task: none

## Context
One parameter decides which UniProt entries are instances, and three other parameters are derived from it.

## Decision
The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- **`instance_tier` is the protein universe, and three params are derived from it.** One knob, four alternatives (not a ladder): `human_reviewed` (default, ~20 k entries), `all_species_reviewed` (~573 k), `human_any_review_status` (~200 k) and `all_species_any_review_status`, which **hard-fails** — it needs the 110 GB TrEMBL file and `FETCH_DOMAIN_META` parses the universe into an in-memory dict (daisybio/domainsplit#4). From it come `uniprot_dat_urls` (which files are downloaded), `swissprot_taxon_ids` (which taxa survive parsing) and `instance_tiers` (ppi-splitting's stratum-name list).

- **The derivation lives in `nextflow.config`, not in the workflow**, because `FETCH_DOMAIN_META` is in the read-only submodule and reads `params.instance_tiers` from its own script block, and `params` is read-only by the time a workflow body runs. A CLI `--instance_tier X` _is_ visible to the config — Nextflow merges command-line params into the binding before parsing it — which is what makes that work; each derived value guards on `!= null`, not truthiness, so an explicitly empty value survives. `tests/python/test_instance_tier_wiring.py` pins this.

- `instance_tier` → `instance_tiers` is **the only place the two vocabularies meet**. Upstream has no notion of `human_any_review_status`; this repo has no notion of `other_reviewed`.

- Upstream fills strata in the order `human_reviewed → other_reviewed → human_unreviewed → other_unreviewed`: **reviewed outranks human**. Lower strata fill _freely_, not as a top-up, so widening the universe reshapes the instance pool of families that were never dropped — only `human_reviewed` reproduces the previous run's numbers.

- The retired vocabulary is `human_only` (→ `human_reviewed`) and `any` (→ `all_species_reviewed`, **not** `all_species_any_review_status`). Both are rejected with the mapping rather than aliased, because aliasing `any` would silently change the universe of a working invocation.

- `ingest_instances.py` asserts the taxon invariant at the other end; `protein.reviewed` (from `instances.tsv`'s `source_db`) and `protein.taxon_id` make the result stratifiable, and `reports/ddi_tier_breakdown.tsv` counts surviving DDIs per stratum — a DDI above `human_reviewed` is one a narrower universe would have pruned.

## Consequences
AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
