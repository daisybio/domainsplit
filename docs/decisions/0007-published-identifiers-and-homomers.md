# 0007: Published identifiers key on Pfam accession; homomer handling

Date: 2026-12-12 · Status: accepted; self-loop override superseded by 0015 · Task: none

## Context

A surrogate integer id crossing a run boundary resolves to the wrong row instead of failing.

## Decision

The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- `domain.id` is a surrogate integer, so **nothing published keys on it**. The embedding HDF5s key on the Pfam accession (`h5[pfam_id][instance_id]`, `domain` is `UNIQUE(pfam_id)` so the two are 1:1), and carry no run identifier — accession keys need no cross-run guard. Anything new that leaves this pipeline must key on `pfam_id` too — a surrogate id crossing the boundary resolves to the wrong row in another run instead of failing.

- **`drop_homomer_ddi` (default false) removes same-family DDIs in two places**: `EXPORT_SPLIT_DDIS` keeps 3did homomers out of `PPI_SPLITTING`, and `PRUNE_UNREPRESENTED_DDIS` deletes every remaining one (sampled negatives, external sources; reason `homomer` in `pruned_ddis.tsv`). It also forces `neg_ilp_lambda_self_loop` to 0 in `metaOf`, because upstream's large-scale ILP sampler force-keeps a self-pair negative per family whenever that weight is > 0. Upstream samplers can still draw self-pair negatives, which are dropped after sampling, so a split can end up with slightly fewer negatives than positives.

## Consequences

AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
