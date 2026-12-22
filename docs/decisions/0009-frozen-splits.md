# 0009: Frozen splits for the thesis dataset
Date: 2026-12-12 · Status: accepted · Task: none

## Context
Negative sampling changes between runs, so the thesis needs a reproducible bundle of splits.

## Decision
The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- **Frozen splits** (`frozen_splits/`, `--frozen_splits`): a bundle of ppi-splitting's split CSVs plus FETCH_DOMAIN_META's outputs, gated three times (launch params/split set, `VERIFY_FROZEN_SPLITS` before ingest, `CHECK_FROZEN_DB` on membership + protein fingerprints before structure/subset). Both gates are `cache false` on purpose. Adding a param that changes instances, splits or external test membership means adding it to `frozenParamKeys()`.

## Consequences
AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
