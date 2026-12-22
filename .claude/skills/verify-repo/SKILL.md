---
name: verify-repo
description: How to prove a change in this repo works – which script checks what, fixtures and feature maps. Use when writing a phase's checks, verifying work, or before claiming something is done.
---
Scripts live in .claude/skills/verify-repo/scripts/ and are configured in config.sh. Each prints a short summary and exits non-zero on failure.

| Check | Command | Proves | Runtime | Where |
|---|---|---|---|---|
| fast | `bash .claude/skills/verify-repo/scripts/fast.sh` | lint, fast tests, CRAP and complexity of changed functions (also runs as the Stop hook) | about 1 min (all tests except the nextflow-preview wiring file); `FAST_BUDGET_S` in config.sh sets the target | laptop |
| full | `bash .claude/skills/verify-repo/scripts/harness.sh` | all tests incl. tests/acceptance, extra checks, CRAP ratchet | about 6 min | laptop |
| final | `bash .claude/skills/verify-repo/scripts/harness.sh --mutation --base <ref>` | full + mutation score of changed code | 6 min plus mutation, not yet measured | laptop |
| invariants | `bash .claude/skills/verify-repo/scripts/invariants.sh` | a `bin/` script lost its executable bit, so the Nextflow process cannot run it | under 1 s | laptop |

Fixtures: `tests/python/domainsplit_schema.py` builds the SQLite fixtures in-test. `tests/data/` feeds the cluster-only nf-test.
Feature maps: references/features/*.md – read the one for the area you are touching before changing it.
When a check misses a bug, add or sharpen a script here; don't add a sentence somewhere.
Stop hook too noisy for a moment (e.g. a long discussion with a dirty tree): `touch .claude/.cache/stop-off`; delete the file to re-enable.
