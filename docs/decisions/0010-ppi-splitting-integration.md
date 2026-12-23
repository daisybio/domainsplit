# 0010: ppi-splitting is a read-only submodule with restated config

Date: 2026-12-12 · Status: accepted; source, pin rule and image superseded by 0014, cache_dir amended by 0016 · Task: none

## Context

Splitting and negative sampling are delegated to an external pipeline whose bin/ is baked into its Docker image. The record of what is wired is PLAN_ppi_splitting_integration.md.

## Decision

The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

Splitting and negative sampling are **delegated to `ppi-splitting-pipeline`**, imported as a git submodule at `subworkflows/external/ppi-splitting` and called as the `PPI_SPLITTING` named workflow with three dataset rows (`random`, `minimal_leakage`, `external_test`). The two ILP rows each ask for two negative sets (`ilp` + `ilp_candidates`) and `random` asks for three (`uniform` + both ILP sets → `random`, `random_ilp`, `random_hrni`), so three rows yield **7 method directories / 26 split databases**. `reports/run_manifest.json` (`WRITE_RUN_MANIFEST`) records params, git commits, manual-input SHA-256s, URL headers (a `url_*` given as a local path is staged and SHA-256-hashed instead of HEADed) and per-split positive/negative counts. `PLAN_ppi_splitting_integration.md` is the spec for that integration and the record of what is and is not wired; read it before changing anything in that path.

- **One cache root: `cache_dir`.** ppi-splitting's Pfam/UniProt downloads land under `pfam-<release>/` and the per-organism STRING files under `string/`. `interpro_cache` is ppi-splitting's own name for it and is kept as a legacy alias — `nextflow.config` sets one from the other, `cache_dir` wins.

- **`subworkflows/external/ppi-splitting/` is read-only. The only permitted operation is pulling the current pushed version** (`git fetch` + fast-forward to `origin/domain_split`, leaving the submodule on that branch). No file edits, no local commits, no patches, not even temporary ones. When something in that pipeline needs to change, say what the change is and stop — the user makes it in `~/Programming/ppi-splitting-pipeline`, pushes, and then it is pulled here. A local edit is invisible upstream, is destroyed by the next pull, and its `bin/` is baked into the Docker image, so it produces a silently _wrong_ run rather than a failure. Bumping the pin shows up in this repo as `M subworkflows/external/ppi-splitting`, which looks like a content edit — say explicitly that only the pointer moved, and report the commit id.

- Nextflow reads only the root project's `nextflow.config`, so that pipeline's params come in via `includeConfig` of its `conf/params.config` and everything else it needs (container, per-process resources, the `gurobi` label, publishing) is restated in `conf/ppi_splitting.config`. Its `bin/` is baked into its Docker image, so the image tag and the submodule pin move together.

- **Package pins live only in `docker/env/{general,gpu}.yml`.** The Dockerfiles `micromamba create -f` them (build context `docker/`), and every `modules/local/**/environment.yml` is a symlink to one of them, so conda and container runs share pins. Change a version there, then bump the image tag in every `main.nf` `container` line. GPU ceiling is esm's torch pin, not the driver.

## Consequences

AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
