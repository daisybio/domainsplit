# daisybio/domainsplit

Nextflow DSL2 pipeline that builds the domain-domain interaction SQLite database and its split databases and embeddings. Not an nf-core pipeline (`is_nfcore: false`).

## Commands

- Unit tests (about 6 min): `PYTHONNOUSERSITE=1 $HOME/miniforge3/envs/domainsplit-general/bin/python -m pytest -q -m 'not slow' tests/python`. That env needs `pip install pytest pytest-cov radon` on top of `docker/env/general.yml`; base python has a broken `~/.local` scipy.
- DAG wiring check (the only `nextflow run` allowed locally): `NXF_OFFLINE=1 nextflow run . -profile test -preview --gurobi_license README.md --outdir <any dir> -ansi-log false`. The license path can be any existing file.
- Lint and format: `pre-commit run --all-files` (run `pre-commit install` once after cloning).
- Fast checks: `bash .claude/skills/verify-repo/scripts/fast.sh`; full harness: `bash .claude/skills/verify-repo/scripts/harness.sh`.
- Real runs: `nextflow run . -profile <profile>,docker` on the cluster only. Never run one locally; print the command for the user and say which files to send back.
- `nf-test test` is a real run over the fixtures, not a stub: it needs a GPU, `HF_TOKEN`, a Gurobi license and downloads 6.3 GB of Pfam. Run it on the cluster only (`nf-test test tests/default.nf.test --profile test,docker,gpu`); locally it stops at the missing `gurobi.lic`. `nf-core pipelines lint` crashes on Nextflow 26 with nf-core-tools 4.0.2; to run it locally disable `files_unchanged` and `container_configs`.

## Where it runs

- Laptop: code, unit tests, `-preview`. Cluster: real data, GPUs, Slurm. The user submits jobs; agents prepare scripts and read `sacct` and logs.
- Never run heavy work on a login node. Data in `sensitive_*` folders never leaves the cluster. Never read `.env`.

## Gotchas

Reasons are in `docs/decisions/`; do not "fix" these without reading the ADR.

- Pass pipeline parameters by CLI flag or `-params-file` only, never in `-c` configs.
- There is no stub variant of the pipeline test: `-stub` silently runs the real script when a process has no `stub:` block. `main.nf`'s `output {}` is `enabled !workflow.preview`, or the preview never exits. `conf/test_full.config` is an unmodified template.
- An empty off-switch is `--x=`, never `--x ''` (Nextflow 26 reads it as `"true"`). A boolean param needs `params.flag.toString().toBoolean()`, because `--flag false` arrives as the truthy String `"false"`.
- Everything between processes is a value channel carrying one SQLite path. `DOMAINSPLIT` ignores the `samplesheet` channel; input comes from `params.url_*`. Do not reshape these into meta tuples.
- `negative_ppi_parquet` is the one manual input. A `url_*` param takes a URL or a local path, except `url_negatome`, which takes URLs only.
- `PPIDM_Gold` / `INVERSE_PPIDM_Gold` semantics (cross-protein `K`, the published-code Gold rule, all-species accession→Pfam map) are deliberate: ADR 0002.
- `instance_tier` and its derived params (`uniprot_dat_urls`, `swissprot_taxon_ids`, `instance_tiers`) are computed in `nextflow.config`; `human_only` and `any` are rejected on purpose: ADR 0003.
- Domain instances come from `Pfam-A.regions.tsv.gz`, never `Pfam-A.fasta`. Swiss-Prot must be listed first in `--dat`. The accession→Pfam map is reviewed entries only: ADR 0004.
- STRING is fetched per organism, never as the 138 GB monolith. `score` is `REAL` and `float()`-parsed on insert: ADR 0005.
- Structure steps are order-sensitive. Do not move `BUILD_AF3_QUEUE` after the coverage guard, `EXPORT_DDI_METADATA` before it, or make `BUILD_AF_METADATA` uncached. Do not hand-merge the AF CSV: ADR 0006.
- Nothing published keys on `domain.id`; key on `pfam_id`. `drop_homomer_ddi` also sets upstream `no_self_pairs` on every ppi-splitting row, which zeroes the ILP self-loop weight: ADR 0007 and ADR 0015.
- `esm3_structure` is opt-in and uses AlphaFold DB, not PDB: ADR 0008. `HF_TOKEN` (via `.env` or `nextflow secrets`) is required for ESM3/ESMC.
- A param that changes instances, splits or external test membership must be added to `frozenParamKeys()`: ADR 0009.
- `subworkflows/external/ppi-splitting/` is read-only. It is pinned to an official bionetslab release tag (2.0.1 now). The only allowed operation is `git fetch --tags` plus checking out a newer release tag: ADR 0014. Describe any needed change and stop; the user makes it in `~/Programming/ppi-splitting-pipeline`. After a bump, state that only the pointer moved and give the commit id. The `ghcr.io/bionetslab/ppi-splitting-pipeline` image tag and the pinned release tag move together. Its params and `cache_dir` handling: ADR 0010 and ADR 0016.
- Package pins live only in `docker/env/{general,gpu}.yml`; bump the image tag in every `main.nf` `container` line afterwards. Changing `bin/` needs no domainsplit image bump.
- `bin/` must stay executable (`bin/mysql2sqlite`). nf-core modules are never hand-edited; use `ext.args` in `conf/modules.config`. An `EXPORT_*`/`GENERATE_*` process without a `withName` publish rule lands in a directory named after the process.
- Local subworkflows are referenced relative to `workflows/domainsplit.nf`, not the project root.

## Work and decisions

- Task files: `docs/work/<task>/`. Decisions: `docs/decisions/` (ADRs).
- Workflow rules come from `~/.claude/rules` (Claude Code) and `~/.codex/AGENTS.md` (Codex).

## Claude Code

- The Stop hook runs `fast.sh`. Skills: `/cluster-run` prepares a cluster run, `/verify-repo` documents the checks.
- Use the code-review-graph MCP tools for questions about relationships: `semantic_search_nodes`/`query_graph` to explore, `get_impact_radius` for blast radius, `detect_changes` + `get_review_context` for review, `refactor_tool` for renames and dead code. Use Grep for literal text such as strings, log messages and config keys, which the graph does not index.
- Checklist board: the user's to-do list is the artifact https://claude.ai/artifact/PiCp7K8rUN1WmiS6vcDMWm (db collection `tasks`, use the `ArtifactData` tool).
  - A comment starting `[board row <id>: <title>]` comes from the row's "Send to Claude" box. Answer in the thread and append `{from: "Claude", at: <ISO time>, text}` to the row's `thread` map under a new timestamp key.
  - Put results in `detail`; `note` is the user's. Create a row (status `doing`, `who` "Claude") before starting any named task.
  - When finished set status `test`, `who` "Me", and say in `detail` what was done and how it was verified. Only the user sets `done`. Writes need `if_version`; use `batch` for several rows. Never delete rows.
