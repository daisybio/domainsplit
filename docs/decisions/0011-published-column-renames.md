# 0011: Rename published columns that name something else

Date: 2026-12-22 · Status: accepted · Task: docs/work/review-bugs-misnames

## Context

The 2026-12-22 review found published columns whose names say something other than their content. In `ddi_metadata.csv`, `source` holds the AlphaFold structure origin, while everywhere else `source` means the DDI provenance token. In `ppidm_scores.tsv.gz`, `{s}_K`, `{s}_nx`, `{s}_ny`, `{s}_C` and `{s}_pup` come from high-confidence rows, while `{s}_plow` comes from all rows, and the all-row counts behind it are not written. In `ddi_source_attrition.tsv`, `pruned` is documented as the effect of `instance_tier` but also counts dropped homomers. Smaller cases are the AFDB fetch report's `placed` and the balance summary's `masked_ddis`.

## Decision

Rename the columns without aliases: `source` becomes `af_source`, in `ddi_metadata.csv` and (added 2026-12-23) in `ddi_metadata_coverage.tsv`, which holds the same AlphaFold origin; the high-confidence PPIDM columns get the suffix `_hi`, the new columns `{s}_N_hi`, `{s}_K_all`, `{s}_nx_all`, `{s}_ny_all` and `{s}_N_all` are added, and `{s}_plow` keeps its name; `pruned` is split into `pruned_no_instance` and `pruned_homomer`; `placed` becomes `residues_examined`; `masked_ddis` becomes `masked_ddi_split_memberships`. Params and processes whose behaviour is deliberate and documented (`PARSE_SWISSPROT` and `swissprot_*` reading TrEMBL, homomer drops in PRUNE_UNREPRESENTED_DDIS, EXPORT_SPLIT_DDIS and `--balance uniform`, the strict `>` of `*_min_score`) keep their names and get clearer help text.

## Alternatives considered

- Keep the names and only document them – readers filtering on `source` or recomputing p-values would still be misled.
- Write both old and new columns for a transition – no consumer besides domainbenchmark exists, and the user changes it in step.
- Rename the params and processes as well – this breaks existing run commands and params files for no change in output.

## Consequences

domainbenchmark must read the new column names; the user has a prompt for that repository. Outputs from older runs keep the old names, so a reader must not mix them silently.
