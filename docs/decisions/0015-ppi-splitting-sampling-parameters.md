# 0015: How domainsplit drives ppi-splitting 2.0.1's sampling parameters

Date: 2026-12-23 · Status: accepted · Task: docs/work/ppi-splitting-2.0.1

## Context

ppi-splitting 2.0.1 replaced its single `seed` and `kahip_seed` with `split_seed`, `sampling_seed`, `training_seed` and `bias_seed`. It added a `no_self_pairs` option that drops self pairs from positives and the candidate network and, when set, forces the ILP sampler's self-loop weight to 0 itself. It now computes GO annotations per Pfam family (`PFAM2GO`), so the Jaccard bias term has data in DDI mode. It also added run modes (`robustness_test`, `precomputed_split`, `bias_only`) next to the existing `split_only`; domainsplit's ingest expects one seed and its own three dataset rows.

## Decision

- **One seed.** domainsplit's `seed` sets all four upstream seeds. `kahip_seed` is removed. An explicit `split_seed`, `sampling_seed`, `training_seed` or `bias_seed` that differs from `seed` stops the run at launch (added 2026-12-23 after the final-phase review), because a command-line value would otherwise override the derived one without a warning.
- **Jaccard term on.** `metaOf` no longer forces `neg_ilp_lambda_jaccard` to 0. The row takes `params.neg_ilp_lambda_jaccard`, which is upstream's default (1.0) unless given on the command line. It is not a frozen key, because a frozen run does not sample.
- **Homomers through `no_self_pairs`.** With `drop_homomer_ddi`, `metaOf` sets `no_self_pairs: true` on all three rows and no longer overrides `neg_ilp_lambda_self_loop`. Without it, the key is absent from meta, as upstream expects. domainsplit's own homomer drop in `EXPORT_SPLIT_DDIS` and `PRUNE_UNREPRESENTED_DDIS` stays, so `pruned_homomer` in the attrition report and the frozen positive population are unchanged.
- **Upstream run modes are refused.** `robustness_test`, `precomputed_split`, `bias_only`, `split_only` and `no_self_pairs` stay unexposed (in `validation.ignoreParams`), and domainsplit stops at launch with an error naming the flag if any of them is set to true.

This supersedes the `neg_ilp_lambda_self_loop` override in ADR 0007. The rest of ADR 0007 still holds.

## Alternatives considered

- Expose the four upstream seeds – a run would no longer be reproducible from one number, and frozen bundles would need four keys.
- Keep forcing Jaccard to 0 – the reason (no GO data for families) no longer holds in 2.0.1.
- Let upstream's `no_self_pairs` replace domainsplit's own homomer drop – the attrition report and frozen bundle verification read domainsplit's positive population, which would then still contain homomers.

## Consequences

Negatives differ from runs on the fork pin: the sampling seed now namespaces differently, the Jaccard term is active, and the domain fetch changed. Results from before and after this change are not comparable and must not be mixed. A later wish for robustness runs needs its own ADR, because ingest would have to handle several seeds.
