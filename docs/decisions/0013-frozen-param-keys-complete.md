# 0013: Complete the frozen parameter keys; old bundles are rejected
Date: 2026-12-22 · Status: accepted · Task: docs/work/review-bugs-misnames

## Context
ADR 0009 requires every param that changes instances, splits or external test membership to be in `frozenParamKeys()`. The review found missing keys: ddi_examples_target and ddi_examples_pool_factor, the PPIDM label params, hippie_min_score and the three split fractions. A frozen run with a changed value passed the launch check and failed only at CHECK_FROZEN_DB, hours later, or passed entirely when membership happened not to change.

## Decision
Add ddi_examples_target, ddi_examples_pool_factor, ppidm_alpha, ppidm_weight_iterations, ppidm_source_weights, ppidm_score_threshold, ppidm_hippie_min_score, ppidm_string_min_score, ppidm_intact_min_miscore, ppidm_biogrid_min_pubs, ppidm_string_taxa, ppidm_tsv, hippie_min_score, split_train_fraction, split_val_fraction and split_test_fraction to `frozenParamKeys()`. A bundle whose manifest lacks one of these keys is rejected like a differing value. A frozen run no longer wires the candidate network, so it needs neither `negative_ppi_parquet` nor UniProt access for it. This refines ADR 0009 and does not supersede it.

## Alternatives considered
- Skip keys a bundle does not record, with a warning – no bundles from before this change exist, so compatibility buys nothing.

## Consequences
Any frozen bundle exported before this change must be re-exported. A future param that affects membership must still be added here.
