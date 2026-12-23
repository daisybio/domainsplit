# 0012: Inconsistent upstream inputs stop the run
Date: 2026-12-22 · Status: accepted · Task: docs/work/review-bugs-misnames

## Context
Several scripts resolved or skipped inputs that can only be inconsistent because of an upstream bug. build_af_metadata ranked two downloaded models of one pair by mean pLDDT, against ADR 0006. A model file listed twice with opposite accession orders kept whichever came first, although the order decides the chains. ingest_split_membership did not check that a row's instances belong to its families. export_domain_embeddings let a later chunk overwrite an instance id seen in an earlier one. build_af_metadata ignored directory traversal errors while scanning inferred models.

## Decision
These cases stop the run with a message naming the offending rows: competing models of one source for one pair (ADR 0006), opposite accession orders for one model file, split rows with instances outside their declared families, an instance id in two embedding chunks, and traversal errors during the inferred-model scan. Rows that are merely incomplete (an empty instance or family field) are reported as `incomplete_row` in the unresolved report and counted, and the run continues. A cached AFDB file that fails to parse is deleted and downloaded once more before it is reported as `parse_failed`.

## Alternatives considered
- Drop inconsistent rows and report them – it hides the upstream bug, and the published data looks complete.
- Pick a winner by a quality score – no rule says which input is right; ADR 0006 already rejects this for competing models.

## Consequences
A run that used to finish can now stop, for example when the AFDB download lists two models for one pair. The fix is to correct the input, not to relax the check.
