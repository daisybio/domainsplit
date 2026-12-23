# 0016: ppi-splitting 2.0.1 inputs, caching and frozen bundle format 3

Date: 2026-12-23 · Status: accepted · Task: docs/work/ppi-splitting-2.0.1

## Context

In ppi-splitting 2.0.1, `FETCH_DOMAIN_META` no longer takes a cache directory or a Pfam release pin, and no longer writes `go_annotations.tsv`; it writes `cooccurrence.tsv` instead. GO annotations come from a new `PFAM2GO` process, which reads `params.pfam2go` and `params.go_obo` or downloads them. `SUBSET_DOMAIN_DATA` and `EMPTY_GO_ANNOTATIONS` are gone; `SUBSET_FETCHED_DATA` takes their place. The params `interpro_cache` and `pfam_release` are gone. The frozen split bundle (format 2) stores `go_annotations.tsv` from the fetch. The user has no frozen bundles that must stay usable.

## Decision

- **GO inputs.** Upstream `pfam2go` is set from domainsplit's existing `url_pfam2go`. A new param `url_go_obo` (URL or local path) sets upstream `go_obo`. The test profile points both at fixtures, so it runs offline.
- **Co-occurrence.** The fetch's `cooccurrence.tsv` is passed as the `cooccurrence` file of all three dataset rows, so the bias report gets its `domain_cooccurrence` attribute.
- **Cache scope.** `cache_dir` no longer covers ppi-splitting's Pfam downloads; it keeps covering STRING, AFDB and InterPro. The `interpro_cache` alias, `pfam_release` and the `tests/data/pfam/interpro_cache/` fixture are removed. A run without a local `pfam_clans` downloads the clan table again; `pfam_regions` and the UniProt flat files are unaffected.
- **Frozen bundle format 3.** The bundle stores the fetch's `sequences.fasta`, `species.tsv`, `instances.tsv`, `cooccurrence.tsv` and `dropped_families.tsv`, and no `go_annotations.tsv`. Format 2 bundles are rejected with the existing "re-export it" error.

This amends the `cache_dir` point of ADR 0010.

## Alternatives considered

- Keep reading format 2 bundles – there are none to keep, and a second reader path would be untested code.
- Ask upstream to restore its cache – only the small clan table is re-downloaded; the 4.7 GB regions file is already passed as a local or URL input.

## Consequences

A frozen run skips `PPI_SPLITTING`, so `PFAM2GO` does not run there and the bundle needs no GO file. A first run on a new machine needs network for `Pfam-A.clans.tsv.gz`, `pfam2go` and `go-basic.obo` unless local paths are given.
