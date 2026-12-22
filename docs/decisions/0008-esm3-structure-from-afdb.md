# 0008: esm3_structure uses AlphaFold DB monomers
Date: 2026-12-12 · Status: accepted · Task: none

## Context
ESM3 structure embeddings need coordinates, and PDB coverage tracks how well studied a protein is, which differs by label.

## Decision
The following text moved here unchanged from CLAUDE.md when the repository switched to a single AGENTS.md.

- **`esm3_structure` is opt-in** (add it to `--embedding_models_domainbench`; a fourth H5). Its coordinates are **AlphaFold DB monomers, not PDB**: UniProt-numbered (no alignment), near-uniform coverage — PDB coverage tracks how well-studied a protein is, which differs by label (the F11 leak) — and no partner conformation. `FETCH_AFDB_STRUCTURES` (CPU, runs only when the model is requested) caches `AF-<acc>-F1-model_v<afdb_version>.pdb.gz` under `cache_dir/afdb-v<N>/`, drops a protein whose model disagrees with this run's UniProt sequence above `afdb_max_mismatch_rate`, NaNs residues below `afdb_min_plddt`, and writes per-accession `(L,37,3)`; the GPU task only reads that H5. AFDB serves only its latest version (v4/v5 files 404), so bumping `afdb_version` is a forced, not an optional, change. ESM3 runs at batch 1, so the structure/SS8/SASA tracks are never padded and `_stack_batch` refuses a batch that carries them.

## Consequences
AGENTS.md keeps a one-line warning for each point. Change a decision above only by writing a new ADR that supersedes this one.
