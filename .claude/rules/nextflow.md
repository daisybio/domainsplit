---
paths: ["**/*.nf", "conf/**", "nextflow.config"]
---
# Nextflow conventions
- Every new local process gets a `stub:` block. The read-only ppi-splitting submodule has none, so `-stub-run` falls back to real scripts; check wiring with `-preview` (see AGENTS.md).
- Pin container images by digest or exact tag in config, never `latest`.
- Outputs must be deterministic for the same inputs and seed, so `-resume` and reruns converge.
- Resource requests live in conf/, not in process bodies.
