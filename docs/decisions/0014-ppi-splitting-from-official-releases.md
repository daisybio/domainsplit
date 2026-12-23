# 0014: ppi-splitting comes from official bionetslab release tags

Date: 2026-12-23 · Status: accepted · Task: docs/work/ppi-splitting-2.0.1

## Context

The submodule at `subworkflows/external/ppi-splitting` pointed at the fork `PelzKo/ppi-splitting-pipeline`, branch `domain_split`, commit `9fbf4bd`, with the image `docker.io/konstantinpelz/ppi-splitting:1.0.0`. The `domain_split` branch no longer exists on the fork. The DDI work has since been released upstream as `bionetslab/ppi-splitting-pipeline` 2.0.0 and 2.0.1. Each release publishes an image `ghcr.io/bionetslab/ppi-splitting-pipeline:<tag>` that bakes in that release's `bin/`. The fork commit is not an ancestor of 2.0.1, so moving to it is a migration and not a fast-forward.

## Decision

The submodule URL is `https://github.com/bionetslab/ppi-splitting-pipeline.git`, and the submodule is pinned to a release tag, starting with 2.0.1 (commit `205f536`). `.gitmodules` carries no `branch` line. Every container line for ppi-splitting processes names `ghcr.io/bionetslab/ppi-splitting-pipeline:<tag>` with the same tag as the submodule. Neither `latest` nor a branch head is ever used.

The submodule stays read-only. The only permitted operation is `git fetch --tags` followed by checking out a newer release tag, together with the matching image tag. A change needed upstream is described and handed to the user, who makes it in `~/Programming/ppi-splitting-pipeline` and releases it.

This supersedes the "pull `origin/domain_split`" rule and the image name in ADR 0010. The rest of ADR 0010 (restated process config, `includeConfig` of upstream params, package pins) still holds.

## Alternatives considered

- Track the upstream `main` branch – a branch can move between two runs of the same commit here, and the baked-in `bin/` of `latest` would then disagree with the checked-out `.nf` files.
- Keep the fork – the fork's branch is gone and the fork no longer receives the released fixes.

## Consequences

Each bump is a deliberate change with its own diff review, because a release can rename processes and params (2.0.1 did). The run manifest's submodule commit identifies a release unambiguously. Bumping now needs a published release, so a fix cannot be picked up from an unreleased upstream branch.
