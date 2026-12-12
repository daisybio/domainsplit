# Sourced by fast.sh, harness.sh and mutation.sh. /discover-checks fills this in.
PYENV="$HOME/miniforge3/envs/domainsplit-general"                                  # dir of the project's Python env, e.g. $HOME/miniforge3/envs/myenv; empty = python on PATH
PY="${PYENV:+$PYENV/bin/}python"          # needs pytest, pytest-cov and radon
FAST_BUDGET_S=60                          # fast.sh warns above this
SOURCE_PATHS="bin"                       # Python code to measure (bin/ scripts, src/ modules), space-separated
LINT_CMD=""                              # e.g. "ruff check bin"
FAST_TEST_CMD="PYTHONNOUSERSITE=1 $PY -m pytest -q -x -m fast"   # only tests marked @pytest.mark.fast; /discover-checks assigns them
FULL_TEST_CMD="PYTHONNOUSERSITE=1 $PY -m pytest -q"
EXTRA_CHECKS=("nextflow run . -profile test -preview --gurobi_license README.md --outdir .claude/.cache/preview -ansi-log false" "bash .claude/skills/verify-repo/scripts/invariants.sh")   # DAG check, runs no process. Add invariant scripts; add "nf-test test" only if it is cheap and needs no GPU, licence or big download
CRAP_MAX=30
CC_MAX=10
MUTATION_MIN=0.70
