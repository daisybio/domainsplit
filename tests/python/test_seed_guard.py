"""ADR 0015: an explicit upstream seed that differs from --seed stops the run at launch."""

import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SEEDS = ["split_seed", "sampling_seed", "training_seed", "bias_seed"]

pytestmark = pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow is not installed")


def preview(tmp_path, *args):
    return subprocess.run(
        ["nextflow", "run", REPO, "-profile", "test", "-preview", "-ansi-log", "false",
         "--outdir", str(tmp_path), "--gurobi_license", os.path.join(REPO, "nextflow.config"), *args],
        cwd=REPO, env=dict(os.environ, NXF_OFFLINE="1"), capture_output=True, text=True, timeout=600,
    )


def test_every_overridden_upstream_seed_is_refused(tmp_path):
    args = [arg for i, key in enumerate(SEEDS) for arg in (f"--{key}", str(100 + i))]
    proc = preview(tmp_path, "--seed", "7", *args)
    out = proc.stdout + proc.stderr
    assert proc.returncode != 0, out
    assert "differ from --seed" in out, out
    for key in SEEDS:
        assert f"--{key}" in out.split("differ from --seed")[0], out


def test_upstream_seed_equal_to_seed_is_accepted(tmp_path):
    proc = preview(tmp_path, "--seed", "7", "--sampling_seed", "7")
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "sampling=7" in out, out
