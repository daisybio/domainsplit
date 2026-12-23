"""Acceptance checks for docs/work/ppi-splitting-2.0.1/SPEC.md."""

import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
UP = "subworkflows/external/ppi-splitting"
IMAGE = "ghcr.io/bionetslab/ppi-splitting-pipeline:2.0.1"
PYTHON = Path.home() / "miniforge3/envs/domainsplit-general/bin/python"
METHODS = {"external_test", "external_test_hrni", "minimal_leakage", "minimal_leakage_hrni",
           "random", "random_hrni", "random_ilp"}
FETCH = {"sequences.fasta", "species.tsv", "instances.tsv", "cooccurrence.tsv", "dropped_families.tsv"}


def run(*args, cwd=ROOT, status=0):
    p = subprocess.run(args, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       env=dict(os.environ, NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true",
                                PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1"))
    if (p.returncode == 0 if status is None else p.returncode != status):
        pytest.fail(f"{args} exited {p.returncode}, expected {status if status is not None else 'nonzero'}\n{p.stdout}")
    return p.stdout.strip()


def preview(tmp, *args, reject=False):
    tmp.mkdir(exist_ok=True)
    return run("nextflow", "run", ROOT, "-profile", "test", "-preview", "--gurobi_license",
               ROOT / "README.md", "--outdir", tmp, "-ansi-log", "false", *args,
               cwd=tmp, status=None if reject else 0)


def grep(pattern, *paths, status=1):
    return run("git", "grep", "-IEn", pattern, "--", *paths, ":!subworkflows/external",
               ":!docs/work", ":!docs/decisions", ":!tests/acceptance/test_ppi_splitting_201.py",
               ":!.env", status=status)


def schema():
    data = json.loads((ROOT / "nextflow_schema.json").read_text())
    return {k: v for group in data.get("$defs", data.get("definitions", {})).values()
            for k, v in group.get("properties", {}).items()}


def test_A1():
    key = f"submodule.{UP}."
    cmd = ["git", "config", "-f", ".gitmodules", "--get"]
    assert run(*cmd, key + "url") == "https://github.com/bionetslab/ppi-splitting-pipeline.git"
    run(*cmd, key + "branch", status=1)
    assert run("git", "-C", UP, "describe", "--tags", "--exact-match") == "2.0.1"
    commit = "205f5362846e17d3512ed734d65c2964142e5249"
    assert run("git", "-C", UP, "rev-parse", "HEAD") == commit
    assert run("git", "ls-tree", "HEAD", UP).split() == ["160000", "commit", commit, UP]


def test_A2():
    refs = grep("ppi-splitting[-a-z]*:|konstantinpelz/ppi-splitting", status=0)
    assert IMAGE in refs, refs
    for line in refs.splitlines():
        rest = re.sub(re.escape(IMAGE) + r"(?![\w.+-])", "", line)
        assert not re.search(r"ppi-splitting[-a-z]*:|konstantinpelz/ppi-splitting", rest), line


def test_A3(tmp_path):
    preview(tmp_path)


def test_A4():
    source = (ROOT / UP / "conf/params.config").read_text()
    keys = set(re.findall(r"(?m)^\s*(\w+)\s*=(?!=)", source))
    block = re.search(r"ignoreParams\s*=\s*\[([^]]*)]", (ROOT / "nextflow.config").read_text())
    assert block and keys, "Expected ignoreParams list and upstream parameter assignments"
    ignored = set(re.findall(r"""['"](\w+)['"]""", re.sub("//.*", "", block[1])))
    assert ignored == keys - schema().keys()


def test_A5(tmp_path):
    grep(r"\b(kahip_seed|interpro_cache|pfam_release)\b")
    flat = run("nextflow", "config", ROOT, "-flat", "-profile", "test", cwd=tmp_path)
    log = preview(tmp_path, "--seed", "7")
    seeds = re.search(r"ppi-splitting seeds:(.*)", log)
    assert seeds, log
    for key in ("split", "sampling", "training", "bias"):
        assert re.search(rf"(?m)^params\.{key}_seed\s*=\s*42\s*$", flat), key
        assert re.search(rf"\b{key}(?:_seed)?\s*[=:]\s*7\b", seeds[1]), seeds[0]


def test_A6(tmp_path):
    for flag in ("robustness_test", "precomputed_split", "bias_only", "split_only", "no_self_pairs"):
        preview(tmp_path / flag, "--" + flag, "false")
        log = preview(tmp_path / flag, "--" + flag, "true", reject=True)
        assert re.search(rf"(?is)\berror\b.*?\b{flag}\b", log), log


def test_A7(tmp_path):
    for drop, expected in (("true", "true"), ("false", "absent")):
        log = preview(tmp_path / drop, "--neg_ilp_lambda_self_loop", "0.37",
                      "--neg_ilp_lambda_jaccard", "0.29", "--drop_homomer_ddi", drop)
        rows = re.findall(r"ppi-splitting row ([^:\s]+):(.*)", log)
        assert len(rows) == len(dict(rows)) == 3, log
        for name, row in rows:
            assert {f"no_self_pairs={expected}", "self_loop=0.37", "jaccard=0.29",
                    "cooccurrence=yes"} <= set(row.split()), (name, row)


def test_A8(tmp_path):
    sys.path.insert(0, str(ROOT / "tests/python"))
    try:
        from test_frozen_splits import master, write
    finally:
        sys.path.pop(0)
    raw = run("nextflow", "config", ROOT, "-profile", "test", "-output", "json", cwd=tmp_path)
    params = json.loads(raw[raw.index("{"):])["params"]
    values = {k: json.dumps(v) if isinstance(v, (bool, int, float)) else v for k, v in params.items()}
    values["ppidm_tsv"] = None
    out = tmp_path / "bundle"
    cli = [sys.executable, ROOT / "bin/frozen_splits.py"]
    args = ["export", "--out", out, "--params", json.dumps(values), "--db", master(tmp_path / "db"),
            "--split_ddis", write(tmp_path / "split_ddis.csv", "a,b\nPF1,PF2\n")]
    for name in FETCH:
        args.extend(["--fetch", write(tmp_path / name, name)])
    for method in METHODS:
        splits = ["train", "validation"]
        if not method.startswith("external_test"):
            splits.extend(["test_uniform_1_10", "test_uniform_1_1" if method == "random" else "test_matched_1_1"])
        for split in splits:
            for level in ("family", "instance"):
                path = write(tmp_path / level / method / f"{split}.csv", "a,b\nPF1,PF2\n")
                args.extend(["--" + level, f"{method}:{split}:{path}"])
    run(*cli, *args, cwd=tmp_path)
    manifest = out / "bundle_manifest.json"
    data = json.loads(manifest.read_text())
    assert data["format"] == 3
    assert set(data["fetch"]) == {p.name for p in (out / "fetch").iterdir()} == FETCH
    run(*cli, "verify", "--bundle", out, cwd=tmp_path)
    preview(tmp_path / "v3", "--frozen_splits", out)
    manifest.write_text(json.dumps(dict(data, format=2)))
    error = run(*cli, "verify", "--bundle", out, cwd=tmp_path, status=None)
    assert "re-export it" in error, error
    log = preview(tmp_path / "v2", "--frozen_splits", out, reject=True)
    assert "re-export it" in log, log
    if exported := os.getenv("DOMAINSPLIT_A8"):
        bundle = Path(exported)
        actual = json.loads((bundle / "bundle_manifest.json").read_text())
        assert actual["format"] == 3
        assert set(actual["fetch"]) == {p.name for p in (bundle / "fetch").iterdir()} == FETCH
        run(*cli, "verify", "--bundle", bundle, cwd=tmp_path)


def test_A9():
    profile = (ROOT / "conf/test.config").read_text()
    for key in ("url_pfam2go", "url_go_obo"):
        match = re.search(rf"""(?m)^\s*{key}\s*=\s*['"]([^'"]+)['"]""", profile)
        assert match, key
        path = (ROOT / match[1].replace("${projectDir}", str(ROOT)).replace("$projectDir", str(ROOT))).resolve()
        assert path.is_relative_to(ROOT / "tests/data") and path.is_file(), path


def test_A10(tmp_path):
    assert schema()["url_go_obo"]["type"] == "string"
    preview(tmp_path)


def resources(path):
    blocks = {}
    for selector, body in re.findall(r"""(?ms)^\s*with(?:Name|Label):\s*['"]?([^'"\s]+)['"]?\s*\{(.*?)^    }""",
                                     path.read_text()):
        name = selector.split(":")[-1]
        blocks[name] = {key: re.sub(r"\s+", "", value) for key, value in re.findall(
            r"(?m)^\s*(cpus|memory|time|disk|maxForks|accelerator)\s*=\s*([^/\n]+)", body)}
    assert blocks, path
    return blocks


def test_A11(tmp_path):
    grep("SUBSET_DOMAIN_DATA|EMPTY_GO_ANNOTATIONS", ":!docs")
    upstream = resources(ROOT / UP / "nextflow.config")
    local = resources(ROOT / "conf/ppi_splitting.config")
    for name, settings in local.items():
        if name not in upstream:
            assert set(re.findall("[A-Z][A-Z_0-9]+", name)) <= upstream.keys() | {
                "GET_LENGTHS", "SUBSET_FETCHED_DATA", "PFAM2GO", "PPI_SPLITTING"
            }, name
            continue
        for key in settings.keys() & upstream[name].keys():
            assert settings[key] == upstream[name][key], (name, key, settings, upstream[name])
    log = preview(tmp_path)
    assert not re.search(r"(?im)no process matching .*?(PPI_SPLITTING|FETCH_DOMAIN_META|SUBSET_FETCHED_DATA|GET_LENGTHS)", log), log


def test_A12():
    grep("domain_split|PelzKo|konstantinpelz/ppi-splitting")
    grep(r"\binterpro_cache\b", "docs", "README.md")
    agents = (ROOT / "AGENTS.md").read_text()
    assert any("ppi-splitting" in p and "0014" in p and re.search("release.*tag", p, re.I)
               for p in agents.split("\n\n")), "Missing release tag guidance and ADR 0014"
    usage = (ROOT / "docs/usage.md").read_text().lower()
    assert any(all(term in p for term in ("cache_dir", "string", "interpro", "pfam"))
               and re.search(r"afdb|alphafold", p) and re.search(r"no longer|except|not |exclude|doesn.t", p)
               for p in usage.split("\n\n")), "Document cache_dir scope and Pfam exclusion"


def test_A13():
    if os.getenv("DOMAINSPLIT_A13") != "1":
        pytest.skip("Set DOMAINSPLIT_A13=1 in a disposable checkout, pre-commit can edit files")
    run(PYTHON, "-m", "pytest", "-q", "-m", "not slow", "tests/python")
    run("bash", ".claude/skills/verify-repo/scripts/fast.sh")
    run("pre-commit", "run", "--all-files")


def population(directory):
    with (directory / "split_ddis.csv").open() as stream:
        rows = csv.reader(stream)
        next(rows)
        pairs = {tuple(sorted((a, b))) for a, b in rows}
    assert pairs, directory
    dropped = set()
    with (directory / "dropped_families.tsv").open() as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        assert "reason" in rows.fieldnames
        for row in rows:
            assert row["reason"] in {"no_eligible_instances", "not_in_pfam"}, row
            dropped.add(row[rows.fieldnames[0]])
    return pairs, dropped


def test_A14():
    """DOMAINSPLIT_A14/{baseline,branch}/ holds nf-test.log, databases/ and both population files.
    branch/ also holds first.log, bias_analysis.html and SAMPLE_NEGATIVES_ILP/.command.sh.
    """
    evidence = os.getenv("DOMAINSPLIT_A14")
    if not evidence:
        pytest.skip("Requires user-submitted nf-test evidence from 05c9ad3 and the migration branch")
    baseline, branch = (Path(evidence) / name for name in ("baseline", "branch"))
    for log in (baseline / "nf-test.log", branch / "first.log", branch / "nf-test.log"):
        assert re.search(r"(?i)SUCCESS\s*\(\s*1 tests?,\s*0 failed", log.read_text()), log
    snap = "tests/default.nf.test.snap"
    assert run("git", "show", "HEAD:" + snap) == (ROOT / snap).read_text().strip()
    for folder in (baseline, branch):
        db = folder / "databases"
        assert {p.name for p in db.iterdir() if p.is_dir()} == METHODS
        assert len(list(db.glob("*/*.sqlite3"))) == 26
    old, old_drops = population(baseline)
    new, new_drops = population(branch)
    for missing, drops in ((old - new, new_drops), (new - old, old_drops)):
        assert not {pair for pair in missing if drops.isdisjoint(pair)}
    html = (branch / "bias_analysis.html").read_text()
    assert re.search(r"domain[ _-]+co[ _-]?occurrence", html, re.I)
    command = (branch / "SAMPLE_NEGATIVES_ILP/.command.sh").read_text()
    assert "--go-annotations" in command
    assert re.search(r"--lambda-jaccard[ =]+1\.0(?:\s|$)", command)
