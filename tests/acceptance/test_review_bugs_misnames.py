import csv
import http.client
import json
import os
import re
import sqlite3
import subprocess
import sys
import types
from pathlib import Path
from unittest.mock import Mock

import h5py
import pytest
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "bin"
sys.path.insert(0, str(ROOT / "tests/python"))
sys.path.insert(0, str(BIN))

import test_build_af_metadata as af
import test_compute_ppidm as scores
import test_export_ddi_metadata as metadata
import test_export_domain_embeddings as embeddings
import test_fetch_interpro_metadata as inter
import test_ingest_splits as splits
import test_insert_ppi as ppi
import test_parse_single_domain_ppi as hippie
import test_report_ddi_attrition as attrition
from test_frozen_splits import bundle

KEYS = set("""ddi_examples_target ddi_examples_pool_factor ppidm_alpha ppidm_weight_iterations
ppidm_source_weights ppidm_score_threshold ppidm_hippie_min_score ppidm_string_min_score
ppidm_intact_min_miscore ppidm_biogrid_min_pubs ppidm_string_taxa ppidm_tsv hippie_min_score
split_train_fraction split_val_fraction split_test_fraction""".split())


def properties():
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    return {k: v for group in schema.get("$defs", schema.get("definitions", {})).values()
            for k, v in group.get("properties", {}).items()}


def preview(tmp, *args, status=0):
    tmp.mkdir(exist_ok=True)
    proc = subprocess.run(
        ["nextflow", "run", ROOT, "-profile", "test", "-preview", "-ansi-log", "false",
         "--gurobi_license", ROOT / "README.md", "--outdir", tmp, *args],
        cwd=tmp, env=dict(os.environ, NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true"), text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600)
    assert proc.returncode == status, proc.stdout
    return proc.stdout


def test_A1(tmp_path):
    for key, value in [("drop_homomer_ddi", "true"), ("export_frozen_splits", "false")]:
        preview(tmp_path / key, "--" + key, value)


@pytest.fixture(scope="module")
def config(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("config")
    raw = subprocess.check_output(["nextflow", "config", ROOT, "-profile", "test", "-output", "json"],
                                  cwd=tmp_path, env=dict(os.environ, NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true"), text=True)
    return json.loads(raw[raw.index("{"):])


def test_A2(config):
    types_by_key = properties()
    assert "drop_homomer_ddi" in types_by_key
    block = re.search(r"(?ms)^\s*params\s*\{(.*?)^\}", (ROOT / "main.nf").read_text())
    assert block, "missing params block"
    validation = config.get("validation", {})
    ignored = set()
    for option in ("defaultIgnoreParams", "ignoreParams"):
        values = validation.get(option, [])
        if isinstance(values, (list, str)):
            ignored.update(re.findall(r"\w+", str(values)))
    typed = set(re.findall(r"(?m)^\s*(\w+)\s*:\s*\w+", block[1]))
    required = {k for k, v in types_by_key.items() if any(
        t in ("boolean", "integer", "number") for t in
        (v["type"] if isinstance(v.get("type"), list) else [v.get("type")]))}
    assert not (required - ignored - typed), sorted(required - ignored - typed)


def frozen_keys():
    body = re.search(r"(?ms)^\s*(?:def|List\S*)\s+frozenParamKeys\(\)\s*\{(.*?)^\}",
                     (ROOT / "workflows/domainsplit.nf").read_text())
    assert body, "missing frozenParamKeys()"
    return set(re.findall(r"""['"](\w+)['"]""", re.sub(r"//.*", "", body[1])))


def test_A3():
    assert not KEYS - frozen_keys(), sorted(KEYS - frozen_keys())


@pytest.fixture
def manifest(bundle, config):
    directory, _ = bundle
    path = directory / "bundle_manifest.json"
    data = json.loads(path.read_text())
    for level in ("family", "instance"):
        template = data[level][0]["path"]
        data[level] = []
        for method in ("external_test", "external_test_hrni", "minimal_leakage",
                       "minimal_leakage_hrni", "random", "random_hrni", "random_ilp"):
            labels = ["train", "validation"]
            if not method.startswith("external_test"):
                labels.extend(["test_uniform_1_10", "test_uniform_1_1" if method == "random"
                               else "test_matched_1_1"])
            for split in labels:
                name = f"splits/{level}/{method}/{split}.csv"
                target = directory / name
                if not target.exists():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes((directory / template).read_bytes())
                    data["files"][name] = data["files"][template]
                data[level].append(dict(method=method, split=split, path=name))
    params = config["params"]
    data["params"] = {}
    for key in frozen_keys() | KEYS:
        value = params.get(key)
        data["params"][key] = json.dumps(value) if isinstance(value, (bool, int, float)) else value
    data["params"]["ppidm_tsv"] = None
    path.write_text(json.dumps(data))
    return path, data


def test_A4(tmp_path, manifest):
    path, data = manifest
    args = ["--frozen_splits", path.parent]
    preview(tmp_path / "explicit", *args)
    for key in ("ddi_examples_target", "ppidm_tsv"):
        changed = data["params"].copy()
        if key == "ppidm_tsv":
            del changed[key]
        else:
            changed[key] = str(int(changed[key]) + 1)
        path.write_text(json.dumps(dict(data, params=changed)))
        log = preview(tmp_path / key, *args, status=1)
        assert "exported with different params" in log and key in log, log


def test_A5(tmp_path, manifest):
    path, _ = manifest
    for i, value in enumerate(["", tmp_path / "absent.parquet"]):
        dag = tmp_path / f"{i}.dot"
        preview(tmp_path / str(i), "-with-dag", dag, "--frozen_splits", path.parent,
                f"--negative_ppi_parquet={value}")
        assert "BUILD_CANDIDATE_NETWORK" not in dag.read_text()


def test_A6():
    lines = (ROOT / "modules/local/domain_embeddings/main.nf").read_text().splitlines()
    assert sum("groupTuple(sort: { a, b -> a.name <=> b.name })" in line.split("//")[0]
               for line in lines) == 1


def membership(tmp, mode):
    db = str(tmp / "db")
    ids = splits.seed_db(db)
    a, b = splits.POSITIVES[0]
    row = (ids[a], ids[b], 1, a, b)
    rows = {"bad": [(ids["PF00003"], ids[b], 1, a, b)],
            "empty": [("", ids[b], 1, a, b), (ids[a], ids[b], 1, "", b), row],
            "duplicate": [row, row]}[mode]
    splits.write_instance_csv(tmp / "rows.csv", rows)
    result = splits.run(splits.MEMBERSHIP, db, [f"random:train:{tmp}/rows.csv"],
                        ["--unresolved-out", str(tmp / "report")], check=False)
    return result.returncode, result.stdout + result.stderr


def test_A7(tmp_path):
    code, log = membership(tmp_path, "bad")
    assert code and "Traceback" not in log and ("PF00003" in log or "P333333" in log), log


def test_A8(tmp_path):
    code, log = membership(tmp_path, "empty")
    assert code == 0, log
    with (tmp_path / "report").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [r["reason"] for r in rows] == ["incomplete_row"] * 2
    assert re.search(r"(?:incomplete(?:_row)?|unresolved)\W+2\b", log), log
    assert re.search(r"recorded\W+1\b", log), log


def test_A9(tmp_path):
    inputs = tmp_path / "hippie"
    mapping = tmp_path / "map"
    out = tmp_path / "out"
    mapping.write_text("Entry\tPfam\n" + "".join(f"P{i:05}\tPF{i:05};\n" for i in range(1, 6)))
    inputs.write_text(hippie.CURRENT + "".join(
        f"P00001\tA\t1\tP{i:05}\tB\t{i}\t{s}\tinfo\n"
        for i, s in enumerate(["0.9", "NaN", "inf", "-inf"], 2)))
    p = subprocess.run([sys.executable, BIN / "parse_single_domain_ppi.py", "--hippie", inputs,
                        "--swissprot-pfam", mapping, "--min-score", "0.5", "--out", out,
                        "--versions", tmp_path / "v.yml", "--process-name", "T"],
                       capture_output=True, text=True, check=True)
    assert out.read_text().splitlines()[1:] == ["PF00001\tPF00002\t0\tsingle_domain_ppi"]
    assert re.search(r"unscored\W+3\b", p.stdout + p.stderr), p.stdout + p.stderr


def test_A10(tmp_path):
    files, _ = metadata.run(tmp_path, *metadata.build(tmp_path))
    row, = files["m"]
    assert "af_source" in row and "source" not in row


def test_A11(tmp_path):
    scores.write_inputs(tmp_path)
    out = scores.run(tmp_path, tmp_path / "out")
    alpha = json.loads((out / "ppidm_report.json").read_text())["alpha_low"]
    rows = scores.read_scores(out)
    fields = "K_hi nx_hi ny_hi N_hi C_hi pup_hi K_all nx_all ny_all N_all plow".split()
    power = set()
    different = False
    for s in scores.SOURCES:
        columns = [k for k in rows[0] if k.startswith(s + "_")]
        assert sorted(columns) == sorted(f"{s}_{k}" for k in fields)
        for row in rows:
            values = {k: row[f"{s}_{k}"] for k in fields}
            for suffix in ("hi", "all"):
                k, n, x, y = (int(values[f"{field}_{suffix}"]) for field in ("K", "N", "nx", "ny"))
                if suffix == "hi":
                    hi = n
                    actual = values["pup_hi"]
                    expected = hypergeom.sf(k - 1, n, x, y) if k else None
                else:
                    different |= hi != n
                    powered = bool(x and y and hypergeom.cdf(0, n, x, y) <= alpha)
                    power.add(powered)
                    actual = values["plow"]
                    expected = hypergeom.cdf(k, n, x, y) if powered else None
                if expected is None:
                    assert actual == "NA", (s, values)
                else:
                    assert float(actual) == pytest.approx(expected, rel=1e-5, abs=0)
    assert different and power == {True, False}


def test_A12(tmp_path):
    attrition.run(tmp_path)
    pruned = tmp_path / "pruned_ddis.tsv"
    with pruned.open("a") as stream:
        stream.write("PF00001\tPF00001\t0\t3did\thomomer\n")
    out = tmp_path / "report"
    subprocess.run([sys.executable, attrition.REPORT, "--db", "domainsplit.sqlite3",
                    "--pruned-ddis", pruned, "--split-ddis", "split_ddis.csv",
                    "--external-ddis", "external.tsv", "--conflicts", "source_conflicts.tsv",
                    "--offered-counts", "insert_3did_counts.tsv", "--splitting-source", "3did",
                    "--out", out, "--tier-out", "tier.tsv", "--versions", "v.yml",
                    "--process-name", "T"], cwd=tmp_path, check=True, env=attrition.ENV)
    with pruned.open() as stream:
        dropped = list(csv.DictReader(stream, delimiter="\t"))
    with out.open() as stream:
        rows = {r["source"]: r for r in csv.DictReader(
            (line for line in stream if not line.startswith("#")), delimiter="\t")}
    for source in {s for r in dropped for s in r["source"].split(",")}:
        row = rows[source]
        assert "pruned" not in row
        reasons = [r["reason"] for r in dropped if source in r["source"].split(",")]
        assert int(row["pruned_homomer"]) == reasons.count("homomer")
        assert int(row["pruned_no_instance"]) == len(reasons) - reasons.count("homomer")


def test_A13(tmp_path):
    code, log = membership(tmp_path, "duplicate")
    assert code == 0, log
    with sqlite3.connect(tmp_path / "db") as db:
        count, = db.execute("SELECT COUNT(*) FROM ddi_split_membership").fetchone()
    assert count > 0 and re.search(rf"recorded\W+{count}\b", log), log
    result = ppi.run(tmp_path, [("9606.ENSP00000000001", "9606.ENSP00000000002", "900")])
    log = result.stdout + result.stderr
    assert "inserted" not in log.lower(), log
    assert re.search(r"9606:.*offered\W+1\b", log), log
    assert re.search(r"(?m)^(?!.*9606:).*(?:1 offered|offered\W+1\b)", log), log


def test_A14():
    for script, new, old in [("fetch_afdb_structures", "residues_examined", "placed"),
                             ("balance_structure_coverage", "masked_ddi_split_memberships", "masked_ddis")]:
        text = (BIN / f"{script}.py").read_text()
        assert new in text, new
        assert not re.search(rf"""['"]{old}['"]""", text), old


def test_A15(tmp_path):
    model, directory = af.afdb_model(tmp_path, "P11111_P22222", "AF-1")
    inferred = tmp_path / "jobs"
    af.af3_job(inferred, "Pos_P11111_P22222")
    manifest = tmp_path / "manifest.csv"
    header = "uniprot_id_a,uniprot_id_b,model_entity_id,local_tar_name,path\n"
    forward = f"P11111,P22222,AF-1,t.tar,{directory}\n"
    reverse = f"P22222,P11111,AF-1,t.tar,{directory}\n"
    args = ["--manifest", str(manifest), "--inferred_dir", str(inferred)]
    for records in (reverse, forward * 2):
        manifest.write_text(header + records)
        _, rows, _, _ = af.run(tmp_path, *args)
        assert [(r["source"], r["path"]) for r in rows] == [("downloaded", model)]
    manifest.write_text(header + forward + reverse)
    with pytest.raises(SystemExit) as exc:
        af.run(tmp_path, *args)
    message = str(exc.value)
    assert model in message
    for a, b in [("P11111", "P22222"), ("P22222", "P11111")]:
        assert re.search(a + r"\W*_*" + b, message), message


def test_A16(tmp_path, monkeypatch):
    db, cache = inter.build(tmp_path), tmp_path / "cache"
    api = inter.FakeApi()

    def respond(request, **kwargs):
        status, body = api(request.full_url)
        return inter.FakeResponse(status, json.dumps(body).encode())

    monkeypatch.setattr("urllib.request.urlopen", respond)
    expected, _ = inter.run(tmp_path, db, cache)
    (tmp_path / "out.tsv").unlink()
    offline = Mock(side_effect=AssertionError("network with complete cache"))
    monkeypatch.setattr("urllib.request.urlopen", offline)
    rows, _ = inter.run(tmp_path, db, cache, "111.0")
    offline.assert_not_called()
    assert rows == expected
    api = inter.FakeApi(("112.0",))
    monkeypatch.setattr("urllib.request.urlopen", respond)
    for key in ("PF00001", "PF00003"):
        (cache / "interpro-111.0" / f"{key}.json").unlink()
    with pytest.raises(SystemExit) as exc:
        inter.run(tmp_path, db, cache, "111.0")
    assert all(k in str(exc.value) for k in ("PF00001", "PF00003"))
    assert all(url == inter.fim.API for url in api.calls)


def test_A17(tmp_path, monkeypatch):
    import fetch_afdb_structures as fas

    cached = tmp_path / "broken.pdb"
    cached.write_bytes(b"corrupt")
    calls = []

    def download(accession, *args, **kwargs):
        calls.append(accession)
        if len(calls) == 1:
            return str(cached), "cached"
        assert not cached.exists()
        cached.write_bytes(b"still corrupt")
        return str(cached), "downloaded"

    monkeypatch.setattr(fas, "download", download)
    monkeypatch.setitem(sys.modules, "esm", types.SimpleNamespace(__version__="0"))
    (tmp_path / "d").write_text(">PF00001_P11111_1_5\nAAAAA\n")
    (tmp_path / "u").write_text(">sp|P11111|X\nAAAAA\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["x", "--domain-fasta", "d", "--uniprot-fasta", "u",
                        "--output-h5", "o.h5", "--report", "r.tsv", "--version", "6",
                        "--min-plddt", "70", "--max-mismatch-rate", "0.1", "--cache-dir", ".",
                        "--versions", "v.yml", "--process-name", "P"])
    fas.main()
    assert calls == ["P11111", "P11111"]
    assert "parse_failed" in Path("r.tsv").read_text()


def test_A18(tmp_path, monkeypatch):
    root = tmp_path / "jobs"
    root.mkdir()
    denied = str(root / "unreadable")

    def walk(top, topdown=True, onerror=None, **kwargs):
        if onerror:
            onerror(PermissionError(13, "denied", denied))
        return iter(())

    monkeypatch.setattr(os, "walk", walk)
    with pytest.raises(SystemExit, match=re.escape(denied)):
        af.run(tmp_path, "--inferred_dir", str(root))


def test_A19(tmp_path):
    db = embeddings.build(tmp_path)
    with h5py.File(tmp_path / "chunk1") as first, h5py.File(tmp_path / "chunk2", "a") as second:
        key = next(iter(first))
        first.copy(key, second)
    proc = subprocess.run([sys.executable, embeddings.EXPORT, "--db", db, "--chunk-glob", "chunk*",
                           "--model", "esm3", "--output-h5", "out.h5", "--versions", "v.yml",
                           "--process-name", "TEST"], cwd=tmp_path, env=embeddings.ENV,
                          text=True, capture_output=True)
    log = proc.stdout + proc.stderr
    assert proc.returncode and "Traceback" not in log, log
    assert all(token in log for token in [key, "chunk1", "chunk2"]), log


def test_A20(monkeypatch):
    request = Mock(side_effect=[http.client.IncompleteRead(b"{"),
                                inter.FakeResponse(200, b'{"metadata": 1}')])
    monkeypatch.setattr("urllib.request.urlopen", request)
    monkeypatch.setattr(inter.fim.time, "sleep", lambda seconds: None)
    assert inter.fim.get("https://example.invalid/") == (200, {"metadata": 1})
    assert request.call_count == 2


def comments(path):
    return " ".join(line.strip().lstrip("/*# ") for line in path.read_text().splitlines()
                    if line.strip().startswith(("//", "/*", "*", "#"))).lower()


def test_A21():
    props = properties()
    desc = {k: (v.get("description", "") + " " + v.get("help_text", "")).lower()
            for k, v in props.items()}
    for term in ("af3", "afdb", "complex", "window"):
        assert term in desc["afdb_max_mismatch_rate"], term
    for term in ("uniform", "homomer"):
        assert term in desc["external_test_balance"], term
    for key in ("hippie_min_score", "string_min_score", "ppidm_hippie_min_score", "ppidm_string_min_score"):
        assert re.search(r">(?!=)|strictly (?:above|greater|higher)", desc[key]), key
    modules = list((ROOT / "modules/local").rglob("main.nf"))
    for name, term in [("PARSE_SWISSPROT", "trembl"), ("PRUNE_UNREPRESENTED_DDIS", "homomer"),
                       ("EXPORT_SPLIT_DDIS", "homomer")]:
        docs = [comments(p) for p in modules if re.search(rf"\bprocess\s+{name}\b", p.read_text())]
        assert any(term in doc for doc in docs), name


def test_A22():
    props = properties()
    table = (ROOT / "conf/test.config").read_text()
    for split in ("train", "val", "test"):
        match = re.search(rf"//\s*([\d.]+)\s+\({split}\)", table)
        assert match and float(match[1]) == props[f"split_{split}_fraction"]["default"], split
    config = comments(ROOT / "nextflow.config")
    assert re.search(r"entry.{0,50}pfam", config)
    docs = [config, comments(ROOT / "workflows/domainsplit.nf"), comments(ROOT / "main.nf"),
            (ROOT / "docs/output.md").read_text().lower()]
    docs.extend(comments(p) for p in (ROOT / "modules/local").rglob("main.nf"))
    assert not any("six consumers" in doc for doc in docs)
    assert any(re.search(r"at most [^.]{0,80}shard", doc) for doc in docs)


def test_A23():
    docs = (ROOT / "docs/output.md").read_text()
    old = {
        "export_ddi_metadata": r"instance_id_b['\x22],\s*['\x22]source\b",
        "compute_ppidm": r"\}_(?:K|nx|ny|C|pup)\b",
        "report_ddi_attrition": r"""['"]pruned['"]""",
        "insert_ppi": r"\binserted\s*[:=]",
        "fetch_afdb_structures": r"""['"]placed['"]""",
        "balance_structure_coverage": r"\bmasked_ddis\b",
    }
    for script, pattern in old.items():
        writer = (BIN / f"{script}.py").read_text()
        assert re.search(pattern, writer) is None, script
        assert not re.search(pattern, docs), script
    assert not re.search(r"instance_id_a/b,\s*source\b|[|‘\x60](?:pruned|placed)[|’\x60]", docs)
    assert not re.search(r"(?:\{s\}|<s>)_(?:K|nx|ny|C|pup)\b", docs)


def test_A24(tmp_path):
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                    "-m", "not slow", "tests/python"], cwd=ROOT, env=env, check=True)
    subprocess.run(["bash", ".claude/skills/verify-repo/scripts/fast.sh"], cwd=ROOT,
                   stdin=subprocess.DEVNULL, env=env, check=True)
    preview(tmp_path)


def test_A25(tmp_path):
    af.test_downloaded_conflict_is_fatal(tmp_path)


def test_A26():
    """Set DOMAINSPLIT_A26 to a directory with normal/ and frozen/ trace.txt and run.log."""
    location = os.environ.get("DOMAINSPLIT_A26")
    if not location:
        pytest.skip("requires normal and frozen cluster traces and logs (DOMAINSPLIT_A26)")
    for mode in ("normal", "frozen"):
        folder = Path(location) / mode
        log = (folder / "run.log").read_text()
        assert re.search(r"completed successfully|success\s*[:=]\s*true|\[success\]|workflow complete[d]?\s*.*success", log, re.I), mode
        assert re.search(r"-profile[ =]+(?:[^,\s]+,)*test(?:,|\s|$)", log), mode
        if mode == "normal":
            output = re.search(r"--outdir[ =]+(\S+)", log)
            assert output, "include the launch command in normal/run.log"
            exported = output[1].rstrip("/") + "/frozen_splits"
        else:
            assert re.search(r"--frozen_splits[ =]+" + re.escape(exported) + r"/?(?:\s|$)", log)
        with (folder / "trace.txt").open() as stream:
            tasks = list(csv.DictReader(stream, delimiter="\t"))
        assert tasks, mode
        required = ["EXPORT_FROZEN_SPLITS"] if mode == "normal" else ["VERIFY_FROZEN_SPLITS", "CHECK_FROZEN_DB"]
        for process in required:
            found = [r for r in tasks if process in r["name"]]
            assert found and all(r["status"] in ("COMPLETED", "CACHED") for r in found), process
        if mode == "frozen":
            assert not any("BUILD_CANDIDATE_NETWORK" in r["name"] for r in tasks)
            assert re.search(r"--negative_ppi_parquet=(?:\s|$)", log)
