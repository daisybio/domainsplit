#!/usr/bin/env python3
"""Checks for bin/ingest_sampled_negatives.py and bin/ingest_split_membership.py.

Covers the three properties the ingest boundary has to hold:

  * a ``label=0`` family pair becomes exactly one ``sampled_negative`` DDI no
    matter how many splits or negative sets produced it;
  * split names are taken verbatim, and an upstream label (``val``, ...) that
    bypassed the workflow's rename is rejected;
  * running before INSERT_EXTERNAL_SOURCES is not a suggestion -- if an external
    source already holds a sampled-negative pair, the insertion order that makes
    the external test set unseen has been broken, and the script must say so
    rather than carry on;
  * a sampled negative that 3did already holds as a POSITIVE is dropped rather
    than republished as a positive of the split that drew it as a negative
    (DATASET_AUDIT.md F3 -- 177 such rows in the 2026-09 run).

Run directly (`python3 tests/python/test_ingest_splits.py`) or via pytest.
"""

import os
import sqlite3
import subprocess
import sys
import tempfile

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.join(REPO, "bin")
sys.path.insert(0, BIN)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import ingest_split_membership  # noqa: E402
from split_io import read_fasta, read_instances_tsv  # noqa: E402

NEGATIVES = os.path.join(BIN, "ingest_sampled_negatives.py")
MEMBERSHIP = os.path.join(BIN, "ingest_split_membership.py")

from ddi_db_utils import ensure_domains, insert_ddis, merge_external_ddis  # noqa: E402
from domainsplit_schema import add_instance, ddi_rows, make_db  # noqa: E402

ENV = dict(os.environ, PYTHONPATH=BIN + os.pathsep + os.environ.get("PYTHONPATH", ""))

# Two 3did positives and, in the splits below, one sampled negative per split.
POSITIVES = [("PF00001", "PF00002"), ("PF00003", "PF00004")]

FAMILY_SPLITS = {
    "train": [("PF00001", "PF00002", 1), ("PF00001", "PF00003", 0)],
    "validation": [("PF00003", "PF00004", 1), ("PF00002", "PF00004", 0)],
}
# The same negative pair reappears in the second negative set; it must not
# produce a second DDI row.
FAMILY_SPLITS_HRNI = {
    "train": [("PF00001", "PF00002", 1), ("PF00001", "PF00003", 0)],
}


def write_family_csv(path, rows):
    with open(path, "w") as fh:
        fh.write("protein1,protein2,label\n")
        for a, b, label in rows:
            fh.write(f"{a},{b},{label}\n")


def write_instance_csv(path, rows):
    with open(path, "w") as fh:
        fh.write("protein1,protein2,label,family1,family2\n")
        for ia, ib, label, fa, fb in rows:
            fh.write(f"{ia},{ib},{label},{fa},{fb}\n")


def seed_db(path):
    """3did positives plus one instance per family, as INGEST_INSTANCES would leave it."""
    make_db(path)
    conn = sqlite3.connect(path)
    conn.execute("PRAGMA foreign_keys=ON")
    ensure_domains(conn, {p for pair in POSITIVES for p in pair})
    insert_ddis(conn, POSITIVES, negative=False, source="3did")
    instances = {}
    for i, pfam in enumerate(["PF00001", "PF00002", "PF00003", "PF00004"], start=1):
        instances[pfam] = add_instance(conn, pfam, f"P{i}{i}{i}{i}{i}{i}", 10, 60)
    conn.commit()
    conn.close()
    return instances


def run(script, db, specs, extra=(), check=True):
    args = [sys.executable, script, "--db", db]
    for spec in specs:
        args += ["--split", spec]
    if script == NEGATIVES and not any(a == "--collisions-out" for a in extra):
        args += ["--collisions-out", db + ".collisions.tsv"]
    args += list(extra)
    args += ["--versions", db + ".versions.yml", "--process-name", "TEST"]
    return subprocess.run(args, check=check, env=ENV, capture_output=True, text=True)


def test_sampled_negatives_dedup_and_membership():
    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "domainsplit.sqlite3")
        instances = seed_db(db)

        specs = []
        for method, splits in (("minimal_leakage", FAMILY_SPLITS),
                               ("minimal_leakage_hrni", FAMILY_SPLITS_HRNI)):
            for split, rows in splits.items():
                path = os.path.join(tmp, f"{method}_{split}.csv")
                write_family_csv(path, rows)
                specs.append(f"{method}:{split}:{path}")
        run(NEGATIVES, db, specs)

        conn = sqlite3.connect(db)
        rows = ddi_rows(conn)
        conn.close()

        # PF00001/PF00003 appeared in two negative sets and is still one row.
        assert rows == {
            ("PF00001", "PF00002"): (0, "3did"),
            ("PF00003", "PF00004"): (0, "3did"),
            ("PF00001", "PF00003"): (1, "sampled_negative"),
            ("PF00002", "PF00004"): (1, "sampled_negative"),
        }, rows

        # Membership, over the same splits at instance level.
        specs = []
        for method, splits in (("minimal_leakage", FAMILY_SPLITS),
                               ("minimal_leakage_hrni", FAMILY_SPLITS_HRNI)):
            for split, fam_rows in splits.items():
                path = os.path.join(tmp, f"{method}_{split}_instances.csv")
                write_instance_csv(path, [
                    (instances[a], instances[b], label, a, b) for a, b, label in fam_rows
                ])
                specs.append(f"{method}:{split}:{path}")
        unresolved = os.path.join(tmp, "unresolved.tsv")
        run(MEMBERSHIP, db, specs, extra=["--unresolved-out", unresolved])

        conn = sqlite3.connect(db)
        seen = conn.execute(
            "SELECT method, split, COUNT(*) FROM ddi_split_membership "
            "GROUP BY method, split ORDER BY method, split"
        ).fetchall()
        conn.close()

        assert seen == [
            ("minimal_leakage", "train", 2),
            ("minimal_leakage", "validation", 2),
            ("minimal_leakage_hrni", "train", 2),
        ], seen

        with open(unresolved) as fh:
            assert len(fh.read().splitlines()) == 1, "expected header only"


def test_upstream_split_label_is_rejected():
    """A raw ppi-splitting label means publishedSplit() was bypassed: fail loudly.

    Stored verbatim it would land under a split name SUBSET_SPLIT_DB never
    selects, and the split database would come out empty.
    """
    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "domainsplit.sqlite3")
        seed_db(db)
        for label in ("val", "test_balanced", "test_realistic"):
            path = os.path.join(tmp, f"{label}.csv")
            write_family_csv(path, [("PF00001", "PF00003", 0)])
            proc = run(NEGATIVES, db, [f"random:{label}:{path}"], check=False)
            assert proc.returncode != 0, label
            assert "publishedSplit()" in proc.stderr, proc.stderr


def test_external_source_before_negatives_is_fatal():
    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "domainsplit.sqlite3")
        seed_db(db)

        # INSERT_EXTERNAL_SOURCES ran too early and claimed a pair the sampler
        # is about to produce.
        conn = sqlite3.connect(db)
        conn.execute("PRAGMA foreign_keys=ON")
        merge_external_ddis(conn, [("PF00001", "PF00003", 0, "PPIDM")])
        conn.commit()
        conn.close()

        path = os.path.join(tmp, "train.csv")
        write_family_csv(path, FAMILY_SPLITS["train"])
        proc = run(NEGATIVES, db, [f"minimal_leakage:train:{path}"], check=False)

        assert proc.returncode != 0, proc.stdout
        assert "already held by an external source" in proc.stderr, proc.stderr


def test_negative_colliding_with_3did_positive_is_dropped():
    """A label=0 row on a pair 3did holds as a positive must not be published.

    Reproduces the measured case exactly: PF08716-PF08716 was sampled as a
    negative of minimal_leakage/test_balanced while 3did holds it as a positive
    self-DDI the ILP had discarded from the split's positives. Before the fix the
    membership row was recorded and the pair appeared in the published split
    database as a POSITIVE; now it is dropped and reported, and the 3did positive
    itself is untouched.
    """
    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "domainsplit.sqlite3")
        make_db(db)
        conn = sqlite3.connect(db)
        conn.execute("PRAGMA foreign_keys=ON")
        ensure_domains(conn, {"PF08716"})
        insert_ddis(conn, [("PF08716", "PF08716")], negative=False, source="3did")
        inst_a = add_instance(conn, "PF08716", "P00001", 10, 60)
        inst_b = add_instance(conn, "PF08716", "P00002", 15, 70)
        conn.commit()
        conn.close()

        fam = os.path.join(tmp, "test_balanced.csv")
        write_family_csv(fam, [("PF08716", "PF08716", 0)])
        collisions = os.path.join(tmp, "collisions.tsv")
        proc = run(NEGATIVES, db, [f"minimal_leakage:test_matched_1_1:{fam}"],
                   extra=["--collisions-out", collisions])
        assert proc.returncode == 0, proc.stderr
        with open(collisions) as fh:
            assert "PF08716\tPF08716\t3did" in fh.read(), "collision not reported"

        inst = os.path.join(tmp, "test_balanced_instances.csv")
        write_instance_csv(inst, [(inst_a, inst_b, 0, "PF08716", "PF08716")])
        unresolved = os.path.join(tmp, "unresolved.tsv")
        run(MEMBERSHIP, db, [f"minimal_leakage:test_matched_1_1:{inst}"],
            extra=["--unresolved-out", unresolved])

        conn = sqlite3.connect(db)
        # dropped, not recorded
        assert conn.execute("SELECT COUNT(*) FROM ddi_split_membership").fetchone()[0] == 0
        # the 3did positive survives untouched -- the sampler erred, not 3did
        assert ddi_rows(conn) == {("PF08716", "PF08716"): (0, "3did")}
        conn.close()
        with open(unresolved) as fh:
            assert "label_mismatch" in fh.read()


def test_membership_rejects_wrong_family_and_reports_incomplete_rows(tmp_path, monkeypatch, capsys):
    db = str(tmp_path / "domainsplit.sqlite3")
    ids = seed_db(db)
    a, b = POSITIVES[0]
    path = tmp_path / "rows.csv"
    report = tmp_path / "report.tsv"
    monkeypatch.setattr(sys, "argv", [
        "x", "--db", db, "--split", f"random:train:{path}", "--unresolved-out", str(report),
        "--versions", str(tmp_path / "v.yml"), "--process-name", "T"])

    write_instance_csv(path, [("", ids[b], 1, a, b), (ids[a], ids[b], 1, a, b),
                              (ids[b], ids[a], 1, b, a),
                              (ids[a], ids[b], 0, a, b), ("x", ids[b], 1, a, b),
                              (ids["PF00001"], ids["PF00003"], 1, "PF00001", "PF00003")])
    ingest_split_membership.main()
    log = capsys.readouterr().out
    assert "incomplete_row = 1" in log and "recorded = 1" in log
    assert [line.split("\t")[-1] for line in report.read_text().splitlines()[1:]] == [
        "incomplete_row", "label_mismatch", "unknown_instance", "no_ddi_row"]

    for other in (ids[b], "x"):   # "x" is unknown, so only the per-instance check can catch it
        write_instance_csv(path, [(ids["PF00003"], other, 1, a, b)])
        with pytest.raises(SystemExit, match="not to a declared family"):
            ingest_split_membership.main()

    # Each instance is in a declared family, but together they are not the declared pair.
    write_instance_csv(path, [(ids[a], ids[a], 1, a, b)])
    with pytest.raises(SystemExit, match="not to the declared pair"):
        ingest_split_membership.main()


def test_tsv_and_fasta_readers(tmp_path):
    tsv = tmp_path / "instances.tsv"
    header = "instance_id family clan protein_id start end taxon_id source_db".split()
    tsv.write_text("\t".join(header) + "\n" + "\t".join(header) + "\n")
    assert [r["family"] for r in read_instances_tsv(tsv)] == ["family"]
    fasta = tmp_path / "s.fasta"
    fasta.write_text(">a desc\nMK\n\nL\n>b\nA\n")
    assert read_fasta(fasta) == {"a": "MKL", "b": "A"}


if __name__ == "__main__":
    test_sampled_negatives_dedup_and_membership()
    test_upstream_split_label_is_rejected()
    test_external_source_before_negatives_is_fatal()
    test_negative_colliding_with_3did_positive_is_dropped()
    print("OK: dedup, upstream-label guard, insertion order, 3did-collision drop")
