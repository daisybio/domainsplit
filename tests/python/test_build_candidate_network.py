#!/usr/bin/env python3
"""Pin the rules in bin/build_candidate_network.py that define the ilp_candidates pool.

  * offline (``--mapping-in``): only 3did families, existing DDIs dropped,
    ``n_tested >= --min-n-tested`` kept (boundary inclusive), any observed
    interaction (``n_observed > 0``) excluded;
  * UniProt lookup (mocked): only the requested accessions are kept and the
    ``Link: rel="next"`` page is followed.

Run directly (`python3 tests/python/test_build_candidate_network.py`) or via pytest.
"""

import json
import os
import sqlite3
import subprocess
import sys
import tempfile

import pyarrow as pa
import pyarrow.parquet as pq

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.join(REPO, "bin")
sys.path.insert(0, BIN)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import build_candidate_network as bcn  # noqa: E402
from ddi_db_utils import ensure_domains, insert_ddis  # noqa: E402
from domainsplit_schema import make_db  # noqa: E402


def test_offline_candidate_network():
    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "db.sqlite3")
        make_db(db)
        conn = sqlite3.connect(db)
        ensure_domains(conn, ["PF00001", "PF00002", "PF00003"])
        insert_ddis(conn, [("PF00001", "PF00002"), ("PF00003", "PF00003")], negative=False, source="3did")
        conn.commit()
        conn.close()

        mapping = os.path.join(tmp, "mapping.json")
        with open(mapping, "w") as fh:
            json.dump({
                # PF00009 is not a 3did family
                "uniprot_to_pfams": {"P1": ["PF00001", "PF00009"], "P2": ["PF00002"], "P3": ["PF00003"]},
            }, fh)

        parquet = os.path.join(tmp, "ppi.parquet")
        pq.write_table(pa.table({
            "uniprot_id_bait": ["P1", "P1", "P2", "P2", "P1", "P2"],
            "uniprot_id_prey": ["P2", "P3", "P3", "P2", "P5", "P3"],
            "n_tested": [5, 5, 3, 2, 9, 9],
            "n_observed": [0, 0, 0, 0, 0, 1],
        }), parquet)

        out = os.path.join(tmp, "candidate_network.csv")
        subprocess.run(
            [sys.executable, os.path.join(BIN, "build_candidate_network.py"),
             "--db", db, "--parquet", parquet, "--mapping-in", mapping,
             "--mapping-out", os.path.join(tmp, "out.json"),
             "--network-out", out, "--min-n-tested", "3"],
            check=True, capture_output=True,
        )
        with open(out) as fh:
            # P1-P2: existing 3did DDI; P2-P2: n_tested 2 < 3; P5: unmapped; second P2-P3: observed once
            assert fh.read() == "protein1,protein2\nPF00001,PF00003\nPF00002,PF00003\n"


def test_collect_keeps_only_never_observed_pairs_at_the_n_tested_boundary():
    with tempfile.TemporaryDirectory() as tmp:
        parquet = os.path.join(tmp, "ppi.parquet")
        pq.write_table(pa.table({
            "uniprot_id_bait": ["A", "B", "C", None, "D"],
            "uniprot_id_prey": ["B", "C", "D", "A", "E"],
            "n_tested": [5, 5, 4, 9, 7],
            "n_observed": [0, 1, 0, 0, None],
        }), parquet)
        n_input, proteins, baits, preys = bcn._collect_proteins_and_pairs(parquet, 5)
    assert (n_input, proteins, baits, preys) == (5, {"A", "B"}, ["A"], ["B"])


class FakeResponse:
    def __init__(self, results, next_url=None):
        self._results = results
        self.links = {"next": {"url": next_url}} if next_url else {}

    def raise_for_status(self):
        pass

    def json(self):
        return {"results": self._results}


def entry(acc, pfams=()):
    return {
        "primaryAccession": acc,
        "uniProtKBCrossReferences": [{"database": "Pfam", "id": p} for p in pfams],
    }


def test_paging_and_requested_accessions_only(monkeypatch):
    page1 = [entry("P00001", ["PF00001.5"]), entry("P00009", ["PF00009"])]
    page2 = [entry("P00003", ["PF00003"]), entry("P00004")]
    calls = []

    def fake_get(url, headers=None, params=None, timeout=None):
        calls.append((url, params))
        return FakeResponse(page1, "https://next.page/2") if len(calls) == 1 else FakeResponse(page2)

    monkeypatch.setattr(bcn.requests, "get", fake_get)
    monkeypatch.setattr(bcn.time, "sleep", lambda s: None)

    u2p = bcn.fetch_pfam_mappings({"P00001", "P00003", "P00004"}, batch_size=50)

    assert calls[1] == ("https://next.page/2", None)
    assert "accession:P00001" in calls[0][1]["query"]
    assert "reviewed:true" in calls[0][1]["query"]
    # P00009 was not requested; P00004 has no Pfam xref
    assert u2p == {"P00001": {"PF00001"}, "P00003": {"PF00003"}}


def test_retries_then_gives_up(monkeypatch):
    attempts = []

    def failing_get(url, headers=None, params=None, timeout=None):
        attempts.append(url)
        raise bcn.requests.ConnectionError("down")

    monkeypatch.setattr(bcn.requests, "get", failing_get)
    monkeypatch.setattr(bcn.time, "sleep", lambda s: None)
    try:
        bcn._get_with_retries("https://x", None, "batch 1/1", max_retries=3)
    except SystemExit as exc:
        assert "failed after 3 attempts" in str(exc)
    else:
        raise AssertionError("expected SystemExit")
    assert len(attempts) == 3


if __name__ == "__main__":
    import pytest
    sys.exit(pytest.main([__file__, "-q"]))
