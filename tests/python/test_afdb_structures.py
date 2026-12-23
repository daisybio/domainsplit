#!/usr/bin/env python3
"""fetch_afdb_structures.py's placement and mismatch check, on synthetic chains.

AFDB numbers residues by UniProt position, but the model was predicted from an
older sequence version. These pin that a residue lands at its own UniProt
position (a chain whose numbering starts mid-protein is placed there, not at
index 0), that a sequence that has since changed is measured as mismatches,
and that low-pLDDT residues are NaN rather than placed.

Run directly (`python3 tests/python/test_afdb_structures.py`) or via pytest.
"""

import gzip
import os
import sys
import tempfile

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "bin"))

from fetch_afdb_structures import (  # noqa: E402
    accessions_from_instance_fasta,
    backbone_resolved,
    place_on_uniprot,
    uniprot_sequences,
)

UNIPROT = "MKTAYIAKQRQISFVKSHFSRQ"  # L = 22


def chain(first_pos, seq):
    """A chain covering UniProt positions first_pos.. ; atom x-coordinate = position."""
    idx = list(range(first_pos, first_pos + len(seq)))
    atom37 = np.zeros((len(seq), 37, 3), dtype=np.float32)
    atom37[:, :, 0] = np.array(idx)[:, None]
    return idx, seq, atom37, np.full(len(seq), 90.0)


def test_numbering_offset_places_residues_at_their_uniprot_position():
    idx, seq, atom37, plddt = chain(5, UNIPROT[4:15])  # positions 5..15
    coords, placed, rate = place_on_uniprot(idx, seq, atom37, plddt, UNIPROT, 70)
    assert coords.shape == (22, 37, 3) and placed == 11 and rate == 0.0
    resolved = backbone_resolved(coords)
    assert resolved.tolist() == [False] * 4 + [True] * 11 + [False] * 7
    assert coords[4, 1, 0] == 5, "UniProt position 5 is array index 4"


def test_shifted_sequence_is_counted_as_mismatch():
    # The same residues numbered one too far: what a changed N-terminus does.
    idx, seq, atom37, plddt = chain(6, UNIPROT[4:15])
    coords, placed, rate = place_on_uniprot(idx, seq, atom37, plddt, UNIPROT, 70)
    assert rate > 0.5
    # Mismatching residues are not placed even when the protein would pass.
    assert backbone_resolved(coords).sum() == placed - round(rate * placed)


def test_out_of_range_positions_count_as_mismatch():
    idx, seq, atom37, plddt = chain(20, UNIPROT[19:] + "AA")  # runs past L
    _coords, placed, rate = place_on_uniprot(idx, seq, atom37, plddt, UNIPROT, 70)
    assert placed == 5 and rate == 2 / 5


def test_low_plddt_residues_are_nan():
    idx, seq, atom37, plddt = chain(1, UNIPROT)
    plddt[3:6] = 40.0
    coords, _placed, rate = place_on_uniprot(idx, seq, atom37, plddt, UNIPROT, 70)
    assert rate == 0.0
    assert (~backbone_resolved(coords)).nonzero()[0].tolist() == [3, 4, 5]


def test_input_parsers():
    with tempfile.TemporaryDirectory() as tmp:
        dom = os.path.join(tmp, "d.fasta")
        with open(dom, "w") as f:
            f.write(">PF00001_P12345_3_9\nAAA\n>PF00002_P12345_20_30\nCC\n>PF00003_Q9XYZ1_1_5\nG\n")
        assert accessions_from_instance_fasta(dom) == {"P12345", "Q9XYZ1"}
        uni = os.path.join(tmp, "u.fasta.gz")
        with gzip.open(uni, "wt") as f:
            f.write(">sp|P12345|A_HUMAN desc OS=x OX=9606\nMKT\nAYI\n>tr|O00000|B desc\nGG\n")
        assert uniprot_sequences(uni, {"P12345"}) == {"P12345": "MKTAYI"}


def _run_main(monkeypatch, tmp, statuses):
    """main() with downloads stubbed: `statuses` maps accession -> download status."""
    import types
    import fetch_afdb_structures as fas

    dom = os.path.join(tmp, "d.fasta")
    uni = os.path.join(tmp, "u.fasta")
    with open(dom, "w") as f:
        f.writelines(f">PF00001_{a}_1_5\nAAAAA\n" for a in statuses)
    with open(uni, "w") as f:
        f.writelines(f">sp|{a}|X\n{UNIPROT}\n" for a in statuses)
    def download(a, *_a, **_k):  # a list value yields one status per call
        st = statuses[a].pop(0) if isinstance(statuses[a], list) else statuses[a]
        return (os.path.join(tmp, a), st) if st == "cached" else (None, st)

    monkeypatch.setattr(fas, "download", download)
    monkeypatch.setattr(fas, "parse_model", lambda _p: chain(1, UNIPROT))
    monkeypatch.setitem(sys.modules, "esm", types.SimpleNamespace(__version__="0"))
    monkeypatch.setattr(sys, "argv", [
        "x", "--domain-fasta", dom, "--uniprot-fasta", uni, "--output-h5", os.path.join(tmp, "o.h5"),
        "--report", os.path.join(tmp, "r.tsv"), "--version", "6", "--min-plddt", "70",
        "--max-mismatch-rate", "0.1", "--cache-dir", tmp, "--versions", os.path.join(tmp, "v.yml"),
        "--process-name", "P"])
    return fas.main()


def test_non_404_download_failure_fails_the_task(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        assert _run_main(monkeypatch, tmp, {"P1": "cached", "P2": "404"}) == 0
    with tempfile.TemporaryDirectory() as tmp:  # AFDB's bucket answers 403 for absent models
        assert _run_main(monkeypatch, tmp, {"P1": "cached", "P2": "403"}) == 0
    with tempfile.TemporaryDirectory() as tmp:
        assert _run_main(monkeypatch, tmp, {"P1": "cached", "P2": "error:ConnectionError"}) == 1
    with tempfile.TemporaryDirectory() as tmp:  # the all-unusable guard still holds
        assert _run_main(monkeypatch, tmp, {"P1": "404"}) == 1
    with tempfile.TemporaryDirectory() as tmp:  # a 429 from the parallel pass is retried serially
        assert _run_main(monkeypatch, tmp, {"P1": "cached", "P2": ["error:HTTP429", "cached"]}) == 0


def test_corrupt_cached_file_is_downloaded_once_more(monkeypatch, tmp_path):
    import fetch_afdb_structures as fas

    model = tmp_path / "m.pdb.gz"

    def parse(path):
        if open(path).read() != "good":
            raise ValueError("bad file")
        return "MODEL"

    def refetch(content):
        def write():
            assert not model.exists()
            calls.append(1)
            model.write_text(content)
            return str(model), "downloaded"
        return write

    monkeypatch.setattr(fas, "parse_model", parse)
    for content, status, want, n_calls in (
            ("good", "cached", ("MODEL", "downloaded", ""), 1),
            ("bad", "cached", (None, "parse_failed", "ValueError: bad file"), 1),
            ("good", "downloaded", (None, "parse_failed", "ValueError: bad file"), 0)):
        calls = []
        model.write_text("bad")
        assert fas.load_model(str(model), status, refetch(content)) == want
        assert len(calls) == n_calls
    model.write_text("bad")
    assert fas.load_model(str(model), "cached", lambda: (None, "404")) == (None, "404", "404")


def test_broken_esm_install_keeps_the_cache(monkeypatch, tmp_path):
    import pytest
    import fetch_afdb_structures as fas

    model = tmp_path / "m.pdb.gz"
    with gzip.open(model, "wt") as f:
        f.write("ATOM")
    monkeypatch.setitem(sys.modules, "esm", None)
    with pytest.raises(ImportError):
        fas.load_model(str(model), "cached", lambda: pytest.fail("re-downloaded"))
    assert model.exists()


def test_403_is_final_not_retried():
    import types
    import fetch_afdb_structures as fas

    calls = []
    session = types.SimpleNamespace(get=lambda *a, **k: calls.append(1) or types.SimpleNamespace(status_code=403))
    with tempfile.TemporaryDirectory() as tmp:
        assert fas.download("P1", 6, tmp, session) == (None, "403")
    assert len(calls) == 1


if __name__ == "__main__":
    test_numbering_offset_places_residues_at_their_uniprot_position()
    test_shifted_sequence_is_counted_as_mismatch()
    test_out_of_range_positions_count_as_mismatch()
    test_low_plddt_residues_are_nan()
    test_input_parsers()
    print("ok")


def test_429_is_retried_with_retry_after(monkeypatch):
    import types
    import requests
    import fetch_afdb_structures as fas

    sleeps = []
    monkeypatch.setattr(fas.time, "sleep", sleeps.append)

    def resp(code, headers=None):
        r = requests.Response()
        r.status_code, r._content = code, b"ATOM"
        r.headers.update(headers or {})
        return r

    replies = iter([resp(429, {"Retry-After": "120"}), resp(429), resp(200)])
    session = types.SimpleNamespace(get=lambda *a, **k: next(replies))
    with tempfile.TemporaryDirectory() as tmp:
        path, status = fas.download("P1", 6, tmp, session)
        assert status == "downloaded" and os.path.exists(path)
    assert sleeps == [120.0, 20.0]

    session = types.SimpleNamespace(get=lambda *a, **k: resp(429))
    with tempfile.TemporaryDirectory() as tmp:
        assert fas.download("P1", 6, tmp, session, retries=2) == (None, "error:HTTP429")
