"""The test profile's Pfam regions must pass ppi-splitting's own CRC64 check against its UniProt fixture."""

import csv
import gzip
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
UPSTREAM_BIN = ROOT / "subworkflows/external/ppi-splitting/bin"
REGIONS = ROOT / "tests/data/pfam/Pfam-A.regions.tsv.gz"
DAT = ROOT / "tests/data/uniprot_universe.dat.gz"
TIERS = ("human_reviewed", "other_reviewed", "human_unreviewed", "other_unreviewed")

sys.path.insert(0, str(ROOT / "tests/bin"))
import universe_tier_fixtures  # noqa: E402


@pytest.fixture(scope="module")
def fetch_domains():
    if not (UPSTREAM_BIN / "fetch_domains.py").exists():
        pytest.skip("ppi-splitting submodule is not checked out")
    sys.path.insert(0, str(UPSTREAM_BIN))
    import fetch_domains

    return fetch_domains


def test_every_region_checksum_matches_its_sequence(fetch_domains, capsys):
    with gzip.open(REGIONS, "rt", encoding="latin-1") as stream:
        families = {row["pfamA_acc"] for row in csv.DictReader(stream, delimiter="\t")}
    with gzip.open(REGIONS, "rt", encoding="latin-1") as stream:
        regions, _ = fetch_domains.read_regions(stream, families)
    candidates, _ = fetch_domains.load_candidates(regions, [str(DAT)], set(TIERS))
    assert candidates
    assert "disagree" not in capsys.readouterr().err


def test_generator_crc64_matches_upstream(fetch_domains):
    for entry in universe_tier_fixtures.EXTRA_ENTRIES:
        sequence = universe_tier_fixtures.sequence_for(entry)
        assert universe_tier_fixtures.crc64(sequence) == fetch_domains.crc64(sequence)
