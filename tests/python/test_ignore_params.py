"""validation.ignoreParams must equal ppi-splitting's params minus the ones our schema declares."""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def upstream_params():
    text = (ROOT / "subworkflows/external/ppi-splitting/conf/params.config").read_text()
    return set(re.findall(r"(?m)^\s*(\w+)\s*=(?!=)", text))


def schema_params():
    data = json.loads((ROOT / "nextflow_schema.json").read_text())
    return {key for group in data["$defs"].values() for key in group.get("properties", {})}


def ignored_params():
    text = (ROOT / "nextflow.config").read_text()
    block = re.search(r"ignoreParams\s*=\s*\[([^\]]*)\]", text)
    assert block, "nextflow.config has no validation.ignoreParams list"
    return set(re.findall(r"""['"](\w+)['"]""", re.sub(r"//.*", "", block[1])))


def test_ignore_params_match_upstream_minus_schema():
    upstream = upstream_params()
    assert upstream, "no assignments parsed from ppi-splitting's conf/params.config"
    ignored = ignored_params()
    assert ignored - upstream == set(), "ignored but not an upstream param"
    assert (upstream - schema_params()) - ignored == set(), "upstream param neither in our schema nor ignored"
    assert ignored & schema_params() == set(), "ignored although our schema declares it"
