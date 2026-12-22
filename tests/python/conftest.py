from pathlib import Path

import pytest

NEXTFLOW_PREVIEW_FILES = {"test_instance_tier_wiring.py"}
ACCEPTANCE = Path(__file__).parent.parent / "acceptance"


# This hook sees every collected item. Acceptance tests are written before their fix
# lands, so they stay out of the Stop hook's fast tier.
@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    for item in items:
        if ACCEPTANCE not in item.path.parents and item.path.name not in NEXTFLOW_PREVIEW_FILES:
            item.add_marker(pytest.mark.fast)
