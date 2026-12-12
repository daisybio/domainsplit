import pytest

NEXTFLOW_PREVIEW_FILES = {"test_instance_tier_wiring.py"}


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    for item in items:
        if item.path.name not in NEXTFLOW_PREVIEW_FILES:
            item.add_marker(pytest.mark.fast)
