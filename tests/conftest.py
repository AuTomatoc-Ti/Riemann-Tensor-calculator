"""Test-tier markers kept local to the test tree."""
import pytest


def pytest_configure(config):
    for marker in ("unit: analytic and invariant checks", "regression: frozen notebook baseline comparisons", "integration: subprocess CLI and executed notebook checks"):
        config.addinivalue_line("markers", marker)


def pytest_collection_modifyitems(items):
    for item in items:
        parts = item.path.parts
        for tier in ("unit", "regression", "integration"):
            if tier in parts:
                item.add_marker(getattr(pytest.mark, tier))
                break
