"""Import smoke test for the whole package.

Guards against (a) a module that fails to import on a clean checkout and
(b) the conda recipe's ``test.imports`` drifting out of sync with the code:
every importable submodule under ``phageflow`` must import without error.
"""
from __future__ import annotations

import importlib
import pkgutil

import pytest

import phageflow


def _all_submodules() -> list[str]:
    names = ["phageflow"]
    for info in pkgutil.walk_packages(phageflow.__path__, prefix="phageflow."):
        names.append(info.name)
    return names


@pytest.mark.parametrize("module_name", _all_submodules())
def test_submodule_imports(module_name):
    importlib.import_module(module_name)


def test_discovers_expected_packages():
    names = set(_all_submodules())
    # Core packages must always be present (catches a broken checkout).
    for expected in (
        "phageflow.cli",
        "phageflow.modules.runner",
        "phageflow.modules.read_composition",
        "phageflow.rescue.score",
        "phageflow.bench.harness",
        "phageflow.utils.config",
    ):
        assert expected in names, f"{expected} not discovered under phageflow/"
