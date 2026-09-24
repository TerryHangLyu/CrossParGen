from __future__ import annotations

import importlib
import os

import crosspargen
import xpoly_mainline


def test_legacy_python_namespace_reports_crosspargen_version() -> None:
    assert xpoly_mainline.__version__ == crosspargen.__version__


def test_legacy_environment_is_promoted_without_overriding_public_name(
    monkeypatch,
) -> None:
    monkeypatch.setenv("XPOLY_GMX", "/legacy/gmx")
    monkeypatch.delenv("CROSSPARGEN_GMX", raising=False)
    importlib.reload(crosspargen)
    assert os.environ["CROSSPARGEN_GMX"] == "/legacy/gmx"

    monkeypatch.setenv("XPOLY_GMX", "/legacy/other-gmx")
    monkeypatch.setenv("CROSSPARGEN_GMX", "/public/gmx")
    importlib.reload(crosspargen)
    assert os.environ["CROSSPARGEN_GMX"] == "/public/gmx"
