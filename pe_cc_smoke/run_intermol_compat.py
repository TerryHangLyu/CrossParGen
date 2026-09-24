#!/usr/bin/env python3
"""Run InterMol with a small ParmEd 4 compatibility shim.

The InterMol package installed on this machine imports ``parmed.utils.six``,
which is absent in newer ParmEd releases.  This wrapper provides the one symbol
InterMol needs before dispatching to ``intermol.convert``.
"""
from __future__ import annotations

import runpy
import sys
import types
import collections
import collections.abc


def main() -> None:
    for name in ("Set", "MutableSet", "Mapping", "MutableMapping", "Sequence"):
        if not hasattr(collections, name):
            setattr(collections, name, getattr(collections.abc, name))
    six_module = types.ModuleType("parmed.utils.six")
    six_module.string_types = (str,)
    sys.modules.setdefault("parmed.utils.six", six_module)
    runpy.run_module("intermol.convert", run_name="__main__")


if __name__ == "__main__":
    main()
