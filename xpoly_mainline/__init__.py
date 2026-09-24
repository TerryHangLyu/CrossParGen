"""Compatibility namespace for the former xpoly package name.

New code should import :mod:`crosspargen`.
"""

from pathlib import Path

import crosspargen as _crosspargen

__version__ = _crosspargen.__version__
__all__ = ["__version__"]

# Preserve imports such as ``xpoly_mainline.target_system`` while downstream
# workflows migrate to ``crosspargen.target_system``.
__path__ = [str(Path(__file__).parent), *list(_crosspargen.__path__)]
