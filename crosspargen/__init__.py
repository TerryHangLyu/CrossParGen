"""CrossParGen crosslinked-polymer parameterization and model workflows."""

import os

__all__ = ["__version__"]

__version__ = "0.3.0.dev0"

def _promote_legacy_environment() -> None:
    """Map pre-release XPOLY_* settings without overriding public names."""

    for legacy_name, legacy_value in tuple(os.environ.items()):
        if legacy_name.startswith("XPOLY_"):
            os.environ.setdefault(
                "CROSSPARGEN_" + legacy_name.removeprefix("XPOLY_"),
                legacy_value,
            )


_promote_legacy_environment()
del _promote_legacy_environment
