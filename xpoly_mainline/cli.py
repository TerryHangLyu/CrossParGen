"""Compatibility entry point for ``python -m xpoly_mainline.cli``."""

from crosspargen.cli import main


if __name__ == "__main__":
    raise SystemExit(main())
