"""Bundled compatibility runtime for CrossParGen geometry cleanup.

The modules in this package preserve the validated cleanup implementation that
predates the public CrossParGen package. New application code should enter the
workflow through :mod:`crosspargen.make_dry_cleanup` or
:mod:`crosspargen.pe_aromatic_cleanup`, not import these modules directly.
"""
