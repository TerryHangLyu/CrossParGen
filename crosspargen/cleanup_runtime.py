from __future__ import annotations

from pathlib import Path


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
CLEANUP_RUNTIME_DIR = PACKAGE_ROOT / "pe_cc_smoke"

# These files form the production import/command closure used by the dry2d and
# bulk3d cleanup engines. Keep the broader compatibility directory packaged so
# historical audited recovery branches remain reproducible.
REQUIRED_CLEANUP_RUNTIME_FILES = (
    "lammps_soft_relax.py",
    "run_intermol_compat.py",
    "run_post_xlink_geometry_pipeline.py",
    "run_ring_align_intermol_soft_loop.py",
    "run_pushring_intermol_soft_loop.py",
    "bond_length_param_qc.py",
    "angle_param_qc.py",
    "geometry_untangle.py",
    "repair_local_bonded_geometry.py",
    "repair_bonded_images.py",
    "experimental_push_piercing_bonds_outward.py",
    "experimental_push_pierced_rings_outward.py",
    "experimental_separate_guided_piercing.py",
    "experimental_squeeze_guided_bonds.py",
    "experimental_place_ring_anchor_outside.py",
)


def validate_cleanup_runtime() -> dict[str, object]:
    missing = [
        name
        for name in REQUIRED_CLEANUP_RUNTIME_FILES
        if not (CLEANUP_RUNTIME_DIR / name).is_file()
    ]
    return {
        "accepted": not missing,
        "runtime_dir": str(CLEANUP_RUNTIME_DIR),
        "required_file_count": len(REQUIRED_CLEANUP_RUNTIME_FILES),
        "missing": missing,
    }


def require_cleanup_runtime() -> Path:
    audit = validate_cleanup_runtime()
    if not audit["accepted"]:
        raise RuntimeError(
            "CrossParGen cleanup runtime is incomplete; missing bundled files: "
            + ", ".join(str(item) for item in audit["missing"])
        )
    return CLEANUP_RUNTIME_DIR
