from __future__ import annotations

import numpy as np

from crosspargen.effective_periodic_torsion_fit import (
    _add_coefficients,
    _angle_class_from_audit,
    _fit_linear_periodic_correction,
    _fit_independent_periodic_corrections,
    _periodic_terms,
    _select_best_iteration,
    _three_fold_cross_validation,
)
from crosspargen.gromacs_qm_torsion_fit import angle_class_from_audit


def test_angle_class_is_read_from_fit_audit() -> None:
    assert _angle_class_from_audit({"expected_class_tuple": "CO CT XPYN"}) == (
        "CO",
        "CT",
        "XPYN",
    )
    assert angle_class_from_audit({"expected_class_tuple": ["CO", "CT", "XPYN"]}) == (
        "CO",
        "CT",
        "XPYN",
    )


def _frames(angles: np.ndarray) -> list[tuple[list[str], np.ndarray]]:
    values = []
    for angle in angles:
        phi = np.radians(angle)
        coordinates = np.asarray(
            [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, np.cos(phi), np.sin(phi)]]
        )
        values.append((["C"] * 4, coordinates))
    return values


def test_periodic_fit_recovers_phased_harmonics() -> None:
    angles = np.arange(0.0, 360.0, 30.0)
    radians = np.radians(angles)
    target = 3.0 * np.cos(radians) - 2.0 * np.sin(radians) + 1.5 * np.cos(2.0 * radians)
    coefficients, audit = _fit_linear_periodic_correction(
        qm_profiles=[target],
        base_profiles=[np.zeros_like(target)],
        frames_by_scan=[_frames(angles)],
        reference_quartets=[(0, 1, 2, 3)],
        harmonics=2,
        ridge=0.0,
    )
    assert audit["metrics"]["r_squared"] > 0.999999
    assert np.allclose(coefficients[0, 0], (3.0, -2.0), atol=1.0e-10)
    assert np.allclose(coefficients[0, 1], (1.5, 0.0), atol=1.0e-10)


def test_periodic_coefficients_convert_to_gromacs_phase_terms() -> None:
    coefficients = np.asarray([[[3.0, 4.0], [-2.0, 0.0]]])
    terms = _periodic_terms(coefficients, [(0, 1, 2, 3)])[(0, 1, 2, 3)]
    assert np.isclose(terms[0][0], np.degrees(np.arctan2(4.0, 3.0)))
    assert terms[0][1:] == (5.0, 1)
    assert terms[1] == (180.0, 2.0, 2)


def test_periodic_correction_damping() -> None:
    current = np.ones((2, 3, 2))
    correction = np.full((2, 3, 2), 2.0)
    assert np.allclose(_add_coefficients(current, correction, damping=0.25), 1.5)


def test_cross_validation_scores_the_full_qm_profile() -> None:
    angles = np.arange(0.0, 360.0, 30.0)
    radians = np.radians(angles)
    base = 10.0 * (1.0 + np.cos(radians))
    qm = base + 0.5 * np.sin(2.0 * radians)
    audit = _three_fold_cross_validation(
        qm_profiles=[qm],
        base_profiles=[base],
        frames_by_scan=[_frames(angles)],
        reference_quartets=[(0, 1, 2, 3)],
        harmonics=2,
        ridge=0.1,
    )
    assert audit["metric_target"].startswith("full_qm_profile")
    assert audit["per_scan"][0]["r_squared"] > 0.99


def test_independent_fit_does_not_cross_couple_central_bonds() -> None:
    angles = np.arange(0.0, 360.0, 30.0)
    radians = np.radians(angles)
    coefficients, audit = _fit_independent_periodic_corrections(
        qm_profiles=[np.cos(radians), 2.0 * np.sin(radians)],
        base_profiles=[np.zeros(12), np.zeros(12)],
        frames_by_scan=[_frames(angles), _frames(angles)],
        reference_quartets=[(0, 1, 2, 3), (0, 1, 2, 3)],
        harmonics=1,
        ridges=[0.0, 0.0],
    )
    assert coefficients.shape == (2, 1, 2)
    assert np.allclose(coefficients[0, 0], (1.0, 0.0), atol=1.0e-10)
    assert np.allclose(coefficients[1, 0], (0.0, 2.0), atol=1.0e-10)
    assert audit["model"] == "independent_periodic_model_per_central_bond"


def test_iteration_selection_prefers_an_earlier_hard_gate_pass() -> None:
    def metrics(r_squared: float, rmse: float, residual: float):
        return [
            {
                "r_squared": r_squared,
                "rmse_kj_mol": rmse,
                "max_abs_residual_kj_mol": residual,
            }
        ]

    selected = _select_best_iteration(
        [
            {"iteration": 10, "profile_metrics": metrics(0.88, 1.0, 2.0)},
            {"iteration": 11, "profile_metrics": metrics(0.93, 1.2, 2.2)},
            {"iteration": 12, "profile_metrics": metrics(0.89, 0.8, 1.5)},
        ]
    )
    assert selected["iteration"] == 11
