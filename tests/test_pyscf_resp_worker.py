import numpy as np
import pytest

from crosspargen.pyscf_resp_worker import _fit_hyperbolic_resp


def test_hyperbolic_resp_fit_preserves_total_charge():
    rng = np.random.default_rng(20260906)
    design = rng.uniform(0.02, 0.8, size=(500, 12))
    reference = rng.normal(0.0, 0.2, size=12)
    reference -= (np.sum(reference) - 1.0) / len(reference)
    potential = design @ reference

    charges, audit = _fit_hyperbolic_resp(design, potential, 1.0)

    assert np.sum(charges) == pytest.approx(1.0, abs=1.0e-10)
    assert np.all(np.isfinite(charges))
    assert audit["solver"] in {
        "IRLS_KKT",
        "charge_eliminated_L-BFGS-B",
        "charge_eliminated_trust-exact",
    }
