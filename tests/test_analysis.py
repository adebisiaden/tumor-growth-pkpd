import numpy as np
import pytest

from tgi import population, sensitivity


def test_local_sensitivity_identities():
    """Output depends on k2, V1 and k10 almost only through k2 / (V1 * k10)."""
    s = dict(zip(sensitivity.NAMES, sensitivity.local_sensitivity().T))
    np.testing.assert_allclose(s["V1"], -s["k2"], rtol=0.02)
    np.testing.assert_allclose(s["k10"], -s["k2"], rtol=0.05)


def test_predose_sensitivity_is_analytic():
    """Before dosing w = w0 * exp(lambda0 * t)."""
    s = dict(zip(sensitivity.NAMES, sensitivity.local_time_course(np.array([3.0, 6.0]))))
    np.testing.assert_allclose(s["w0"], 1.0, rtol=1e-3)
    np.testing.assert_allclose(s["lam0"], sensitivity.BASE[2] * np.array([3.0, 6.0]), rtol=1e-3)


def test_sobol_estimator_on_ishigami():
    """Ishigami function: the indices are known exactly."""
    def ishigami(x):
        return (np.sin(x[:, 0]) + 7 * np.sin(x[:, 1]) ** 2
                + 0.1 * x[:, 2] ** 4 * np.sin(x[:, 0]))[None]

    r = sensitivity.sobol_indices(ishigami, [-np.pi] * 3, [np.pi] * 3, n=8192, n_resamples=20)
    np.testing.assert_allclose(r["first"][0], [0.314, 0.442, 0.0], atol=0.02)
    np.testing.assert_allclose(r["total"][0], [0.558, 0.442, 0.244], atol=0.02)


def test_global_sensitivity_is_reproducible():
    a, b = (sensitivity.global_sensitivity(n=64, n_resamples=20) for _ in range(2))
    assert a["total_ci"].shape == (2, 2, len(sensitivity.NAMES))
    for key in a:
        np.testing.assert_array_equal(a[key], b[key])


def test_population_sample():
    X = population.sample(20000, seed=1)
    assert (X > 0).all()
    np.testing.assert_allclose(np.median(X, axis=0), sensitivity.BASE, rtol=0.01)
    assert X[:, 1].std() / X[:, 1].mean() == pytest.approx(0.30, abs=0.01)
    np.testing.assert_array_equal(X, population.sample(20000, seed=1))


def test_equal_total_dose_really_is_equal():
    totals = {sum(d.amount for d in doses) for doses in population.EQUAL_TOTAL.values()}
    assert totals == {660.0}


def test_grouped_sobol_on_ishigami():
    """Grouping inputs 0 and 2 gives 1 - S2 for both closed and total indices."""
    def ishigami(x):
        return (np.sin(x[:, 0]) + 7 * np.sin(x[:, 1]) ** 2
                + 0.1 * x[:, 2] ** 4 * np.sin(x[:, 0]))[None]

    r = sensitivity.sobol_indices(ishigami, [-np.pi] * 3, [np.pi] * 3, n=8192, n_resamples=20,
                                  groups=[[0, 2]])
    np.testing.assert_allclose(r["first"], [[0.558]], atol=0.02)
    np.testing.assert_allclose(r["total"], [[0.558]], atol=0.02)


def test_paired_difference_is_within_subject_and_drops_nan():
    d = population.paired_difference([3.0, 10.0, 5.0, np.nan], [1.0, 10.0, 4.5, 2.0])
    assert d["n"] == 3 and d["median"] == 0.5
    assert d["above"] == pytest.approx(1 / 3)


def test_schedule_ranking_depends_on_target_weight():
    """Guards the README statement: the best schedule changes with the target."""
    delays = population.typical_delays((1, 4), population.EQUAL_TOTAL)
    tid, qd = "tid x 1 day", "qd x 11 days"
    assert delays[1][tid] > delays[1][qd]
    assert delays[4][qd] > delays[4][tid]
