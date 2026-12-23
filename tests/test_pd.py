import numpy as np
import pytest

from tgi.parameters import PD, PD_PARAMS, PK_PARAMS, REGIMENS, Dose, repeated
from tgi.pd import (simulate, steady_state_weight, tei_analytic, threshold_concentration,
                    time_to_weight, transit_pdf, tumor_weight)
from tgi.pk import auc_inf

PD_A, PK_A = PD_PARAMS["drug_a_all"], PK_PARAMS["drug_a"]


def piecewise_control(t, p):
    """Exact solution of the switching model, Eqs. B and C."""
    w_th = p.lam1 / p.lam0
    t_th = np.log(w_th / p.w0) / p.lam0
    return np.where(t < t_th, p.w0 * np.exp(p.lam0 * t), w_th + p.lam1 * (t - t_th))


def test_control_follows_eq_b_away_from_the_switch():
    t = np.array([2.0, 5.0, 30.0, 40.0])
    np.testing.assert_allclose(tumor_weight(t, PD_A)[0], piecewise_control(t, PD_A), rtol=2e-3)


def test_zero_potency_and_predose_equal_control():
    t = np.linspace(0, 30, 61)
    control = tumor_weight(t, PD_A)[0]
    no_effect = PD(PD_A.k1, 0.0, PD_A.lam0, PD_A.lam1, PD_A.w0)
    treated = tumor_weight(t, no_effect, PK_A, REGIMENS["drug_a_qd11"])[0]
    np.testing.assert_allclose(treated, control, rtol=1e-6)
    treated = tumor_weight(t, PD_A, PK_A, REGIMENS["drug_a_qd11"])[0]
    np.testing.assert_allclose(treated[t <= 9], control[t <= 9], rtol=1e-6)


def test_states_non_negative_and_treatment_never_adds_weight():
    t = np.linspace(0, 40, 401)
    x = simulate(t, PD_A, PK_A, REGIMENS["drug_a_qd11"])
    assert x.min() > -1e-9
    assert np.all(x.sum(axis=0)[0] <= tumor_weight(t, PD_A)[0] + 1e-8)


def test_batch_equals_individual_runs():
    t = np.linspace(0, 30, 31)
    other = PD_PARAMS["drug_a_qd"]
    batch = PD(*(np.array(v) for v in zip(vars(PD_A).values(), vars(other).values())))
    w = tumor_weight(t, batch, PK_A, REGIMENS["drug_a_bid4"])
    for i, p in enumerate((PD_A, other)):
        np.testing.assert_allclose(w[i], tumor_weight(t, p, PK_A, REGIMENS["drug_a_bid4"])[0], rtol=1e-5)


def constant_exposure(ratio, t):
    """Weight under a constant concentration ratio * C_T (long infusion)."""
    css = ratio * threshold_concentration(PD_A)
    k10 = 24 * PK_A.k10
    dose = Dose(0.0, css * PK_A.V1 * k10 / 1000 * t[-1], t[-1])
    start = PD(PD_A.k1, PD_A.k2, PD_A.lam0, PD_A.lam1, 1.0)
    return tumor_weight(t, start, PK_A, (dose,))[0], css


def test_below_threshold_reaches_predicted_steady_state():
    w, css = constant_exposure(0.25, np.array([0.0, 300.0, 400.0]))
    assert w[-1] == pytest.approx(w[-2], rel=1e-3)
    assert w[-1] == pytest.approx(steady_state_weight(PD_A, css), rel=0.01)


def test_above_threshold_eradicates():
    w, _ = constant_exposure(1.5, np.array([0.0, 100.0]))
    assert w[-1] < 1e-3


def test_eq_f_and_schedule_independence_under_exponential_growth():
    """With lambda1 huge there is no linear phase: TEI = k2*AUC/lambda0 for any schedule.

    Eq. F is asymptotic, so the target is large enough that damaged cells not
    yet dead are a negligible part of the weight.
    """
    p = PD(PD_A.k1, PD_A.k2, PD_A.lam0, 1e9, PD_A.w0)
    t = np.arange(0, 60.01, 0.01)
    control = time_to_weight(t, tumor_weight(t, p), 2000.0)[0]
    for doses in (repeated(9, 220, 2 / 24, 3), repeated(9, 60, 1.0, 11)):
        tei = time_to_weight(t, tumor_weight(t, p, PK_A, doses), 2000.0)[0] - control
        assert tei == pytest.approx(tei_analytic(p, auc_inf(PK_A, doses)), rel=0.01)


def test_transit_density_integrates_to_one_with_mean_n_over_k1():
    t = np.linspace(0, 200, 200001)
    f = transit_pdf(t, 0.5, 3)
    assert np.trapezoid(f, t) == pytest.approx(1, rel=1e-6)
    assert np.trapezoid(t * f, t) == pytest.approx(3 / 0.5, rel=1e-6)


def test_time_to_weight():
    t = np.array([0.0, 1.0, 2.0])
    out = time_to_weight(t, np.array([[0.0, 2.0, 4.0], [0.0, 0.1, 0.2]]), 3.0)
    assert out[0] == pytest.approx(1.5) and np.isnan(out[1])


def test_dose_without_pk_is_rejected():
    with pytest.raises(ValueError):
        simulate([1.0], PD_A, doses=REGIMENS["drug_a_tid1"])
