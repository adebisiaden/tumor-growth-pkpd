import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from tgi.parameters import PK_PARAMS, Dose
from tgi.pk import auc_inf, concentration


def numeric(pk, doses, t_end):
    """Independent check: integrate the two-compartment amounts directly."""
    k10, k12, k21 = 24 * pk.k10, 24 * pk.k12, 24 * pk.k21
    breaks = sorted({0.0, t_end, *(d.time for d in doses), *(d.time + d.duration for d in doses)})
    y = np.zeros(2)
    for a, b in zip(breaks[:-1], breaks[1:]):
        if b > t_end:
            break
        rate = 0.0
        for d in doses:
            if d.duration == 0 and d.time == a:
                y[0] += d.amount
            elif d.duration and d.time <= a < d.time + d.duration:
                rate += d.amount / d.duration
        f = lambda t, y: [rate - (k10 + k12) * y[0] + k21 * y[1], k12 * y[0] - k21 * y[1]]
        y = solve_ivp(f, (a, b), y, rtol=1e-10, atol=1e-12, method="LSODA").y[:, -1]
    return 1000 * y[0] / pk.V1


@pytest.mark.parametrize("drug", list(PK_PARAMS))
def test_analytic_bolus_and_infusion_match_ode(drug):
    pk = PK_PARAMS[drug]
    doses = (Dose(0.0, 30.0), Dose(0.2, 50.0, 0.5))
    for t in (0.1, 0.45, 0.9):
        assert concentration(t, pk, doses)[0, 0] == pytest.approx(numeric(pk, doses, t), rel=1e-6)


@pytest.mark.parametrize("duration", [0.0, 0.5])
def test_auc_equals_dose_over_clearance(duration):
    pk = PK_PARAMS["drug_a"]
    doses = (Dose(0.0, 60.0, duration),)
    f = lambda t: concentration(t, pk, doses)[0, 0]
    total = sum(quad(f, a, b, limit=200)[0] for a, b in ((0, 0.5), (0.5, 2), (2, 40)))
    assert total == pytest.approx(auc_inf(pk, doses), rel=1e-6)


def test_no_drug_before_first_dose():
    assert not concentration([0, 4.9], PK_PARAMS["cpt11"], (Dose(5.0, 45),)).any()


def test_reported_infusion_steady_state():
    css = concentration(6.9, PK_PARAMS["drug_b"], (Dose(0, 83 * 7, 7),))[0, 0]
    assert css == pytest.approx(2085, rel=0.01)  # observed value in the paper
