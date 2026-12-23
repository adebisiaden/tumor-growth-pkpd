"""Virtual population comparison of Drug A dosing schedules.

ASSUMPTIONS. The paper fits average curves and reports no between-animal
variability, so everything about variability here is invented for
illustration: independent log-normal distributions with the typical value as
median, CV 30 % for k1, k2, lambda0, lambda1, w0 and CV 20 % for V1 and k10.
The CV values in the paper's tables are estimation precision, not
between-animal variability, and are not used.
"""
import numpy as np

from .parameters import REGIMENS, repeated
from .pd import time_to_weight, tumor_weight
from .sensitivity import BASE, NAMES, unpack

CV = dict(k1=0.3, k2=0.3, lam0=0.3, lam1=0.3, w0=0.3, V1=0.2, k10=0.2, k12=0.0, k21=0.0)
T = np.arange(0, 150.25, 0.25)
START, END = 9.0, 33.0

# The three schedules as studied in the paper (different total doses).
AS_STUDIED = {
    "tid x 1 day": REGIMENS["drug_a_tid1"],
    "bid x 4 days": REGIMENS["drug_a_bid4"],
    "qd x 11 days": REGIMENS["drug_a_qd11"],
}
# ASSUMPTION: the same 660 mg/kg total split three ways, assuming linear PK
# and ignoring toxicity. These doses per administration were not all studied.
EQUAL_TOTAL = {
    "tid x 1 day": repeated(START, 220.0, 2 / 24, 3),
    "bid x 4 days": repeated(START, 82.5, 0.5, 8),
    "qd x 11 days": repeated(START, 60.0, 1.0, 11),
}


def sample(n=2000, seed=7):
    """Parameter matrix (n, 9) in the order of sensitivity.NAMES."""
    rng = np.random.default_rng(seed)
    sigma = np.sqrt(np.log1p(np.array([CV[p] for p in NAMES]) ** 2))
    return BASE * np.exp(rng.standard_normal((n, len(NAMES))) * sigma)


def simulate_schedules(X, schedules):
    """The same virtual animals receive every schedule.

    Returns (control weights, {name: (weights, metrics dict)}).
    """
    pd, pk = unpack(X)
    control = tumor_weight(T, pd)
    t_control = time_to_weight(T, control, 4.0)
    start, window = np.flatnonzero(T == START)[0], (T > START) & (T <= END)
    results = {}
    for name, doses in schedules.items():
        w = tumor_weight(T, pd, pk, doses)
        metrics = {
            "tei_days": time_to_weight(T, w, 4.0) - t_control,
            "weight_day33_g": w[:, T == END][:, 0],
            "shrank": w[:, window].min(axis=1) < w[:, start],
        }
        results[name] = (w, metrics)
    return control, results


def paired_difference(a, b, gain=1.0):
    """Within-animal a - b. NaN pairs are dropped.

    Returns the median, 5th and 95th percentiles, and the fraction of animals
    with a difference above ``gain``.
    """
    d = np.asarray(a, float) - np.asarray(b, float)
    d = d[np.isfinite(d)]
    median, low, high = np.percentile(d, [50, 5, 95])
    return dict(median=median, low=low, high=high, above=float(np.mean(d > gain)), n=d.size)


def typical_delays(targets, schedules, linear_phase=True):
    """Delay (days) of the typical animal to reach each target weight (g).

    Returns {target: {schedule: delay}}. With linear_phase=False, lambda1 is
    made so large that growth stays exponential.
    """
    X = BASE.copy()
    if not linear_phase:
        X[NAMES.index("lam1")] = 1e9
    pd, pk = unpack(X)
    t = np.arange(0, 150.005, 0.01)
    control = tumor_weight(t, pd)
    treated = {name: tumor_weight(t, pd, pk, doses) for name, doses in schedules.items()}
    return {g: {name: float(time_to_weight(t, w, g)[0] - time_to_weight(t, control, g)[0])
                for name, w in treated.items()} for g in targets}
