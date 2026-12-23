"""Local and global (Sobol) sensitivity analysis.

Base case: Drug A, 60 mg/kg once daily for 11 days from Day 9, using the
whole-experiment estimates of Table 4.

ASSUMPTIONS (the paper has no sensitivity analysis): the choice of base case
and outputs, the +/-30 % uniform ranges, and independence of the parameters.
"""
from dataclasses import astuple

import numpy as np
from scipy import stats

from .parameters import PD, PD_PARAMS, PK, PK_PARAMS, REGIMENS
from .pd import time_to_weight, tumor_weight

NAMES = ["k1", "k2", "lam0", "lam1", "w0", "V1", "k10", "k12", "k21"]
OUTPUTS = ["Tumor weight on Day 33 (g)", "Delay to reach 4 g, TEI (days)"]
BASE = np.array(astuple(PD_PARAMS["drug_a_all"]) + astuple(PK_PARAMS["drug_a"]))
DOSES = REGIMENS["drug_a_qd11"]
T = np.arange(0, 120.25, 0.25)


def unpack(X):
    """X has shape (n_subjects, 9) in the order of NAMES."""
    X = np.atleast_2d(X)
    return PD(*X[:, :5].T), PK(*X[:, 5:].T)


def evaluate(X, doses=DOSES, chunk=2000, **kw):
    """Return outputs of shape (len(OUTPUTS), n_subjects)."""
    X = np.atleast_2d(X)
    out = []
    for i in range(0, len(X), chunk):
        pd, pk = unpack(X[i:i + chunk])
        treated = tumor_weight(T, pd, pk, doses, **kw)
        control = tumor_weight(T, pd, **kw)
        tei = time_to_weight(T, treated, 4.0) - time_to_weight(T, control, 4.0)
        out.append(np.stack([treated[:, T == 33][:, 0], tei]))
    result = np.concatenate(out, axis=1)
    if np.isnan(result).any():
        raise RuntimeError("4 g not reached within the simulation window")
    return result


# k2 / (V1 * k10) sets k2 times AUC, so these three act almost as one factor.
EXPOSURE_POTENCY = ("k2", "V1", "k10")


def one_at_a_time(name, factors):
    """Outputs when one parameter is scaled by each factor, others at base."""
    X = np.tile(BASE, (len(factors), 1))
    X[:, NAMES.index(name)] *= np.asarray(factors, float)
    return evaluate(X)


def perturbed(base, h):
    """Base row, then each parameter raised by h, then each lowered by h."""
    n = base.size
    X = np.tile(base, (2 * n + 1, 1))
    X[1:n + 1][np.diag_indices(n)] *= 1 + h
    X[n + 1:][np.diag_indices(n)] *= 1 - h
    return X


def local_sensitivity(base=BASE, h=0.01):
    """Normalized coefficients dln(output)/dln(p), shape (n_outputs, n_params)."""
    y = evaluate(perturbed(base, h), rtol=1e-10, atol=1e-12)
    n = base.size
    return (y[:, 1:n + 1] - y[:, n + 1:]) / (2 * h * y[:, :1])


def local_time_course(t, base=BASE, h=0.01):
    """dln w(t)/dln p for every parameter, shape (n_params, len(t))."""
    pd, pk = unpack(perturbed(base, h))
    w = tumor_weight(t, pd, pk, DOSES, rtol=1e-10, atol=1e-12)
    n = base.size
    return (w[1:n + 1] - w[n + 1:]) / (2 * h * w[0])


def sobol_indices(func, lower, upper, n=1024, seed=1, n_resamples=1000,
                  groups=None):
    """Sobol indices for independent uniform inputs.

    Saltelli sampling on a scrambled Sobol sequence, the Saltelli (2010)
    first-order and Jansen total-order estimators, and a percentile bootstrap.
    Everything is seeded. func maps (m, d) inputs to (n_outputs, m) values.

    groups is an optional list of lists of input positions. Each group is then
    varied as one factor (closed first-order and total indices of the group).

    Returns a dict of arrays of shape (n_outputs, d or len(groups)); the *_ci entries have a
    leading axis (low, high). n must be a power of two.
    """
    lower, upper = np.asarray(lower, float), np.asarray(upper, float)
    d = lower.size
    u = stats.qmc.Sobol(2 * d, seed=seed).random_base2(int(np.log2(n)))
    A = lower + u[:, :d] * (upper - lower)
    B = lower + u[:, d:] * (upper - lower)
    groups = [[i] for i in range(d)] if groups is None else groups
    k = len(groups)
    AB = np.tile(A, (k, 1, 1))
    for i, g in enumerate(groups):
        AB[i][:, g] = B[:, g]
    y = func(np.concatenate([A, B, AB.reshape(-1, d)]))
    mean = y[:, :2 * n].mean(axis=1, keepdims=True)
    y = y - mean  # centring reduces the estimator variance
    fA, fB = y[:, :n], y[:, n:2 * n]
    fAB = y[:, 2 * n:].reshape(len(y), k, n)

    def estimate(rows):
        a, b, ab = fA[:, rows], fB[:, rows], fAB[:, :, rows]
        var = np.concatenate([a, b], axis=1).var(axis=1)[:, None]
        first = np.mean(b[:, None] * (ab - a[:, None]), axis=2) / var
        total = 0.5 * np.mean((a[:, None] - ab) ** 2, axis=2) / var
        return first, total

    first, total = estimate(np.arange(n))
    rng = np.random.default_rng(seed)
    boot = [estimate(rng.integers(0, n, n)) for _ in range(n_resamples)]
    ci = lambda k: np.percentile([b[k] for b in boot], [2.5, 97.5], axis=0)
    return dict(first=first, total=total, first_ci=ci(0), total_ci=ci(1))


def global_sensitivity(n=1024, spread=0.30, seed=1, n_resamples=1000, groups=None):
    """Sobol indices of OUTPUTS for parameters uniform within +/- spread."""
    return sobol_indices(evaluate, BASE * (1 - spread), BASE * (1 + spread),
                         n=n, seed=seed, n_resamples=n_resamples,
                         groups=groups)
