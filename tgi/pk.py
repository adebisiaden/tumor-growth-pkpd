"""Analytical two-compartment PK with superposition of i.v. doses.

PK parameters may be scalars or arrays of shape (n_subjects,).
"""
import numpy as np


def disposition(pk):
    """Return (rates [2, n] in 1/day, coefficients [2, n] in 1/L*kg).

    The unit-dose response is C(t) = sum_i coef_i * exp(-rate_i * t).
    """
    V1, k10, k12, k21 = (np.atleast_1d(np.asarray(v, float))
                         for v in (pk.V1, pk.k10, pk.k12, pk.k21))
    k10, k12, k21 = 24 * k10, 24 * k12, 24 * k21
    s = k10 + k12 + k21
    alpha = 0.5 * (s + np.sqrt(s**2 - 4 * k10 * k21))
    beta = k10 * k21 / alpha
    a = (alpha - k21) / (alpha - beta) / V1
    b = (k21 - beta) / (alpha - beta) / V1
    return np.stack(np.broadcast_arrays(alpha, beta)), np.stack(np.broadcast_arrays(a, b))


def concentration(t, pk, doses):
    """Plasma concentration in ng/mL, shape (n_subjects, len(t)).

    A dose counts from its start time onwards (C jumps at a bolus time).
    """
    t = np.atleast_1d(np.asarray(t, float))
    rates, coefs = disposition(pk)
    out = np.zeros((rates.shape[1], t.size))
    for d in doses:
        tau = t - d.time
        on = tau >= 0
        if not on.any():
            continue
        tau = tau[on]
        for lam, c in zip(rates, coefs):
            lam, c = lam[:, None], c[:, None]
            if d.duration == 0:
                term = d.amount * np.exp(-lam * tau)
            else:
                rate = d.amount / d.duration
                during = np.minimum(tau, d.duration)
                after = np.maximum(tau - d.duration, 0)
                term = rate / lam * -np.expm1(-lam * during) * np.exp(-lam * after)
            out[:, on] += c * term
    return 1000.0 * out  # mg/L -> ng/mL


def auc_inf(pk, doses):
    """AUC from 0 to infinity, ng*day/mL."""
    total = sum(d.amount for d in doses)
    return 1000.0 * total / (np.asarray(pk.V1) * np.asarray(pk.k10) * 24)


def clearance(pk):
    """Plasma clearance, L/h/kg."""
    return pk.V1 * pk.k10
