"""Tumor growth inhibition model (Eqs. B-F) and secondary parameters.

All PD and PK parameters may be arrays of shape (n_subjects,), in which case
the subjects are integrated together.
"""
from math import factorial

import numpy as np
from scipy.integrate import solve_ivp

from .parameters import PSI
from .pk import concentration


def growth_rate(x1, w, lam0, lam1, psi=PSI):
    """Eq. D / first line of Eq. E without the drug term."""
    ratio = np.maximum(lam0 * w / lam1, 0.0)
    return lam0 * x1 / (1.0 + ratio**psi) ** (1.0 / psi)


def rhs(t, y, p, conc):
    x1, x2, x3, x4 = y.reshape(4, -1)
    k1, k2, lam0, lam1 = p
    kill = k2 * conc(t) * x1
    w = x1 + x2 + x3 + x4
    return np.concatenate([
        growth_rate(x1, w, lam0, lam1) - kill,
        kill - k1 * x2,
        k1 * (x2 - x3),
        k1 * (x3 - x4),
    ])


def simulate(t_eval, pd, pk=None, doses=(), rtol=1e-8, atol=1e-10):
    """Integrate Eq. E from inoculation (t = 0).

    Returns states of shape (4, n_subjects, len(t_eval)): x1..x4 in grams.
    Integration restarts at every dose start and infusion end, so the solver
    never steps across a discontinuity.
    """
    t_eval = np.atleast_1d(np.asarray(t_eval, float))
    if np.any(np.diff(t_eval) <= 0) or t_eval[0] < 0:
        raise ValueError("t_eval must be non-negative and strictly increasing")
    if doses and pk is None:
        raise ValueError("pk is required when doses are given")

    values = [np.atleast_1d(np.asarray(v, float))
              for v in (pd.k1, pd.k2, pd.lam0, pd.lam1, pd.w0)]
    n = max(v.size for v in values)
    if pk is not None:
        n = max(n, *(np.atleast_1d(v).size for v in (pk.V1, pk.k10, pk.k12, pk.k21)))
    k1, k2, lam0, lam1, w0 = (np.broadcast_to(v, n) for v in values)

    t_end = t_eval[-1]
    breaks = {0.0, t_end}
    for d in doses:
        breaks.update(x for x in (d.time, d.time + d.duration) if 0 < x < t_end)
    breaks = sorted(breaks)

    y = np.concatenate([w0, np.zeros(3 * n)])
    out = np.empty((4 * n, t_eval.size))
    out[:, t_eval == 0] = y[:, None]
    for a, b in zip(breaks[:-1], breaks[1:]):
        active = tuple(d for d in doses if d.time <= a)
        if active:
            def conc(t, active=active):
                return concentration(t, pk, active)[:, 0]
        else:
            def conc(t):
                return 0.0
        mask = (t_eval > a) & (t_eval <= b)
        times = t_eval[mask]
        if times.size == 0 or times[-1] != b:
            times = np.append(times, b)
        sol = solve_ivp(rhs, (a, b), y, t_eval=times, method="RK45",
                        args=((k1, k2, lam0, lam1), conc), rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        out[:, mask] = sol.y[:, : mask.sum()]
        y = sol.y[:, -1]
    return out.reshape(4, n, t_eval.size)


def tumor_weight(t_eval, pd, pk=None, doses=(), **kw):
    """w(t) = x1+x2+x3+x4, shape (n_subjects, len(t_eval))."""
    return simulate(t_eval, pd, pk, doses, **kw).sum(axis=0)


def time_to_weight(t, w, target):
    """First time each row of w reaches target (linear interpolation).

    NaN if the target is not reached within t.
    """
    w = np.atleast_2d(w)
    above = w >= target
    i = np.argmax(above, axis=1)
    rows = np.arange(w.shape[0])
    ok = above[rows, i] & (i > 0)
    j = np.where(ok, i, 1)
    lo, hi = w[rows, j - 1], w[rows, j]
    with np.errstate(invalid="ignore", divide="ignore"):
        cross = t[j - 1] + (target - lo) / (hi - lo) * (t[j] - t[j - 1])
    return np.where(ok, cross, np.nan)


def tei_analytic(pd, auc):
    """Eq. F, days. A good approximation only for exponential-phase treatment."""
    return pd.k2 * auc / pd.lam0


def threshold_concentration(pd):
    """C_T = lambda0 / k2, ng/mL."""
    return pd.lam0 / pd.k2


def steady_state_weight(pd, css):
    """w_ss = lambda1 / (k2 * Css), g. Valid for Css well below C_T."""
    return pd.lam1 / (pd.k2 * css)


def transit_pdf(t, k1, n=3):
    """Erlang(n, k1) density of the time to death of a damaged cell (Fig. 2)."""
    t = np.asarray(t, float)
    return k1**n * t ** (n - 1) * np.exp(-k1 * t) / factorial(n - 1)
