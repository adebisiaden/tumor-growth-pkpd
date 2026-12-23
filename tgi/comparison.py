"""Errors against the digitized curves, including a scan of dose-time offsets.

The offset scan is a diagnostic. The paper gives dose days but no time of day,
and nothing here changes the nominal regimens in ``parameters.py``.
"""
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from .parameters import PD_PARAMS, PK_PARAMS, REGIMENS
from .pd import tumor_weight

DATA = Path(__file__).resolve().parents[1] / "data" / "digitized_curves.csv"
OFFSETS = tuple(float(x) for x in np.arange(-1.0, 1.51, 0.25))


def points(figure, curve):
    """Days and weights (g) of one digitized curve."""
    with open(DATA) as f:
        rows = [r for r in csv.DictReader(f) if r["figure"] == figure and r["curve"] == curve]
    if not rows:
        raise KeyError(f"no digitized points for {figure} {curve}")
    return (np.array([float(r["day"]) for r in rows]),
            np.array([float(r["weight_g"]) for r in rows]))


def shift_doses(doses, offset):
    """The same doses, each starting ``offset`` days later."""
    return tuple(replace(d, time=d.time + offset) for d in doses)


def rmse(figure, curve, pd, pk=None, regimen=None, offset=0.0):
    """RMSE (g) and number of points. pd may be a PD object or a PD_PARAMS key."""
    day, weight = points(figure, curve)
    doses = shift_doses(REGIMENS[regimen], offset) if regimen else ()
    sim = tumor_weight(day, PD_PARAMS[pd] if isinstance(pd, str) else pd,
                       PK_PARAMS[pk] if pk else None, doses)[0]
    return float(np.sqrt(np.mean((sim - weight) ** 2))), len(day)


def offset_scan(figure, curve, pd, pk, regimen, offsets=OFFSETS):
    """RMSE (g) at each dose-time offset."""
    return np.array([rmse(figure, curve, pd, pk, regimen, o)[0] for o in offsets])
