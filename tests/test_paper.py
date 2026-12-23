"""Agreement with curves read from the paper's figures."""
import csv
from pathlib import Path

import numpy as np
import pytest

from tgi.parameters import PD_PARAMS, PK_PARAMS, REGIMENS
from tgi.pd import tumor_weight

with open(Path(__file__).resolve().parents[1] / "data" / "digitized_curves.csv") as f:
    ROWS = list(csv.DictReader(f))


def rmse(figure, curve, pd, pk=None, regimen=None):
    r = [x for x in ROWS if x["figure"] == figure and x["curve"] == curve]
    day = np.array([float(x["day"]) for x in r])
    sim = tumor_weight(day, PD_PARAMS[pd], PK_PARAMS[pk] if pk else None,
                       REGIMENS[regimen] if regimen else ())[0]
    return np.sqrt(np.mean((sim - [float(x["weight_g"]) for x in r]) ** 2))


# Tolerances sit just above the errors found when the comparison was made.
@pytest.mark.parametrize("args, limit", [
    (("fig6", "60", "cpt11", "cpt11", "cpt11_60"), 0.20),
    (("fig7", "treated_solid", "paclitaxel_exp1", "paclitaxel", "paclitaxel_day13"), 0.30),
    (("fig7", "treated_dashed", "paclitaxel_exp2", "paclitaxel", "paclitaxel_day8"), 0.10),
    (("fig8", "treated_e1", "5fu_exp1", "5fu", "5fu_qw2"), 0.15),
    (("fig8", "treated_e2", "5fu_exp2", "5fu", "5fu_qw4"), 0.15),
    (("fig9", "qd11", "drug_a_qd", "drug_a", "drug_a_qd11"), 0.05),
    (("fig10", "bid4", "drug_a_qd", "drug_a", "drug_a_bid4"), 0.20),
    (("fig12", "30", "drug_b_bolus", "drug_b", "drug_b_30"), 0.40),
    (("fig13b", "treated", "drug_b_infusion", "drug_b", "drug_b_inf83"), 0.05),
])
def test_curve_agreement(args, limit):
    assert rmse(*args) < limit


def test_paclitaxel_start_days_as_written_in_the_text_do_not_fit():
    """Guards the documented discrepancy."""
    assert rmse("fig7", "treated_dashed", "paclitaxel_exp2", "paclitaxel", "paclitaxel_day13") > 0.8
