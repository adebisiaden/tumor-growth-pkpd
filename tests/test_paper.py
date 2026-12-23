"""Agreement with curves read from the paper's figures."""
import numpy as np
import pytest

from tgi.comparison import OFFSETS, offset_scan, points, shift_doses
from tgi.comparison import rmse as rmse_and_count
from tgi.parameters import REGIMENS


def rmse(*args, **kw):
    return rmse_and_count(*args, **kw)[0]


# These are regression checks, not evidence of a good fit: each limit sits above
# the error this code had when the limit was set, so that a change in the model
# or data is noticed. The Drug B bolus, paclitaxel and CPT-11 errors are large
# for curves that are meant to be the authors' own fits.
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


def test_shift_doses_moves_only_the_start_time():
    doses = REGIMENS["drug_b_inf83"]
    moved = shift_doses(doses, 0.5)
    assert moved[0].time == doses[0].time + 0.5
    assert (moved[0].amount, moved[0].duration) == (doses[0].amount, doses[0].duration)


def test_offset_scan_matches_single_runs():
    args = ("fig12", "30", "drug_b_bolus", "drug_b", "drug_b_30")
    scan = offset_scan(*args)
    assert scan[OFFSETS.index(0.0)] == pytest.approx(rmse(*args))
    assert scan[OFFSETS.index(0.5)] == pytest.approx(rmse(*args, offset=0.5))


def test_half_day_offset_lowers_drug_b_but_not_drug_a_qd_error():
    """Guards the offset finding reported in the README."""
    b = ("fig12", "30", "drug_b_bolus", "drug_b", "drug_b_30")
    a = ("fig9", "qd11", "drug_a_qd", "drug_a", "drug_a_qd11")
    assert rmse(*b, offset=0.5) < 0.2 * rmse(*b)
    assert np.argmin(offset_scan(*a)) == OFFSETS.index(0.0)


def test_points_loader():
    day, weight = points("fig6", "45")
    assert len(day) == len(weight) == len(np.unique(day))
    with pytest.raises(KeyError):
        points("fig6", "nonexistent")
