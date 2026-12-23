"""Parameter values from Simeoni et al., Cancer Res. 2004;64:1094-1101.

Every number here is printed in the paper unless its line says ASSUMPTION.
Units: days, grams, mg/kg, ng/mL. PK rate constants are stored per hour, as
printed, and converted in ``pk.py``. k2 is in mL ng^-1 day^-1.
"""
from dataclasses import dataclass

PSI = 20.0  # Eq. D switching exponent ("Methods")


@dataclass(frozen=True)
class PK:
    """Two-compartment model. V1 in L/kg, rate constants in 1/h."""
    V1: float
    k10: float
    k12: float
    k21: float


@dataclass(frozen=True)
class PD:
    k1: float    # transit rate, 1/day
    k2: float    # potency, mL/ng/day
    lam0: float  # exponential growth rate, 1/day
    lam1: float  # linear growth rate, g/day
    w0: float    # tumor weight at inoculation, g


@dataclass(frozen=True)
class Dose:
    time: float            # day
    amount: float          # total mg/kg
    duration: float = 0.0  # days; 0 = i.v. bolus


def repeated(start, amount, interval, n):
    return tuple(Dose(start + i * interval, amount) for i in range(n))


PK_PARAMS = {
    "cpt11": PK(4.85, 0.553, 0.0115, 0.0616),
    "paclitaxel": PK(0.81, 0.868, 0.0060, 0.0838),
    "5fu": PK(0.71, 6.30, 0.234, 0.0964),
    "drug_a": PK(1.96, 1.56, 0.552, 0.233),
    # The paper prints V1 = 1.42 "mL/kg" for Drug B. Its own clearance
    # (1.7 L/h/kg) requires L/kg, which is used here (see README).
    "drug_b": PK(1.42, 1.17, 0.206, 0.232),
}

PD_PARAMS = {
    # Table 1
    "cpt11": PD(0.469, 8.42e-4, 0.146, 0.334, 0.085),
    # Table 2
    "paclitaxel_exp1": PD(0.968, 6.29e-4, 0.273, 0.814, 0.055),
    "paclitaxel_exp2": PD(0.968, 6.29e-4, 0.311, 0.656, 0.033),
    # Table 3
    "5fu_exp1": PD(0.056, 20.2e-4, 0.270, 1.11, 0.037),
    "5fu_exp2": PD(0.056, 20.2e-4, 0.215, 0.412, 0.065),
    # Table 4
    "drug_a_qd": PD(0.405, 3.45e-4, 0.349, 0.363, 0.010),
    "drug_a_all": PD(0.355, 3.76e-4, 0.355, 0.366, 0.009),
    # Table 5
    "drug_b_bolus": PD(0.517, 2.89e-4, 0.309, 0.796, 0.034),
    "drug_b_infusion": PD(0.615, 2.93e-4, 0.369, 0.511, 0.016),
}

# Fig. 3 legend/caption values, printed as "per day" (see README: they only
# reproduce the figure if read as per hour). The dose and PK are not given.
FIG3_PRINTED = dict(lam0=0.0154, lam1=0.0211, w0=0.0162, k1=0.0265)

REGIMENS = {
    "cpt11_45": (Dose(13, 45),),
    "cpt11_60": (Dose(13, 60),),
    # q4d x3 at 30 mg/kg. Text: experiment 1 from Day 8, experiment 2 from Day 13.
    "paclitaxel_day8": repeated(8, 30, 4, 3),
    "paclitaxel_day13": repeated(13, 30, 4, 3),
    "5fu_qw2": repeated(8, 50, 7, 2),
    "5fu_qw4": repeated(8, 50, 7, 4),
    "drug_a_qd11": repeated(9, 60, 1.0, 11),
    # ASSUMPTION: 12 h spacing for bid (read from the Fig. 10 inset).
    "drug_a_bid4": repeated(9, 60, 0.5, 8),
    # ASSUMPTION: 2 h spacing for tid (read from the Fig. 10 inset).
    "drug_a_tid1": repeated(9, 60, 2 / 24, 3),
    # ASSUMPTION: 12 h spacing for Drug B bid.
    "drug_b_15": repeated(13, 15, 0.5, 10),
    "drug_b_30": repeated(13, 30, 0.5, 10),
    # 7-day infusion from Day 9: 83 mg/kg/day as run, 80 as planned.
    "drug_b_inf83": (Dose(9, 83 * 7, 7),),
    "drug_b_inf80": (Dose(9, 80 * 7, 7),),
}
