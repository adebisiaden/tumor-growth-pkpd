"""Compare the simulations with the paper's figures and reported numbers."""
from dataclasses import replace

import numpy as np
from common import AQUA, BLUE, INK, MUTED, ORANGE, RESULTS, YELLOW, plt, save, table

from tgi.comparison import OFFSETS, offset_scan, points, rmse
from tgi.parameters import FIG3_PRINTED, PD, PD_PARAMS, PK_PARAMS, REGIMENS, Dose
from tgi.pd import tei_analytic, threshold_concentration, time_to_weight, transit_pdf, tumor_weight
from tgi.pk import auc_inf, clearance, concentration

COLORS = [BLUE, ORANGE, AQUA, YELLOW]
# (figure, title, end day, [(label, digitized curve, PD set, PK, regimen)])
# Paclitaxel start days follow what the figure and Table 2 require, which is
# the reverse of the paper's text (see the dosing-assignment table).
PANELS = [
    ("fig6", "Fig. 6  CPT-11", 40, [
        ("control", "control", "cpt11", None, None),
        ("45 mg/kg", "45", "cpt11", "cpt11", "cpt11_45"),
        ("60 mg/kg", "60", "cpt11", "cpt11", "cpt11_60")]),
    ("fig7", "Fig. 7  paclitaxel", 35, [
        ("exp 1 control", "control_solid", "paclitaxel_exp1", None, None),
        ("exp 1 treated (Day 13)", "treated_solid", "paclitaxel_exp1", "paclitaxel", "paclitaxel_day13"),
        ("exp 2 control", "control_dashed", "paclitaxel_exp2", None, None),
        ("exp 2 treated (Day 8)", "treated_dashed", "paclitaxel_exp2", "paclitaxel", "paclitaxel_day8")]),
    ("fig8", "Fig. 8  5-fluorouracil", 40, [
        ("exp 1 control", "control_e1", "5fu_exp1", None, None),
        ("exp 1 treated (2 wk)", "treated_e1", "5fu_exp1", "5fu", "5fu_qw2"),
        ("exp 2 control", "control_e2", "5fu_exp2", None, None),
        ("exp 2 treated (4 wk)", "treated_e2", "5fu_exp2", "5fu", "5fu_qw4")]),
    ("fig9", "Fig. 9  Drug A, fitted arms", 33, [
        ("control", "control", "drug_a_qd", None, None),
        ("qd x 11", "qd11", "drug_a_qd", "drug_a", "drug_a_qd11")]),
    ("fig10", "Fig. 10  Drug A, predicted arms", 33, [
        ("tid x 1", "tid1", "drug_a_qd", "drug_a", "drug_a_tid1"),
        ("bid x 4", "bid4", "drug_a_qd", "drug_a", "drug_a_bid4")]),
    ("fig12", "Fig. 12  Drug B, bolus", 31, [
        ("control", "control", "drug_b_bolus", None, None),
        ("15 mg/kg bid x 5", "15", "drug_b_bolus", "drug_b", "drug_b_15"),
        ("30 mg/kg bid x 5", "30", "drug_b_bolus", "drug_b", "drug_b_30")]),
    ("fig13a", "Fig. 13A  Drug B infusion, predicted", 17, [
        ("80 mg/kg/day", "treated", "drug_b_bolus", "drug_b", "drug_b_inf80")]),
    ("fig13b", "Fig. 13B  Drug B infusion, fitted", 17, [
        ("control", "control", "drug_b_infusion", None, None),
        ("83 mg/kg/day", "treated", "drug_b_infusion", "drug_b", "drug_b_inf83")]),
]


def figure_overlays():
    fig, axes = plt.subplots(4, 2, figsize=(10, 14), layout="constrained")
    rows = []
    for ax, (name, title, end, curves) in zip(axes.flat, PANELS):
        t = np.linspace(0, end, 1200)
        for color, (label, key, pd, pk, reg) in zip(COLORS, curves):
            w = tumor_weight(t, PD_PARAMS[pd], PK_PARAMS[pk] if pk else None,
                             REGIMENS[reg] if reg else ())[0]
            ax.plot(t, w, color=color, label=label)
            ax.plot(*points(name, key), "o", ms=4.5, mfc="white", mec=color, mew=1.3)
            err, n = rmse(name, key, pd, pk, reg)
            rows.append((title, label, n, f"{err:.3f}"))
        ax.set(title=title, xlabel="Time (days)", ylabel="Tumor weight (g)", xlim=(0, end))
        ax.legend(loc="upper left")
    fig.suptitle("Lines: this code. Circles: fitted curves read from the paper's figures.",
                 color=INK)
    save(fig, "paper_overlay.png")
    return table(["Figure", "Curve", "Points", "RMSE (g)"], rows)


def assignment_table():
    """Which start day / duration do the published curves correspond to?"""
    rows = []
    for exp, curve in (("1", "treated_solid"), ("2", "treated_dashed")):
        for day in ("8", "13"):
            err, _ = rmse("fig7", curve, f"paclitaxel_exp{exp}", "paclitaxel", f"paclitaxel_day{day}")
            in_text = day == ("8" if exp == "1" else "13")
            later, _ = rmse("fig7", curve, f"paclitaxel_exp{exp}", "paclitaxel",
                            f"paclitaxel_day{day}", offset=0.5)
            rows.append(("paclitaxel", exp, f"start Day {day}", in_text, f"{err:.3f}",
                         f"{later:.3f}"))
    for exp in ("1", "2"):
        for q, weeks in (("qw2", "2 weeks"), ("qw4", "4 weeks")):
            err, _ = rmse("fig8", f"treated_e{exp}", f"5fu_exp{exp}", "5fu", f"5fu_{q}")
            later, _ = rmse("fig8", f"treated_e{exp}", f"5fu_exp{exp}", "5fu", f"5fu_{q}",
                            offset=0.5)
            rows.append(("5-FU", exp, weeks, q == ("qw2" if exp == "1" else "qw4"),
                         f"{err:.3f}", f"{later:.3f}"))
    rows = [(a, b, c, "yes" if d else "no", e, f) for a, b, c, d, e, f in rows]
    return table(["Drug", "PD parameters (experiment)", "Dosing simulated",
                  "Matches paper's text", "RMSE (g)", "RMSE, 0.5 day later (g)"], rows)


def offset_table():
    """RMSE of every treated arm when all its doses are moved in time."""
    rows = []
    for name, title, _, curves in PANELS:
        for label, key, pd, pk, reg in curves:
            if reg:
                err = offset_scan(name, key, pd, pk, reg)
                rows.append((title, label, *(f"{e:.3f}" for e in err),
                             f"{OFFSETS[int(np.argmin(err))]:+.2f}"))
    note = ("RMSE (g) when every dose of an arm starts this many days after its nominal "
            "day (negative is earlier). This is a diagnostic: all other results use an "
            "offset of 0.\n\n")
    return note + table(["Figure", "Curve", *(f"{o:+.2f}" for o in OFFSETS), "Lowest at"], rows)


def cpt11_k1_table():
    """How much do the CPT-11 points constrain k1?"""
    rows = []
    for dose in ("45", "60"):
        half = replace(PD_PARAMS["cpt11"], k1=PD_PARAMS["cpt11"].k1 / 2)
        args = ("cpt11", f"cpt11_{dose}")
        rows.append((f"{dose} mg/kg", f"{rmse('fig6', dose, 'cpt11', *args)[0]:.3f}",
                     f"{rmse('fig6', dose, half, *args)[0]:.3f}"))
    return table(["Curve", "RMSE, printed k1 (g)", "RMSE, k1 halved (g)"], rows)


def numbers_table():
    a, b = PK_PARAMS, PD_PARAMS
    c0 = lambda pk, dose: concentration(0, a[pk], (Dose(0, dose),))[0, 0]
    css = concentration(6.9, a["drug_b"], (Dose(0, 83 * 7, 7),))[0, 0]
    rows = [
        ("CPT-11 peak concentration, 45 mg/kg", "about 10 µg/mL", f"{c0('cpt11', 45) / 1000:.1f} µg/mL"),
        ("CPT-11 clearance", "2.7 L/h/kg", f"{clearance(a['cpt11']):.2f}"),
        ("Paclitaxel clearance", "about 0.7 L/h/kg", f"{clearance(a['paclitaxel']):.2f}"),
        ("Paclitaxel peak concentration, 30 mg/kg", "about 110 µg/mL",
         f"{c0('paclitaxel', 30) / 1000:.0f} µg/mL (**does not match**)"),
        ("5-FU clearance", "4.5 L/h/kg", f"{clearance(a['5fu']):.2f}"),
        ("Drug B clearance", "1.7 L/h/kg", f"{clearance(a['drug_b']):.2f}"),
        ("Drug B steady state, 83 mg/kg/day", "2085 ng/mL (observed)", f"{css:.0f} ng/mL"),
        ("Drug B threshold concentration C_T", "about 1100 ng/mL",
         f"{threshold_concentration(b['drug_b_bolus']):.0f} ng/mL"),
        ("Drug A k2/lambda0 (Table 4, all arms)", "0.0011 mL/ng",
         f"{b['drug_a_all'].k2 / b['drug_a_all'].lam0:.5f}"),
    ]
    return table(["Quantity", "Paper", "This code"], rows)


def tei_figure():
    """Fig. 11: tumor growth delay at 4 g versus AUC for Drug A."""
    pd, pk = PD_PARAMS["drug_a_all"], PK_PARAMS["drug_a"]
    t = np.arange(0, 80.05, 0.05)
    t_control = time_to_weight(t, tumor_weight(t, pd), 4.0)[0]
    rows, aucs, teis = [], [], []
    for label, reg in (("tid x 1", "drug_a_tid1"), ("bid x 4", "drug_a_bid4"), ("qd x 11", "drug_a_qd11")):
        auc = float(auc_inf(pk, REGIMENS[reg]))
        tei = time_to_weight(t, tumor_weight(t, pd, pk, REGIMENS[reg]), 4.0)[0] - t_control
        rows.append((label, f"{auc:.0f}", f"{tei:.2f}", f"{tei_analytic(pd, auc):.2f}"))
        aucs.append(auc)
        teis.append(tei)
    aucs, teis = np.array(aucs), np.array(teis)
    slope = float(aucs @ teis / (aucs @ aucs))
    fig, ax = plt.subplots(figsize=(5, 3.6))
    x = np.linspace(0, 10000, 2)
    ax.plot(x, slope * x, color=BLUE, label=f"fit through origin, slope {slope:.5f}")
    ax.plot(x, pd.k2 / pd.lam0 * x, color=ORANGE, ls="--", label="Eq. F")
    ax.plot(aucs, teis, "o", color=INK, ms=6, label="simulated TEI")
    for r, xi, yi in zip(rows, aucs, teis):
        ax.annotate(r[0], (xi, yi), xytext=(8, -8), textcoords="offset points", color=MUTED)
    ax.set(xlabel="AUC (ng·day/mL)", ylabel="TEI at 4 g (days)", title="Fig. 11  Drug A")
    ax.legend()
    save(fig, "fig11_tei_auc.png")
    return (table(["Schedule", "AUC (ng·day/mL)", "Simulated TEI (days)", "Eq. F TEI (days)"], rows)
            + f"\n\nSlope through the origin: {slope:.5f} mL/ng (paper's regression: 0.0012).")


def transit_and_fig3_figure():
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(12, 3.4), layout="constrained")
    t = np.linspace(0, 30, 600)
    for color, n in zip(COLORS, (1, 2, 3, 6)):
        a1.plot(t, transit_pdf(t, 1.0, n), color=color, label=f"n = {n}")
    for color, k1 in zip(COLORS, (0.25, 0.5, 1, 2)):
        a2.plot(t, transit_pdf(t, k1, 3), color=color, label=f"k1 = {k1}/day")
    for ax, title in ((a1, "Fig. 2 left  (k1 = 1/day)"), (a2, "Fig. 2 right  (n = 3)")):
        ax.set(title=title, xlabel="Time to death (days)", ylabel="Density")
        ax.legend()
    days, weight = points("fig3", "control")
    t = np.linspace(0, 17, 300)
    errors = {}
    for color, factor, label in ((ORANGE, 1, "as printed (per day)"), (BLUE, 24, "read as per hour")):
        p = FIG3_PRINTED
        pd = PD(p["k1"] * factor, 0.0, p["lam0"] * factor, p["lam1"] * factor, p["w0"])
        a3.plot(t, tumor_weight(t, pd)[0], color=color, label=label)
        errors[label] = rmse("fig3", "control", pd)[0]
    a3.plot(days, weight, "o", mfc="white", mec=INK, label="paper curve")
    a3.set(title="Fig. 3 control", xlabel="Time (days)", ylabel="Tumor weight (g)")
    a3.legend()
    save(fig, "fig2_fig3.png")
    return table(["Fig. 3 parameter units", "RMSE (g)"],
                 [(k, f"{v:.3f}") for k, v in errors.items()])


def pk_figure():
    drugs = [("CPT-11, 45 mg/kg", "cpt11", "cpt11_45"),
             ("Paclitaxel, 30 mg/kg q4d x 3", "paclitaxel", "paclitaxel_day8"),
             ("5-FU, 50 mg/kg weekly x 2", "5fu", "5fu_qw2"),
             ("Drug A, 60 mg/kg qd x 11", "drug_a", "drug_a_qd11"),
             ("Drug B, 30 mg/kg bid x 5", "drug_b", "drug_b_30"),
             ("Drug B, 83 mg/kg/day infusion", "drug_b", "drug_b_inf83")]
    fig, axes = plt.subplots(3, 2, figsize=(10, 8), layout="constrained")
    for ax, (title, pk, reg) in zip(axes.flat, drugs):
        doses = REGIMENS[reg]
        start = doses[0].time
        # Dense sampling after each dose so that the peaks are drawn.
        t = np.unique(np.concatenate(
            [np.linspace(start, doses[-1].time + max(doses[-1].duration + 1.5, 2.0), 3000)]
            + [d.time + np.linspace(0, 0.3, 200) for d in doses]))
        ax.semilogy(t - start, concentration(t, PK_PARAMS[pk], doses)[0], color=BLUE)
        ax.set(title=title, xlabel="Days since first dose", ylabel="ng/mL", ylim=(1, 2e5))
    save(fig, "pk_profiles.png")


def main():
    pk_figure()
    sections = [
        ("Reported numbers", numbers_table()),
        ("Fitted curves (Figs. 6-10, 12, 13)", figure_overlays()),
        ("Dosing assignment check", assignment_table()),
        ("Dose-time offset scan", offset_table()),
        ("CPT-11 sensitivity to k1", cpt11_k1_table()),
        ("Time efficacy index (Fig. 11)", tei_figure()),
        ("Fig. 3 units", transit_and_fig3_figure()),
    ]
    text = "# Comparison with Simeoni et al. (2004)\n\nGenerated by `scripts/compare_paper.py`.\n\n"
    text += "\n\n".join(f"## {h}\n\n{body}" for h, body in sections) + "\n"
    (RESULTS / "paper_comparison.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
