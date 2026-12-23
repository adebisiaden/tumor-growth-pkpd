# Tumor growth inhibition PK-PD model

A Python implementation of the model in Simeoni et al., "Predictive
pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft
models after administration of anticancer agents", *Cancer Research* 2004;
64(3):1094-1101, with sensitivity analyses and a virtual population comparison
of dosing schedules.

[![tests](https://github.com/adebisiaden/tumor-growth-pkpd/actions/workflows/tests.yml/badge.svg)](https://github.com/adebisiaden/tumor-growth-pkpd/actions/workflows/tests.yml)

This is an independent re-implementation for learning purposes. It is not
affiliated with the authors. The paper is not included.

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pytest                # tests
python run_all.py     # regenerates everything in results/
```

[requirements-lock.txt](requirements-lock.txt) records the exact versions used to
generate the results (Python 3.13.7); install it instead to match them.

| Path | Contents |
|---|---|
| `tgi/parameters.py` | Parameter values and dosing regimens |
| `tgi/pk.py` | Two-compartment PK (analytical, bolus and infusion) |
| `tgi/pd.py` | Tumor growth inhibition ODEs and secondary parameters |
| `tgi/comparison.py` | Errors against the digitized curves, dose-offset scan |
| `tgi/sensitivity.py`, `tgi/population.py` | Analyses |
| `scripts/` | Comparison, analysis and figure-digitizing scripts |
| `data/digitized_curves.csv` | Points read from the paper's fitted curves |
| `results/` | Generated figures and tables |

## Methods

**Pharmacokinetics.** Two-compartment model with i.v. bolus or infusion input,
solved analytically and superposed over doses. Parameters are those the paper
reports for CPT-11, paclitaxel, 5-FU and two proprietary compounds (Drug A and
Drug B). The model is not refitted.

**Tumor growth.** Untreated tumors grow exponentially, then linearly (Eq. D,
ψ = 20). Drug effect (Eq. E) moves proliferating cells `x1` into three damage
compartments at rate `k2·c(t)·x1`; they die after transit at rate `k1`. Tumor
weight is `x1 + x2 + x3 + x4`. The ODEs are integrated with SciPy's RK45,
restarting at each dose so that no step crosses a discontinuity.

**Comparison with the paper.** The paper gives no tabulated data. Its fitted
curves were read from the figure images by pixel position
(`scripts/digitize_figures.py`), at a few times per curve. Curves were identified
by their order in the figure, not by closeness to the simulation. The points
were checked by overlaying them on the images. Expect a reading error of a few
pixels. CPT-11 could not be read before Day 23 (the dose is on Day 13) because
data markers cover the lines.

**Sensitivity.** Drug A, 60 mg/kg once daily for 11 days. Local: central
differences, ±1 %. Global: Sobol indices (Saltelli sampling, n = 1024, seeded
bootstrap 95 % intervals), all nine parameters uniform within ±30 %, plus one
grouped index for k2, V1 and k10 together.

**Virtual population.** 2000 animals, each given all three Drug A schedules,
once with the doses as studied and once with equal total dose. Schedules are
compared within each animal.

## Results

### Agreement with the paper

![Simulations against the paper's curves](results/paper_overlay.png)

- Across the fitted curves of Figs. 6-10, 12 and 13, root-mean-square error
  (RMSE) at the nominal dose days is between 0.011 and 0.309 g. The largest errors
  are for Drug B bolus (0.204 and 0.309 g), paclitaxel experiment 1 (0.246 g),
  and Drug A three times daily (0.136 g) and CPT-11 60 mg/kg (0.126 g).
- Drug A's three-times-daily and twice-daily arms, which the paper predicted
  from the other schedule, are reproduced to 0.136 and 0.103 g.
- The Drug B infusion steady state is 2082 ng/mL (paper observed 2085), and the
  threshold concentration is 1069 ng/mL (paper: about 1100).
- Simulated tumor growth delay against AUC for Drug A has a slope of
  0.00114 mL/ng (paper's regression: 0.0012).

#### A likely explanation for some of the error: dose timing

I moved all doses of each treated arm between 1 day earlier and 1.5 days later,
in 0.25-day steps. For four arms, starting 0.5 days later removes most of the
error:

| Arm | RMSE, nominal days (g) | RMSE, 0.5 day later (g) |
|---|---|---|
| Drug B bolus 15 mg/kg | 0.204 | 0.021 |
| Drug B bolus 30 mg/kg | 0.309 | 0.024 |
| Paclitaxel experiment 1 (Day 13 start) | 0.246 | 0.032 |
| 5-FU experiment 2 | 0.098 | 0.032 |

This was found by scanning. It is **not confirmed**: the paper gives dose days
but no time of day, and I found nothing in it that states a half-day
convention. It also does not hold everywhere. Once-daily Drug A, both Drug B
infusions and 5-FU experiment 1 fit best with no shift. All results here
therefore use the nominal days, and no offset is chosen per arm.

CPT-11 remains unexplained: its error (0.092 and 0.126 g) hardly changes with
dose timing. Its points start on Day 23, ten days after the dose. They constrain
k1 only moderately: halving k1 raises the errors to 0.126 and 0.172 g.

Full tables: [results/paper_comparison.md](results/paper_comparison.md).

### Inconsistencies found in the paper

| Issue | Evidence | What this code does |
|---|---|---|
| Paclitaxel start days appear swapped between experiments | With Table 2 parameters, Fig. 7 is matched when experiment 1 starts on Day 13 and experiment 2 on Day 8 (RMSE 0.25 and 0.06 g). As written in the text: 1.46 and 1.31 g, or 1.427 and 1.428 g with doses 0.5 day later | Uses the assignment that matches the figure |
| Fig. 3 parameters are labelled per day | As printed the control tumor barely grows. Read as per hour, the control curve is reproduced (RMSE 0.01 g) | Reproduces the control curve only |
| Paclitaxel peak concentration | Text says about 110 µg/mL; the reported V1 gives 37 µg/mL. Clearance does match | Uses the reported PK parameters |
| Drug B V1 unit | Printed as mL/kg; the reported clearance requires L/kg | Uses L/kg |
| Tumor weight at treatment start | Text says about 0.2 g on Day 8; Table 2 parameters give 0.4-0.5 g | Uses Table 2 |

### Sensitivity

![Sobol indices](results/sensitivity_sobol.png)

Global (Sobol) total indices:

- Tumor weight on Day 33 depends most on the growth rate λ0 (0.497), then λ1
  (0.188).
- Growth delay (TEI) depends most on exposure and potency: V1 (0.302),
  k10 (0.293), k2 (0.275), then λ0 (0.254). The first three have overlapping
  intervals, so their order is not resolved.
- k2, V1 and k10 act almost as one factor, k2/(V1·k10), which sets potency
  times AUC. Varied together, their total index is 0.844 for growth delay and
  0.401 for Day 33 weight.
- k1, w0, k12 and k21 matter little for either output in this scenario.

**The local analysis ranks Day 33 weight differently:** λ1 comes first
(normalized coefficient 0.939, against 0.643 for λ0), while λ0 comes first
globally. A local coefficient is the slope at the base values only. The effect of
λ1 is nearly linear over ±30 % (weight 3.03 to 5.51 g). The effect of λ0 is not:
lowering it by 30 % drops the weight to 1.12 g, while raising it by 30 % leaves
it near 4 g (4.03 g). The global analysis covers that whole range.

These rankings depend on the ±30 % ranges, which are my choice. Details:
[results/sensitivity.md](results/sensitivity.md).

### Dosing schedules

![Virtual population](results/population.png)

**Equal total dose, 660 mg/kg: differences within the same animal**

| Comparison | Gain in TEI, days: median (5th-95th percentile) | Animals gaining > 1 day |
|---|---|---|
| Once daily over three times in 1 day | 0.67 (0.00-6.28) | 47.4 % |
| Once daily over twice daily | 0.63 (0.00-4.70) | 46.7 % |
| Twice daily over three times in 1 day | 0.04 (0.00-1.97) | 21.1 % |

The median within-animal gain from once daily is under one day, far less than
the separate medians further down suggest. Some animals gain much more (95th
percentile 6.28 days).

**Which schedule is best depends on the target weight.** Delay in days for the
typical animal (equal total dose):

| Target weight | Three times in 1 day | Twice daily, 4 days | Once daily, 11 days |
|---|---|---|---|
| 1 g | 9.44 | 9.36 | 7.35 |
| 2 g | 9.53 | 9.53 | 9.65 |
| 4 g | 9.57 | 9.62 | 10.48 |
| 8 g | 9.59 | 9.64 | 10.68 |

- At a 1 g target the once-daily schedule is clearly worst. At 2 g the three are
  nearly equal. Once daily leads only at the higher targets.
- Eq. F predicts no schedule effect, but it assumes exponential growth and is
  asymptotic. With the linear phase removed from the model, the delays at 4 g
  are 9.52, 9.51 and 9.38 days (three times, twice, once daily); with it,
  9.57, 9.62 and 10.48 days.
- The single-day schedule more often shrinks the tumor below its Day 9 weight
  (62.7 % of animals against 15.7 % for once daily). "Better" therefore depends
  on the endpoint.
- The Day 33 comparison also favours later dosing, because less time remains
  for regrowth after the last dose.

**Median of each schedule (5th-95th percentile)**, including the doses as
studied. Differences between these medians are not within-animal gains.

| Schedule | Total mg/kg | TEI at 4 g, days | Weight on Day 33, g |
|---|---|---|---|
| Three times in 1 day | 180 | 3.24 (1.61-6.70) | 6.55 (3.13-11.25) |
| Twice daily, 4 days | 480 | 8.54 (4.40-16.22) | 4.75 (0.61-8.97) |
| Once daily, 11 days | 660 | 13.04 (7.12-22.11) | 3.36 (0.17-6.72) |
| Three times in 1 day | 660 | 10.45 (5.44-21.57) | 4.10 (0.17-8.49) |
| Twice daily, 4 days | 660 | 11.06 (5.88-21.60) | 3.94 (0.17-8.14) |
| Once daily, 11 days | 660 | 13.04 (7.12-22.11) | 3.36 (0.17-6.72) |

As studied, the schedules differ mainly because total dose differs. The
equal-dose arms are extrapolations: 220 mg/kg per administration was never
studied, and toxicity is not modelled. Details:
[results/population.md](results/population.md).

## What the paper does not provide

- Raw tumor weights or plasma concentrations, so nothing is refitted.
- Between-animal variability. Its CVs describe estimation precision.
- The dose and PK behind Fig. 3, so its treated curves are not reproduced.
- Parameters for the control curves of Fig. 5.
- Dosing intervals for the twice and three times daily regimens.

## Assumptions (mine, not the paper's)

1. Twice daily means 12 h apart. For Drug A this is read from the Fig. 10 inset;
   for Drug B it is assumed.
2. Drug A three times daily means 2 h apart (read from the Fig. 10 inset).
3. Each dose is given at the start of its nominal day (Day 13 means t = 13.0).
   The paper gives no time of day. The offset scan above suggests some arms may
   have been simulated about half a day later, but that is unconfirmed.
4. Sensitivity base case, outputs, ±30 % uniform ranges, independent parameters.
5. Population variability: independent log-normal, CV 30 % on k1, k2, λ0, λ1
   and w0, CV 20 % on V1 and k10, none on k12 and k21.
6. The equal-total-dose comparison assumes PK stays linear at higher doses.
7. TEI is measured at a 4 g target (the paper's choice for Drug A) and applied
   to every virtual animal.

## Limitations

- Agreement with the figures checks that the implementation reproduces the
  authors' fits. It is not an independent validation of the model.
- Curves are compared at a few points each, read from images. The limits in the
  paper-agreement tests are regression checks, not evidence of a good fit.
- Parameters are fitted to group averages in particular xenograft experiments.
  They should not be transferred to other cell lines, or to humans.
- Plasma concentration stands in for tumor concentration. CPT-11 is modelled
  with parent drug although SN-38 is the active metabolite.
- Drug effect is linear in concentration, with no saturation, resistance or
  toxicity.
- The virtual population illustrates the method. Its spread reflects assumed
  variability, not measured variability.

## Reference

Simeoni M, Magni P, Cammia C, De Nicolao G, Croci V, Pesenti E, Germani M,
Poggesi I, Rocchetti M. *Cancer Res.* 2004;64(3):1094-1101.
