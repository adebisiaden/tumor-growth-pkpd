# Tumor growth inhibition PK-PD model

A Python implementation of the model in Simeoni et al., "Predictive
pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft
models after administration of anticancer agents", *Cancer Research* 2004;
64(3):1094-1101, with sensitivity analyses and a virtual population comparison
of dosing schedules.

This is an independent re-implementation for learning purposes. It is not
affiliated with the authors. The paper is not included.

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pytest                # tests
python run_all.py     # regenerates everything in results/
```

| Path | Contents |
|---|---|
| `tgi/parameters.py` | Parameter values and dosing regimens |
| `tgi/pk.py` | Two-compartment PK (analytical, bolus and infusion) |
| `tgi/pd.py` | Tumor growth inhibition ODEs and secondary parameters |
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
by their order in the figure, not by closeness to the simulation. Expect a
reading error of a few pixels.

**Sensitivity.** Drug A, 60 mg/kg once daily for 11 days. Local: central
differences, ±1 %. Global: Sobol indices (Saltelli sampling, n = 1024, seeded
bootstrap 95 % intervals), all nine parameters uniform within ±30 %.

**Virtual population.** 2000 animals, each given all three Drug A schedules,
once with the doses as studied and once with equal total dose.

## Results

### Agreement with the paper

![Simulations against the paper's curves](results/paper_overlay.png)

- Across the fitted curves of Figs. 6-10, 12 and 13, root-mean-square error is
  between 0.01 and 0.34 g. The largest errors are for Drug B bolus treatment
  (0.23 and 0.34 g) and one paclitaxel arm (0.22 g). I have not identified why.
- Drug A's three-times-daily and twice-daily arms, which the paper predicted
  from the other schedule, are reproduced to about 0.1 g.
- The Drug B infusion steady state is 2082 ng/mL (paper observed 2085), and the
  threshold concentration is 1069 ng/mL (paper: about 1100).
- Simulated tumor growth delay against AUC for Drug A has a slope of
  0.00114 mL/ng (paper's regression: 0.0012).

Full tables: [results/paper_comparison.md](results/paper_comparison.md).

### Inconsistencies found in the paper

| Issue | Evidence | What this code does |
|---|---|---|
| Paclitaxel start days appear swapped between experiments | With Table 2 parameters, Fig. 7 is matched when experiment 1 starts on Day 13 and experiment 2 on Day 8 (RMSE 0.22 and 0.05 g). As written in the text: 1.20 and 1.12 g | Uses the assignment that matches the figure |
| Fig. 3 parameters are labelled per day | As printed the control tumor barely grows. Read as per hour, the control curve is reproduced (RMSE 0.01 g) | Reproduces the control curve only |
| Paclitaxel peak concentration | Text says about 110 µg/mL; the reported V1 gives 37 µg/mL. Clearance does match | Uses the reported PK parameters |
| Drug B V1 unit | Printed as mL/kg; the reported clearance requires L/kg | Uses L/kg |
| Tumor weight at treatment start | Text says about 0.2 g on Day 8; Table 2 parameters give 0.4-0.5 g | Uses Table 2 |

### Sensitivity

![Sobol indices](results/sensitivity_sobol.png)

- Tumor weight on Day 33 depends most on the growth rate λ0 (total index 0.50),
  then λ1 (0.19).
- Growth delay (TEI) depends most on exposure and potency: V1 (0.30),
  k10 (0.29), k2 (0.28), then λ0 (0.25). The first three have overlapping
  intervals, so their order is not resolved.
- k1, w0, k12 and k21 matter little for either output in this scenario.

These rankings depend on the ±30 % ranges, which are my choice. Details:
[results/sensitivity.md](results/sensitivity.md).

### Dosing schedules

![Virtual population](results/population.png)

Median (5th-95th percentile):

| Schedule | Total mg/kg | TEI, days | Weight on Day 33, g |
|---|---|---|---|
| Three times in 1 day | 180 | 3.2 (1.6-6.7) | 6.6 (3.1-11.3) |
| Twice daily, 4 days | 480 | 8.5 (4.4-16.2) | 4.8 (0.6-9.0) |
| Once daily, 11 days | 660 | 13.0 (7.1-22.1) | 3.4 (0.2-6.7) |
| Three times in 1 day | 660 | 10.5 (5.4-21.6) | 4.1 (0.2-8.5) |
| Twice daily, 4 days | 660 | 11.1 (5.9-21.6) | 3.9 (0.2-8.1) |
| Once daily, 11 days | 660 | 13.0 (7.1-22.1) | 3.4 (0.2-6.7) |

- As studied, the schedules differ mainly because total dose differs.
- At equal total dose the once-daily schedule still gives the longest median
  delay. Eq. F predicts no schedule effect, but it assumes exponential growth.
  With the linear phase removed from the model, the typical animal's delay is
  about 9.4-9.5 days for all three schedules; with it, 9.6, 9.6 and 10.5 days.
- At equal total dose, the single-day schedule more often shrinks the tumor
  below its Day 9 weight (63 % of animals against 16 %). "Better" therefore
  depends on the endpoint.
- The Day 33 comparison also favours later dosing, because less time remains
  for regrowth after the last dose.

The equal-dose arms are extrapolations: 220 mg/kg per administration was never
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
3. Each dose is given exactly at its nominal day, with no delay.
4. Sensitivity base case, outputs, ±30 % uniform ranges, independent parameters.
5. Population variability: independent log-normal, CV 30 % on k1, k2, λ0, λ1
   and w0, CV 20 % on V1 and k10, none on k12 and k21.
6. The equal-total-dose comparison assumes PK stays linear at higher doses.
7. TEI is measured at a 4 g target (the paper's choice for Drug A) and applied
   to every virtual animal.

## Limitations

- Agreement with the figures checks that the implementation reproduces the
  authors' fits. It is not an independent validation of the model.
- Curves are compared at a few points each, read from images.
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
