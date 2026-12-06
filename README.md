# Semi-Batch Reactor Scale-Up and Thermal Safety Analysis

**ENCH 421 Chemical Reaction Engineering, design project. Group G33: Jason Ou, Bella Kim.**
Due Fri Dec 4, 2026, 12:00 noon.

This project takes the exothermic liquid-phase reaction **A + B → C** (rate r = k(T) C_A C_B) from
a 2 L bench reactor to a **1000 L jacketed semi-batch reactor**, where A is charged first and B is fed
in. The work answers four questions:

1. **Model (Parts 3–4).** What do the transient mole, volume and energy balances predict, and can
   we show the numerical solution is correct?
2. **Kinetics (Parts 5–7).** Which bench experiments give the most information about the rate
   constant k_ref, the activation energy E_a and the heat of reaction ΔH_rxn? How precisely do
   five runs pin them down, and does the fitted model predict a held-out run?
3. **Safety (Parts 8–9).** How fast can B be fed before the reactor runs away, and what happens
   if cooling fails part-way through the batch?
4. **Design (Parts 10–12).** Which feed policy, coolant temperature and jacket UA reach the target
   conversion safely, and how robust is that choice to uncertain parameters?

## Status

| Stage | State |
|---|---|
| Model, solver and verification | Done. All 16 verification checks pass (`results/tables/part4_verification_checks.csv`). |
| Pipeline self-test on synthetic data | Done. True parameters recovered inside the 95 % confidence intervals. |
| Bench experiments | **Runs 1–4 received.** Run 4 was a pre-registered blind test (65 °C) and met all 11 criteria; Run 5 not used (stopping rule). |
| Parameter fit | Fit 3 (Runs 1–4). |
| Validation run | Received 2 Dec (V1). Predicted with the submitted Fit 3 parameters, no retuning: RMSE/noise 0.61 to 1.31, abs(bias)/noise at most 0.08, peak error −0.25 K (`results/tables/part7_validation_errors.csv`). |
| Plant, safety and design results | Fit 3. Decided: 92 % in 240 min, installed 672 W/K jacket, 75 °C alarm, 80 °C feed trip. |
| Report | Complete. The submitted report is in `report/`. |

### Current results (Fit 3, Runs 1–4)

| Quantity | Value | Source |
|---|---|---|
| k_ref at 325 K | 0.0388 L/(mol·min), ±0.6 % | `results/tables/part6_fitted_parameters.csv` |
| E_a | 57.8 kJ/mol, ±0.4 % | same |
| ΔH_rxn | −83.4 kJ/mol, ±0.6 % | same |
| Fit quality | s² = 1.001 | `data/processed/fitted_parameters.json` |
| Run 4 blind test | all 11 pre-set criteria met; measured peak 76.45 °C vs 76.62 °C predicted | `results/tables/part7_R4_blind_score.csv` |
| Max safe feed rate (MTSR criterion) | 14.0 L/min | `results/tables/part9_safety_summary.json` |
| Recommended design | staged feed over 99 min, coolant 50 °C, 672 W/K; X_A 0.928, peak 65.7 °C, MTSR 74.6 °C; worst cooling failure 88.8 °C with the 80 °C trip, 103.3 °C without | `results/tables/part10_design_summary.json` |

Every figure and table, with a caption and the report section it belongs to, is listed in
**[results/README.md](results/README.md)**.

## Repository structure

```
.
├── README.md                   this file
├── HOW_TO_RUN.md               install, run, add new data, troubleshoot
├── requirements.txt            Python packages (tested versions)
├── requirements-dev.txt        extra packages for the tests
├── requirements-tested.txt     exact versions that reproduce the results byte for byte
│
├── src/                        the analysis code (one module per step, run in this order)
│   ├── config.py               every constant and engineering DECISION in one place
│   ├── semi_batch_model.py     balances, ODE solver, derived safety quantities
│   ├── parameter_estimation.py weighted nonlinear least squares for k_ref, Ea, dH
│   ├── model_verification.py   checks that the solver solves the equations correctly
│   ├── verification_examples.py  numbers for the hand calculations (Appendix E)
│   ├── experiment_planning.py  D-optimal choice of the next bench runs, stopping rule
│   ├── model_validation.py     predicts held-out runs without retuning
│   ├── plant_simulation.py     1000 L nominal case, bench vs plant
│   ├── safety_analysis.py      max safe feed rate, cooling failure, runaway maps
│   ├── design_optimization.py  design search, sensitivity, Monte Carlo
│   ├── design_scenarios.py     how the design changes with target and batch time
│   ├── results_workbook.py     Excel workbook of every run with live formulas
│   ├── results_pack.py         one document with every figure and table (Word / Google Doc)
│   ├── synthetic_data.py       invented data with known parameters (self-test)
│   ├── run_pipeline.py         runs every step and writes results/README.md
│   └── common.py               data loading, reactor builders, file paths
│
├── data/
│   ├── raw/                    bench data exactly as returned by the TA (never edited)
│   ├── experiments/            runs.csv and validation_runs.csv: conditions of each run
│   ├── processed/              written by the code: fitted parameters, per-run residuals, grids
│   └── synthetic/              self-test data set (raw / experiments / processed)
│
├── results/
│   ├── README.md               index: every figure and table with caption and report part
│   ├── figures/                fig01 ... fig16 (fig13 to fig16 are supporting figures)
│   ├── ENCH421_Results_Pack.docx  every figure and table in one Word document
│   ├── tables/                 part4_ ... part11_ CSV/JSON tables, named by report part, and the Excel workbook
│   └── synthetic_selftest/     the same outputs for the synthetic data (not for the report)
│
├── tests/                      pytest checks (conservation, analytic limits, data layout)
│
├── scripts/
│   └── r4_prediction_view.py   redraws the frozen Run 4 prediction (fig16_R4_prediction); run on its own
│
├── report/
│   ├── ENCH421_Final_Report.pdf  final submission (added at the end)
│   └── drafts/                 Part 4, Part 5 and Appendix E as drafted in Markdown
│
└── docs/
    ├── model_equations.md      every equation the code solves, with the function that computes it
    ├── design_decisions.md     every decision, its value, the reason, and when to revisit
    └── predictions.md          predictions written down before each result was seen
```

## The model in one screen

The code integrates $y(t)=[V,\,N_A,\,N_B,\,N_C,\,T]$ in minutes:

$$\frac{dV}{dt}=q,\qquad \frac{dN_A}{dt}=-rV,\qquad \frac{dN_B}{dt}=q\,C_{Bf}-rV,\qquad \frac{dN_C}{dt}=rV,\qquad rV=k(T)\frac{N_AN_B}{V}$$

$$k(T)=k_{\mathrm{ref}}\exp\left[-\frac{E_a}{R}\left(\frac1T-\frac1{T_{\mathrm{ref}}}\right)\right],\qquad
\frac{dT}{dt}=\frac{q\rho c_p(T_f-T)+(-\Delta H)rV+60\,UA(T_c-T)}{\rho c_pV}$$

The fit finds $\theta=[\ln k_{\mathrm{ref}},E_a,\Delta H]$ by weighted least squares over every run, variable and
sample, with $\mathrm{Cov}(\hat\theta)=s^2(J^{\mathsf T}J)^{-1}$. Safety uses
$\mathrm{MTSR}=T+(-\Delta H)\min(N_A,N_B)/(\rho c_pV)$, the temperature reached if cooling and feed stop now.

Every equation, with the function that computes it, the fitting details, the safety calculations and how
time is solved: **[docs/model_equations.md](docs/model_equations.md)**.

## How the pieces fit together

```
data/raw/ + data/experiments/runs.csv
        │
        ▼
 parameter_estimation ──► data/processed/fitted_parameters.json ──┐
        │                                                         │
        ├─► experiment_planning: which run next? stop yet?        │  every later step
        ├─► model_verification: is the solver right?              │  reads the fitted
        ├─► model_validation: does it predict a new run?          │  parameters
        ▼                                                         │
 plant_simulation ─► safety_analysis ─► design_optimization ◄─────┘
        │
        ▼
 results/figures + results/tables  ─►  results/README.md  ─►  report
```

The same code runs on two data sets. `real` is the bench data. `synthetic` is invented data made
from known parameters: if the fit recovers those parameters, the regression and uncertainty code
work, so it is tested before the real data are trusted to it.

## Quick start

```bash
pip install -r requirements.txt
```

```bash
python src/run_pipeline.py
```

That takes about 4 to 8 minutes and rewrites `results/`. See **[HOW_TO_RUN.md](HOW_TO_RUN.md)** for each
step on its own, adding a new run, and troubleshooting.

## Report map

| Report part | Code | Outputs |
|---|---|---|
| 3 Model development | `semi_batch_model.py`, `config.py` | |
| 4 Numerical implementation and verification | `model_verification.py`, `verification_examples.py` | `part4_verification_checks.csv`, `appendixE_worked_examples.json` |
| 5 Experimental design | `experiment_planning.py` | `part5_candidates_*`, `part5_next_*` |
| 6 Parameter estimation | `parameter_estimation.py` | fig01, fig02, `part6_fitted_parameters.csv`, `part6_parameter_correlation.csv` |
| 7 Validation | `model_validation.py` | fig03, `part7_validation_errors.csv` |
| 8 Full-scale nominal operation | `plant_simulation.py` | fig04, fig05, `part8_nominal_summary.json` |
| 9 Runaway and cooling failure | `safety_analysis.py` | fig06–fig09, `part9_*` |
| 10 Design recommendation | `design_optimization.py`, `design_scenarios.py` | fig10, fig11, `part10_*` |
| 11 Sensitivity and robustness | `design_optimization.py` | fig12, `part11_sensitivity.csv` |
| Appendix A Code and how to run | this repository | `HOW_TO_RUN.md` |
| Appendix C Experimental requests and raw data | `results_workbook.py` | `data/raw/`, `data/experiments/` |

## Use of AI tools

The course allows AI tools to help with code and with checking reasoning. The analysis,
interpretation and engineering decisions are the group's own. AI use is logged and the log is
included as Appendix B of the report.
