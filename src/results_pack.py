"""Build results/ENCH421_Results_Pack.docx: every report figure with its finding caption and the
key tables, in the report's format (Times New Roman, black, bold labels). Upload it to Drive to
open it as a Google Doc. Numbers are read from results/ and data/processed/, never typed in.

    python src/results_pack.py
"""
import json

import numpy as np
import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Inches, Pt

import config as C
from run_pipeline import FIGURES, describe, findings

K = 273.15
D = C.DATASETS["real"]
TAB, FIG = D["results"] / "tables", D["results"] / "figures"


def style(doc):
    st = doc.styles["Normal"]
    st.font.name, st.font.size = "Times New Roman", Pt(10)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")


def para(doc, text, bold=False, size=10, italic=False, align=None):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold, r.italic, r.font.size = bold, italic, Pt(size)
    if align:
        p.alignment = align
    return p


def table(doc, df, caption, source, fmt="{:.4g}"):
    para(doc, caption, bold=True)
    t = doc.add_table(rows=1, cols=len(df.columns))
    t.style = "Table Grid"
    for c, name in zip(t.rows[0].cells, df.columns):
        c.text = ""
        c.paragraphs[0].add_run(str(name)).bold = True
    for _, row in df.iterrows():
        cells = t.add_row().cells
        for c, v in zip(cells, row):
            c.text = fmt.format(v) if isinstance(v, (float, np.floating)) else str(v)
    for row in t.rows:
        for c in row.cells:
            for p in c.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(8.5)
    para(doc, f"Source: {source}", italic=True, size=8)


def eq(doc, latex, note=None):
    """One display equation, rendered with matplotlib mathtext (python-docx cannot write native
    Word equations). note: one plain line under it saying what it is."""
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["mathtext.fontset"] = "cm"
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, f"${latex}$", fontsize=13)
    buf = io.BytesIO()
    fig.savefig(buf, dpi=220, bbox_inches="tight", pad_inches=0.04, facecolor="white")
    plt.close(fig)
    buf.seek(0)
    from PIL import Image
    width_in = Image.open(buf).size[0] / 220 * 0.95        # same scale for every equation
    buf.seek(0)
    doc.add_picture(buf, width=Inches(min(width_in, 6.5)))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    if note:
        para(doc, note, size=9)


EQUATIONS = [
    (
        "1. State and balances (Part A, src/semi_batch_model.py: _rhs)",
        [
            (
                r"y(t)=[\,V,\ N_A,\ N_B,\ N_C,\ T\,]",
                "The solver integrates one state vector: volume (L), moles (mol) and temperature "
                "(K), in minutes.",
            ),
            (
                r"\frac{dV}{dt}=q(t),\quad \frac{dN_A}{dt}=-rV,\quad "
                r"\frac{dN_B}{dt}=q(t)\,C_{Bf}-rV,\quad \frac{dN_C}{dt}=rV",
                "Volume and mole balances: A charged at t = 0, B fed, nothing leaves. Moles, not "
                "concentrations, because V changes.",
            ),
            (
                r"rV=k(T)\,\frac{N_A N_B}{V},\qquad "
                r"k(T)=k_{ref}\,\exp\left[-\frac{E_a}{R}"
                r"\left(\frac{1}{T}-\frac{1}{T_{ref}}\right)\right]",
                "Elementary second-order rate law with Arrhenius temperature dependence about "
                "T_ref.",
            ),
            (
                r"V(t)=V_0+\int_0^t q(s)\,ds,\qquad q=V_B/t_{feed}\ \ \mathrm{for}\ 0\leq "
                r"t<t_{feed},\ \ \mathrm{else}\ 0",
                "Constant feed. The two-stage feed delivers f V_B at q1, then (1 - f) V_B at q2 = "
                "q1 / rho_q. "
                "The interlock sets q = 0 from the moment T reaches T_trip.",
            ),
            (
                r"\frac{dT}{dt}=\frac{q\,\rho c_p\,(T_f-T)+(-\Delta H)\,rV+60\,UA\,(T_c-T)}{\rho "
                r"c_p\,V}",
                "Energy balance: cold feed, reaction heat, jacket. 60 converts UA from J/(s K) to "
                "J/(min K); "
                "rho c_p = 1800 J/(L K). UA = 0 after a cooling failure.",
            ),
        ],
    ),
    (
        "2. Derived quantities (semi_batch_model.py: derived)",
        [
            (
                r"X_A=1-\frac{N_A}{N_{A0}},\quad Q_{rxn}=\frac{(-\Delta H)\,rV}{60},\quad "
                r"Q_{jac}=UA\,(T_c-T),\quad Q_{feed}=\frac{q\,\rho c_p\,(T_f-T)}{60}",
                "Conversion on a moles basis, and the three heat flows in W (positive heats the "
                "reactor).",
            ),
            (
                r"\mathrm{MTSR}(t)=T(t)+\frac{(-\Delta H)\,\mathrm{min}(N_A,N_B)}{\rho c_p\,V}",
                "Temperature reached if cooling and feed stop at t and the limiting reactant in "
                "the vessel reacts "
                "adiabatically: a conditional endpoint, not a trajectory.",
            ),
            (
                r"S(t)=\frac{Q_{rxn}\,E_a/(R\,T^2)}{UA+q\,\rho c_p/60}",
                "Semenov-type ratio: slope of heat generation over slope of heat removal. S > 1 is "
                "locally unstable.",
            ),
        ],
    ),
    (
        "3. Parameter estimation (Part B, src/parameter_estimation.py)",
        [
            (
                r"\theta=[\ln k_{ref},\ E_a,\ \Delta H],\qquad "
                r"e_{jvi}=\frac{y^{model}_{jvi}(t_i;\theta)-y^{data}_{jvi}(t_i)}{\sigma_v}",
                "Weighted residual for run j, variable v in {C_A, C_B, C_C, T}, sample i. T_ref = "
                "mean measured T rounded to 5 K.",
            ),
            (
                r"\hat{\theta}=\mathrm{arg\,min}_\theta\ \Phi(\theta),\qquad "
                r"\Phi=\sum_j\sum_v\sum_i e_{jvi}^2",
                "least_squares from 8 starting points within bounds. Stage 2 resets each sigma_v "
                "to that variable's RMS "
                "residual over all runs and refits.",
            ),
            (
                r"\mathrm{Cov}(\hat{\theta})=s^2\,(J^{T}J)^{-1},\qquad "
                r"s^2=\frac{\Phi(\hat{\theta})}{n-p},\qquad \hat{\theta}_m\pm "
                r"t_{0.975,\,n-p}\sqrt{\mathrm{Cov}_{mm}}",
                "Linearised covariance and t-based 95 % intervals. J by central differences; n = "
                "600 residuals per run "
                "(150 samples x 4 variables), p = 3. s^2 near 1 means a fit to within the noise.",
            ),
            (
                r"\ln k(T)=\ln "
                r"k_{ref}-\frac{1000\,E_a}{R}\left(\frac{1}{T}-\frac{1}{T_{ref}}\right),\qquad "
                r"\mathrm{Var}[\ln k(T)]=g^{T}\,\mathrm{Cov}\,g",
                "k at any temperature with its delta-method uncertainty, g = [1, -(1000/R)(1/T - "
                "1/T_ref), 0]. "
                "Puts fits with different T_ref on one basis (Figure 14 uses 315 K).",
            ),
            (
                r"z_j=\frac{\ln k_j-\ln k(\bar{T}_j)}{\sqrt{se_j^2+se_{global}^2}}",
                "Arrhenius check: k fitted to run j alone at its mean temperature, against the "
                "global line (Figure 13, Table J).",
            ),
        ],
    ),
    (
        "4. Experimental design, validation and safety (Parts B and C)",
        [
            (
                r"S_{im}=\frac{1}{\sigma_i}\frac{\partial y_i}{\partial\theta_m},\qquad "
                r"F=S^{T}S,\qquad "
                r"\mathrm{gain}=\ln\,\mathrm{det}(F_0+S^{T}S)-\ln\,\mathrm{det}\,F_0",
                "D-optimal planning: the next run maximises the gain, subject to predicted T_max "
                "<= 80 C at the fitted E_a "
                "and both ends of its CI.",
            ),
            (
                r"\mathrm{RMSE}_v=\sqrt{\frac{1}{N}\sum_i e_{vi}^2},\qquad "
                r"\mathrm{bias}_v=\frac{1}{N}\sum_i e_{vi}",
                "Validation errors with parameters frozen; 95 % band from 200 draws of theta ~ "
                "N(theta_hat, Cov).",
            ),
            (
                r"\mathrm{safe}\ \Leftrightarrow\ T_{max}\leq 85^\circ C\ \ \mathrm{and}\ \ "
                r"\mathrm{MTSR}_{max}\leq 95^\circ C",
                "Safety criterion. Normal margin = 85 C - T_max; failure margin = 95 C - MTSR_max "
                "(decision D3).",
            ),
            (
                r"s(q)=\frac{d\ln T_{max}}{d\ln q},\qquad \mathrm{TMR}=t(\mathrm{arg\,max}_t\ "
                r"\dot{T})-t_{fail}",
                "Morbidelli-Varma sensitivity (boundary where s peaks) and time to maximum rate "
                "after a cooling failure.",
            ),
        ],
    ),
]


def equations(doc):
    para(doc, "0. Model and calculation method", bold=True, size=12)
    para(
        doc,
        "What the code computes, step by step. Full derivation and notes: docs/model_equations.md. "
        "Time is in minutes, heat rates in W.",
        italic=True,
        size=9,
    )
    for head, items in EQUATIONS:
        para(doc, head, bold=True, size=10)
        for latex, note in items:
            eq(doc, latex, note)
    para(
        doc,
        "How time is solved: the time axis is split at every feed switch and at the failure time, "
        "so q and UA "
        "are constant inside each segment; each segment is solved with LSODA at rtol = atol = "
        "1e-9, and the "
        "interlock is a terminal event that stops the solver exactly at T = T_trip. Output times "
        "only set where "
        "results are recorded: the TA's 150 sample times per run for the fit, 800 for "
        "verification, 300 for the "
        "design grid, 600 to 1200 for figures.",
        size=9,
    )


def figure(doc, n, stem, found):
    path = FIG / f"{stem}.png"
    if not path.exists():
        return n
    doc.add_picture(str(path), width=Inches(6.5))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    part, what = describe(stem, FIGURES)
    p = doc.add_paragraph()
    p.add_run(f"Figure {n} ({part}). ").bold = True
    p.add_run(what + (" " + found[stem] if stem in found else ""))
    para(doc, f"Source: results/figures/{stem}.png", italic=True, size=8)
    return n + 1


def main():
    fit = json.loads((D["processed"] / "fitted_parameters.json").read_text())
    found = findings("real")
    doc = Document()
    style(doc)
    para(doc, "ENCH 421 Design Project, Group G33: Results Pack", bold=True, size=14)
    para(doc, "Jason Ou (30260612), Bella Kim (30246960)")
    fit_no = 1 + sum(m < len(fit["runs"]) for m in C.FIT_MILESTONES)
    para(
        doc,
        f"Parameters: Fit {fit_no}, runs {', '.join(fit['runs'])}. Design settings (group "
        "decisions D1, D2, D4): "
        f"target X_A = {C.TARGET_X} in {C.BATCH_TIME:.0f} min, alarm {C.T_ALARM - K:.0f} C, "
        f"feed trip {C.T_TRIP - K:.0f} C, design at the installed jacket.",
    )
    para(
        doc,
        "Every number below is read from the repository's results files by src/results_pack.py. "
        "The interpretation and discussion are in the report.",
        italic=True,
    )

    equations(doc)
    doc.add_page_break()
    n = 1
    para(doc, "1. Parameter estimation (Parts 5 and 6)", bold=True, size=12)
    h = pd.read_csv(TAB / "part5_fit_history.csv")
    h = h.assign(estimate=h.estimate.map("{:.4g}".format),
                 ci=[f"{a:.4g} to {b:.4g}" for a, b in zip(h.ci95_low, h.ci95_high)],
                 rel=h.rel_95CI_pct.map("{:.2f}".format))
    table(doc, h[["fit", "runs", "parameter", "units", "estimate", "ci", "rel", "s2"]]
          .rename(columns={"ci": "95 % CI", "rel": "95 % CI (+/- %)", "s2": "s^2"}),
          "Table A. Parameter estimates after each refit.", "results/tables/part5_fit_history.csv")
    corr = pd.read_csv(TAB / "part6_parameter_correlation.csv").rename(columns={"Unnamed: 0": ""})
    table(doc, corr, f"Table B. Correlation between the fitted parameters (Fit {fit_no}).",
          "results/tables/part6_parameter_correlation.csv", fmt="{:.3f}")
    pk = pd.read_csv(TAB / "part6_per_run_k.csv")
    pk = pk.assign(
        T_mean_C=pk.T_mean_K - K,
        T_range_C=[f"{a - K:.1f} to {b - K:.1f}" for a, b in zip(pk.T_min_K, pk.T_max_K)],
        k_run_ci=[f"{a:.5f} to {b:.5f}" for a, b in zip(pk.k_run_ci95_low, pk.k_run_ci95_high)],
    )
    table(
        doc,
        pk[
            [
                "run",
                "T_mean_C",
                "T_range_C",
                "k_run",
                "k_run_ci",
                "k_global",
                "ratio_run_to_global",
                "z",
            ]
        ].rename(
            columns={
                "T_mean_C": "mean T (C)",
                "T_range_C": "T range (C)",
                "k_run": "k, this run alone",
                "k_run_ci": "95 % CI",
                "k_global": "k, global fit at mean T",
                "ratio_run_to_global": "ratio",
                "z": "z",
            }
        ),
        "Table J. Arrhenius check: k fitted to each run alone (E_a and dH held at the global fit).",
        "results/tables/part6_per_run_k.csv",
    )
    loo = pd.read_csv(TAB / "part6_leave_one_run_out.csv")
    cols = {
        "left_out": "run left out",
        "k_shift_pct": "k shift (%)",
        "Ea_kJmol": "E_a (kJ/mol)",
        "dH_kJmol": "dH (kJ/mol)",
        "CA_rmse_over_sigma": "C_A RMSE/σ",
        "CB_rmse_over_sigma": "C_B RMSE/σ",
        "CC_rmse_over_sigma": "C_C RMSE/σ",
        "T_rmse_over_sigma": "T RMSE/σ",
        "T_peak_error_K": "peak T error (K)",
    }
    table(
        doc,
        loo[list(cols)].rename(columns=cols),
        "Table K. Leave-one-run-out: refit without each run, then predict the run left out "
        "(errors in units of the full-fit noise σ).",
        "results/tables/part6_leave_one_run_out.csv",
        fmt="{:.3f}",
    )
    bt = pd.read_csv(TAB / "part6_bootstrap.csv")
    bt = bt.assign(
        linear_ci=[f"{a:.4g} to {b:.4g}" for a, b in zip(bt.linear_ci95_low, bt.linear_ci95_high)],
        boot_ci=[f"{a:.4g} to {b:.4g}" for a, b in zip(bt.boot_ci95_low, bt.boot_ci95_high)],
    )
    bt_cols = {
        "parameter": "parameter",
        "units": "units",
        "estimate": "estimate",
        "linear_ci": "linearised 95 % CI",
        "boot_ci": "bootstrap 95 % CI",
        "se_ratio_boot_to_linear": "SE ratio (boot/linear)",
        "n_converged": "refits converged",
    }
    table(
        doc,
        bt[list(bt_cols)].rename(columns=bt_cols),
        f"Table L. Moving-block residual bootstrap ({C.BOOT_N} refits, blocks of "
        f"{C.BOOT_BLOCK} samples) against the linearised 95 % CIs.",
        "results/tables/part6_bootstrap.csv",
    )
    for s in [
        "fig01_fit_runs",
        "fig02_fit_residuals",
        "fig13_arrhenius",
        "fig14_parameter_history",
        "fig15_kinetics_along_runs",
    ]:
        n = figure(doc, n, s, found)

    para(doc, "2. Verification (Part 4)", bold=True, size=12)
    v = pd.read_csv(TAB / "part4_verification_checks.csv")
    v = v.assign(value=v.value.map("{:.1e}".format), tolerance=v.tolerance.map("{:.0e}".format),
                 passed=v.passed.map({True: "pass", False: "FAIL"}))
    table(
        doc,
        v,
        f"Table C. Verification checks (Fit {fit_no} parameters).",
        "results/tables/part4_verification_checks.csv",
    )

    para(doc, "3. Full-scale nominal operation (Part 8)", bold=True, size=12)
    s8 = json.loads((TAB / "part8_nominal_summary.json").read_text())
    rows = [
        (
            "X_A at end of batch",
            s8["full_scale"]["XA_end"],
            s8["bench_same_schedule"]["XA_end"],
            "-",
        ),
        (
            "Peak temperature",
            s8["full_scale"]["T_max"] - K,
            s8["bench_same_schedule"]["T_max"] - K,
            "C",
        ),
        (
            "Highest MTSR",
            s8["full_scale"]["MTSR_max"] - K,
            s8["bench_same_schedule"]["MTSR_max"] - K,
            "C",
        ),
        (
            "Peak heat release",
            s8["full_scale"]["Qrxn_max_W"],
            s8["bench_same_schedule"]["Qrxn_max_W"],
            "W",
        ),
        ("UA per litre", s8["UA_per_V_full_W_KL"], s8["UA_per_V_bench_W_KL"], "W/(K L)"),
    ]
    table(
        doc,
        pd.DataFrame(rows, columns=["quantity", "1000 L plant", "bench, same schedule", "units"]),
        "Table D. Nominal case: plant against bench.",
        "results/tables/part8_nominal_summary.json",
    )
    for s in ["fig04_plant_nominal_profiles", "fig05_bench_vs_plant"]:
        n = figure(doc, n, s, found)

    para(doc, "4. Runaway and cooling failure (Part 9)", bold=True, size=12)
    s9 = json.loads((TAB / "part9_safety_summary.json").read_text())
    q = s9["max_safe_feed_rate_Lmin"]
    rows = [
        (
            k,
            "not reached" if v is None else v,
            "not reached" if v is None else s9["max_safe_feed_min_time_min"][k],
        )
        for k, v in q.items()
    ]
    table(
        doc,
        pd.DataFrame(rows, columns=["criterion", "max feed rate (L/min)", "min feed time (min)"]),
        "Table E. Maximum safe feed rate by criterion (nominal case).",
        "results/tables/part9_safety_summary.json",
    )
    for k, note in s9.get("not_limiting_in_scan", {}).items():
        para(doc, f"{k}: {note}.", italic=True, size=8.5)
    rows = [
        (c, v["t_fail"], v["T_at_fail"] - K, v["MTSR_at_fail"] - K, v["T_max"] - K, v["TMR_min"])
        for c, v in s9["cooling_failure_nominal"].items()
    ]
    table(
        doc,
        pd.DataFrame(
            rows,
            columns=[
                "case",
                "worst failure time (min)",
                "T at failure (C)",
                "MTSR at failure (C)",
                "peak after failure (C)",
                "time to peak rate (min)",
            ],
        ),
        "Table F. Worst cooling failure, nominal case.",
        "results/tables/part9_safety_summary.json",
    )
    for s in [
        "fig06_feed_rate_scan",
        "fig07_cooling_failure",
        "fig08_runaway_map_q_vs_UA",
        "fig09_runaway_map_q_vs_Tc",
    ]:
        n = figure(doc, n, s, found)

    para(doc, "5. Design recommendation (Parts 10 and 12)", bold=True, size=12)
    sc = pd.read_csv(TAB / "part10_design_scenarios.csv")
    sc = sc[
        [
            "target_X",
            "batch_min",
            "policy",
            "t_feed_min",
            "Tc_C",
            "UA_W_K",
            "X_A",
            "T_peak_C",
            "MTSR_max_C",
            "margin_K",
            "P_unsafe",
            "X_A_p05",
        ]
    ]
    table(
        doc,
        sc.rename(
            columns={"margin_K": "margin (K)", "P_unsafe": "P(unsafe)", "X_A_p05": "X_A 5th pct"}
        ),
        "Table G. Best design for each conversion target and batch time (installed jacket).",
        "results/tables/part10_design_scenarios.csv",
    )
    tr = pd.read_csv(TAB / "part10_trip_sweep.csv")
    tr = tr[
        [
            "target_X",
            "batch_min",
            "normal_peak_C",
            "trip_C",
            "nuisance_trip",
            "worst_failure_peak_C",
            "max_heating_rate_K_min",
        ]
    ]
    table(
        doc,
        tr,
        "Table H. Feed-trip setting against nuisance trips and the worst cooling-failure peak.",
        "results/tables/part10_trip_sweep.csv",
    )
    mu = json.loads((TAB / "part10_design_summary.json").read_text()).get("min_UA_meeting_target")
    if mu and mu.get("UA_W_K") is not None:
        para(
            doc,
            "Smallest jacket UA on the grid at which a safe design still meets X_A = "
            f"{C.TARGET_X}: "
            f"{mu['UA_W_K']:.1f} W/K ({mu['UA_factor']:.2f} x the installed jacket)"
            + (" (at the grid edge: an upper bound only)." if mu["at_grid_edge"] else "."),
            size=9,
        )
    for s in ["fig10_conversion_vs_UA", "fig11_recommended_design"]:
        n = figure(doc, n, s, found)

    para(doc, "6. Sensitivity and robustness (Part 11)", bold=True, size=12)
    se = pd.read_csv(TAB / "part11_sensitivity.csv")
    se = se.assign(fixed_Tmax=se.fixed_Tmax - K, fixed_MTSR=se.fixed_MTSR - K)
    table(
        doc,
        se[
            [
                "case",
                "fixed_XA",
                "fixed_Tmax",
                "fixed_MTSR",
                "fixed_margin_K",
                "fixed_safe",
                "reopt_meets_target",
            ]
        ].rename(
            columns={
                "fixed_XA": "X_A",
                "fixed_Tmax": "peak (C)",
                "fixed_MTSR": "MTSR (C)",
                "fixed_margin_K": "margin (K)",
                "fixed_safe": "safe",
                "reopt_meets_target": "re-optimised meets target",
            }
        ),
        "Table I. Recommended design under perturbed parameters (design held fixed).",
        "results/tables/part11_sensitivity.csv",
    )
    n = figure(doc, n, "fig12_monte_carlo", found)

    out = D["results"] / "ENCH421_Results_Pack.docx"
    doc.save(out)
    print("saved", out)


if __name__ == "__main__":
    main()
