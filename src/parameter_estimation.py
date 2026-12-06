"""Part B - Simultaneous nonlinear regression of k_ref, Ea and dH on ALL bench runs.

Method
  * theta = [ln k_ref, Ea (kJ/mol), dH (kJ/mol)]; ln k_ref keeps k > 0 and improves conditioning.
  * T_ref = mean measured temperature (rounded to 5 K) -> weakens the k_ref-Ea correlation.
  * Residuals: every measured C_A, C_B, C_C and T, each divided by that variable's noise sigma
    (weighted least squares = max. likelihood for Gaussian noise). Sigmas are re-estimated from
    the residuals and the fit repeated (two-stage), so concentrations and T are weighted fairly.
  * Several starting points -> guards against local minima.
  * Uncertainty: cov = s^2 (J^T J)^-1 (J by central differences), 95 % CI with Student t;
    the correlation matrix shows identifiability.
  * Robustness checks: leave-one-run-out refits (each run's influence, and the prediction of a
    run the fit has not seen) and a moving-block residual bootstrap (95 % intervals without the
    linearisation), settings BOOT_N, BOOT_BLOCK, BOOT_SEED in config.py.

    python src/parameter_estimation.py --dataset real|synthetic
"""
import argparse
import itertools
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import t as student_t

import config as C
from common import (bench_reactor, fig_path, kin_from_theta, load_runs, mark_feed, processed_path,
                    save_json, table_path)
from semi_batch_model import simulate

VARS = ["CA", "CB", "CC", "T"]


def residuals(theta, runs, T_ref, sig):
    kin = kin_from_theta(theta, T_ref)
    res = []
    for run in runs:
        d = run["data"]
        sim = simulate(bench_reactor(run["cond"]), kin, d["t"].max(), t_eval=d["t"].to_numpy())
        for v in VARS:
            e = (sim[v].to_numpy() - d[v].to_numpy()) / sig[v]
            res.append(e[np.isfinite(e)])
    return np.concatenate(res)


def jacobian(theta, runs, T_ref, sig, rel=1e-4):
    cols = []
    for i in range(len(theta)):
        h = rel * max(abs(theta[i]), 1.0)
        tp, tm = theta.copy(), theta.copy()
        tp[i] += h
        tm[i] -= h
        cols.append((residuals(tp, runs, T_ref, sig) - residuals(tm, runs, T_ref, sig)) / (2 * h))
    return np.column_stack(cols)


def per_var_sigma(theta, runs, T_ref, sig):
    kin = kin_from_theta(theta, T_ref)
    err = {v: [] for v in VARS}
    for run in runs:
        d = run["data"]
        sim = simulate(bench_reactor(run["cond"]), kin, d["t"].max(), t_eval=d["t"].to_numpy())
        for v in VARS:
            err[v].append(sim[v].to_numpy() - d[v].to_numpy())
    return {v: float(np.sqrt(np.nanmean(np.concatenate(err[v]) ** 2))) for v in VARS}


def fit(runs):
    T_ref = 5.0 * round(np.mean(np.concatenate([r["data"]["T"].to_numpy() for r in runs])) / 5.0)
    p = C.PRIOR
    k0 = p["k_ref"] * np.exp(-p["Ea"] / C.R * (1 / T_ref - 1 / p["T_ref"]))
    starts = [np.array([np.log(k0 * fk), ea, dh])
              for fk, ea, dh in itertools.product([0.3, 3.0], [40.0, 90.0], [-40.0, -150.0])]
    bounds = ([-20, 1.0, -1000.0], [10, 400.0, 200.0])
    sig = dict(CA=0.05, CB=0.05, CC=0.05, T=1.0)                    # stage-1 guess
    best = min((least_squares(residuals, x0, args=(runs, T_ref, sig), bounds=bounds,
                              diff_step=1e-5, x_scale=[1, 10, 10]) for x0 in starts),
               key=lambda s: s.cost)
    sig = per_var_sigma(best.x, runs, T_ref, sig)  # stage 2: refit with data-based sigmas
    best = least_squares(residuals, best.x, args=(runs, T_ref, sig), bounds=bounds,
                         diff_step=1e-5, x_scale=[1, 10, 10])
    theta = best.x
    r = residuals(theta, runs, T_ref, sig)
    J = jacobian(theta, runs, T_ref, sig)
    n, npar = r.size, theta.size
    s2 = float(r @ r / (n - npar))
    cov = s2 * np.linalg.inv(J.T @ J)
    return dict(theta=theta, cov=cov, T_ref=T_ref, sig=sig, s2=s2, n=n, dof=n - npar,
                cond_number=float(np.linalg.cond(J.T @ J)), J=J)


def report(res):
    th, cov, dof = res["theta"], res["cov"], res["dof"]
    se = np.sqrt(np.diag(cov))
    tq = student_t.ppf(0.975, dof)
    k = np.exp(th[0])
    rows = [
        dict(
            parameter=f"k_ref @ {res['T_ref']:.0f} K",
            units="L/(mol min)",
            estimate=k,
            std_error=k * se[0],
            ci95_low=np.exp(th[0] - tq * se[0]),
            ci95_high=np.exp(th[0] + tq * se[0]),
        ),
        dict(
            parameter="Ea",
            units="kJ/mol",
            estimate=th[1],
            std_error=se[1],
            ci95_low=th[1] - tq * se[1],
            ci95_high=th[1] + tq * se[1],
        ),
        dict(
            parameter="dH_rxn",
            units="kJ/mol",
            estimate=th[2],
            std_error=se[2],
            ci95_low=th[2] - tq * se[2],
            ci95_high=th[2] + tq * se[2],
        ),
    ]
    table = pd.DataFrame(rows)
    table["rel_95CI_%"] = 100 * tq * np.array([se[0], se[1] / abs(th[1]), se[2] / abs(th[2])])
    corr = cov / np.outer(se, se)
    return table, pd.DataFrame(corr, index=["lnk", "Ea", "dH"], columns=["lnk", "Ea", "dH"])


def plot_runs(runs, kin, dataset):
    n = len(runs)
    fig, axes = plt.subplots(2, n, figsize=(3.2 * n, 5.6), squeeze=False, sharex="col")
    for j, run in enumerate(runs):
        d, cond = run["data"], run["cond"]
        sim = simulate(bench_reactor(cond), kin, d["t"].max())
        a, b = axes[0, j], axes[1, j]
        for v, c in zip(["CA", "CB", "CC"], ["C0", "C1", "C2"]):
            a.plot(d["t"], d[v], "o", ms=3, color=c, label=f"{v} data")
            a.plot(sim["t"], sim[v], "-", color=c)
        b.plot(d["t"], d["T"], "o", ms=3, color="C3")
        b.plot(sim["t"], sim["T"], "-", color="C3")
        for ax in (a, b):
            mark_feed(ax, bench_reactor(cond).feed)
        a.set_title(f"{run['run_id']}: T0={cond['T0']:.0f} K, q={cond['q']} L/min,\n"
                    f"t_feed={cond['t_feed']:.0f} min, Tc={cond['Tc']:.0f} K", fontsize=8)
        b.set_xlabel("t (min)")
    axes[0, 0].set_ylabel("C (mol/L)")
    axes[1, 0].set_ylabel("T (K)")
    axes[0, 0].legend(fontsize=7)
    fig.suptitle("Fitted model (lines) vs bench data (points); dotted = feed stop")
    fig.savefig(fig_path(dataset, "fig01_fit_runs"))
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(13, 3))
    for run in runs:
        d = run["data"]
        sim = simulate(bench_reactor(run["cond"]), kin, d["t"].max(), t_eval=d["t"].to_numpy())
        for ax, v in zip(axes, VARS):
            ax.plot(d["t"], d[v] - sim[v], "o", ms=3, label=run["run_id"])
    for ax, v in zip(axes, VARS):
        ax.axhline(0, color="k", lw=0.8)
        ax.set_title(f"residual {v} (data - model)")
        ax.set_xlabel("t (min)")
    axes[0].legend(fontsize=7)
    fig.savefig(fig_path(dataset, "fig02_fit_residuals"))
    plt.close(fig)


def write_processed_runs(runs, kin, dataset):
    """data/processed/<run>_processed.csv: each measurement next to the fitted model at the same
    time, with the derived quantities (volume, moles, conversion) and the residuals."""
    for run in runs:
        d, rx = run["data"], bench_reactor(run["cond"])
        sim = simulate(rx, kin, d["t"].max(), t_eval=d["t"].to_numpy())
        out = pd.DataFrame({"time_min": d["t"], "V_L": sim["V"].to_numpy()})
        for v, unit in [("CA", "molL"), ("CB", "molL"), ("CC", "molL"), ("T", "K")]:
            out[f"{v}_{unit}_data"] = d[v].to_numpy()
            out[f"{v}_{unit}_model"] = sim[v].to_numpy()
            out[f"{v}_{unit}_residual"] = out[f"{v}_{unit}_data"] - out[f"{v}_{unit}_model"]
        out["XA_data"] = 1 - d["CA"].to_numpy() * out["V_L"] / (rx.CA0 * rx.V0)
        out["XA_model"] = sim["XA"].to_numpy()
        out.to_csv(
            processed_path(dataset, f"{run['run_id']}_processed.csv"),
            index=False,
            float_format="%.6g",
        )


T_COMMON = 315.0   # K, temperature at which k is compared across fits (the Fit 2 reference)


def ln_k_at(res, T):
    """ln k(T) and its standard error from a fit: ln k(T) = ln k_ref - (Ea/R)(1/T - 1/T_ref),
    variance by the delta method, g^T Cov g with g = [1, -(1000/R)(1/T - 1/T_ref), 0]."""
    th, cov = res["theta"], res["cov"]
    a = -1e3 / C.R * (1.0 / np.asarray(T, float) - 1.0 / res["T_ref"])
    lnk = th[0] + a * th[1]
    var = cov[0, 0] + a**2 * cov[1, 1] + 2 * a * cov[0, 1]
    return lnk, np.sqrt(var)


def fit_history(runs, final_res):
    """Refit at each milestone in config.FIT_MILESTONES (plus the full set) so the report can show
    how the estimates and confidence intervals changed as runs were added (part5_fit_history.csv).
    Also returns the fit results themselves, for the plots."""
    sizes = sorted({n for n in C.FIT_MILESTONES if n < len(runs)} | {len(runs)})
    rows, fits = [], []
    for i, n in enumerate(sizes, 1):
        res = final_res if n == len(runs) else fit(runs[:n])
        fits.append((f"Fit {i}", [x["run_id"] for x in runs[:n]], res))
        tab, _ = report(res)
        lnk, se = ln_k_at(res, T_COMMON)
        tq = student_t.ppf(0.975, res["dof"])
        extra = dict(
            parameter=f"k @ {T_COMMON:.0f} K (common T)",
            units="L/(mol min)",
            estimate=np.exp(lnk),
            ci95_low=np.exp(lnk - tq * se),
            ci95_high=np.exp(lnk + tq * se),
            **{"rel_95CI_%": 100 * tq * se},
        )
        for r in [*tab.to_dict("records"), extra]:
            rows.append(
                dict(
                    fit=f"Fit {i}",
                    runs=", ".join(x["run_id"] for x in runs[:n]),
                    n_runs=n,
                    T_ref_K=res["T_ref"],
                    s2=res["s2"],
                    n_obs=res["n"],
                    parameter=r["parameter"],
                    units=r["units"],
                    estimate=r["estimate"],
                    ci95_low=r["ci95_low"],
                    ci95_high=r["ci95_high"],
                    rel_95CI_pct=r["rel_95CI_%"],
                )
            )
    return pd.DataFrame(rows), fits


def per_run_k(runs, res):
    """Arrhenius check: fit ln k for each run on its own (E_a and dH held at the global fit), at the
    run's mean measured temperature. If the Arrhenius form holds, every run's k lies on the global
    line ln k = ln k_ref - (Ea/R)(1/T - 1/T_ref). Written to part6_per_run_k.csv."""
    th, sig = res["theta"], res["sig"]
    rows = []
    for run in runs:
        Tm = float(run["data"]["T"].mean())
        lnk0, se_glob = ln_k_at(res, Tm)
        f = least_squares(
            lambda x: residuals(np.array([x[0], th[1], th[2]]), [run], Tm, sig),
            [lnk0],
            diff_step=1e-5,
        )
        n = f.fun.size
        s2 = float(f.fun @ f.fun / (n - 1))
        se = float(np.sqrt(s2 / (f.jac[:, 0] @ f.jac[:, 0])))
        tq = student_t.ppf(0.975, n - 1)
        rows.append(
            dict(
                run=run["run_id"],
                T_mean_K=Tm,
                T_min_K=float(run["data"]["T"].min()),
                T_max_K=float(run["data"]["T"].max()),
                k_run=float(np.exp(f.x[0])),
                k_run_ci95_low=float(np.exp(f.x[0] - tq * se)),
                k_run_ci95_high=float(np.exp(f.x[0] + tq * se)),
                k_global=float(np.exp(lnk0)),
                ratio_run_to_global=float(np.exp(f.x[0] - lnk0)),
                z=float((f.x[0] - lnk0) / np.hypot(se, se_glob)),
            )
        )
    return pd.DataFrame(rows)


def leave_one_run_out(runs, res):
    """Refit on every subset that leaves one bench run out, then predict the left-out run with
    the subset's parameters. Shows how much each run moves the estimates, and how well the model
    predicts a run it was not fitted to (errors in units of the full-fit noise sigma).
    Written to part6_leave_one_run_out.csv."""
    if len(runs) < 3:
        return pd.DataFrame()
    sig_full = res["sig"]
    lnk_full, _ = ln_k_at(res, res["T_ref"])
    rows = []
    for j, out in enumerate(runs):
        sub = fit([r for i, r in enumerate(runs) if i != j])
        lnk, _ = ln_k_at(sub, res["T_ref"])
        d = out["data"]
        sim = simulate(bench_reactor(out["cond"]), kin_from_theta(sub["theta"], sub["T_ref"]),
                       d["t"].max(), t_eval=d["t"].to_numpy())
        row = dict(
            left_out=out["run_id"],
            fitted_runs=", ".join(r["run_id"] for i, r in enumerate(runs) if i != j),
            T_ref_subset_K=sub["T_ref"],
            s2_subset=sub["s2"],
            k_at_full_Tref=float(np.exp(lnk)),
            k_shift_pct=100 * float(np.exp(lnk - lnk_full) - 1),
            Ea_kJmol=float(sub["theta"][1]),
            Ea_shift_pct=100 * float(sub["theta"][1] / res["theta"][1] - 1),
            dH_kJmol=float(sub["theta"][2]),
            dH_shift_pct=100 * float(sub["theta"][2] / res["theta"][2] - 1),
        )
        for v in VARS:
            e = (sim[v].to_numpy() - d[v].to_numpy()) / sig_full[v]
            e = e[np.isfinite(e)]
            row[f"{v}_rmse_over_sigma"] = float(np.sqrt(np.mean(e**2)))
            row[f"{v}_bias_over_sigma"] = float(np.mean(e))
        row["T_peak_error_K"] = float(sim["T"].max() - d["T"].max())
        rows.append(row)
    return pd.DataFrame(rows)


def bootstrap(runs, res, n_boot=None, block=None, seed=None):
    """Moving-block residual bootstrap. Synthetic data sets are built as the fitted model plus
    residuals resampled in blocks of BOOT_BLOCK consecutive samples (per run and variable, so
    the autocorrelation of the residuals is kept); each is refitted from the fitted parameters
    with T_ref and the noise sigmas held fixed. The 2.5 and 97.5 percentiles give a 95 % interval
    that does not assume the linearisation behind cov = s^2 (J^T J)^-1.
    Returns (summary table, all draws)."""
    n_boot = C.BOOT_N if n_boot is None else n_boot
    block = C.BOOT_BLOCK if block is None else block
    rng = np.random.default_rng(C.BOOT_SEED if seed is None else seed)
    th, T_ref, sig = res["theta"], res["T_ref"], res["sig"]
    kin = kin_from_theta(th, T_ref)
    base = []
    for run in runs:
        d = run["data"]
        sim = simulate(bench_reactor(run["cond"]), kin, d["t"].max(), t_eval=d["t"].to_numpy())
        base.append({v: (sim[v].to_numpy(), d[v].to_numpy() - sim[v].to_numpy()) for v in VARS})
    bounds = ([-20, 1.0, -1000.0], [10, 400.0, 200.0])
    draws = []
    for b in range(n_boot):
        fake = []
        for run, parts in zip(runs, base):
            d = run["data"].copy()
            for v in VARS:
                model, e = parts[v]
                n = e.size
                starts = rng.integers(0, n - block + 1, size=-(-n // block))
                idx = (starts[:, None] + np.arange(block)).ravel()[:n]
                d[v] = model + e[idx]
            fake.append(dict(run, data=d))
        f = least_squares(residuals, th, args=(fake, T_ref, sig), bounds=bounds,
                          diff_step=1e-5, x_scale=[1, 10, 10])
        draws.append(dict(draw=b, lnk_ref=f.x[0], k_ref=float(np.exp(f.x[0])), Ea_kJmol=f.x[1],
                          dH_kJmol=f.x[2], converged=bool(f.success)))
    draws = pd.DataFrame(draws)
    ok = draws[draws.converged]
    se = np.sqrt(np.diag(res["cov"]))
    tq = student_t.ppf(0.975, res["dof"])
    k = float(np.exp(th[0]))
    lin = [(k, k * se[0], np.exp(th[0] - tq * se[0]), np.exp(th[0] + tq * se[0])),
           (th[1], se[1], th[1] - tq * se[1], th[1] + tq * se[1]),
           (th[2], se[2], th[2] - tq * se[2], th[2] + tq * se[2])]
    rows = []
    for (name, units, col), (est, lse, lo, hi) in zip(
        [(f"k_ref @ {T_ref:.0f} K", "L/(mol min)", "k_ref"), ("Ea", "kJ/mol", "Ea_kJmol"),
         ("dH_rxn", "kJ/mol", "dH_kJmol")], lin):
        x = ok[col].to_numpy()
        rows.append(dict(
            parameter=name,
            units=units,
            estimate=float(est),
            linear_se=float(lse),
            linear_ci95_low=float(lo),
            linear_ci95_high=float(hi),
            boot_se=float(np.std(x, ddof=1)),
            boot_ci95_low=float(np.percentile(x, 2.5)),
            boot_ci95_high=float(np.percentile(x, 97.5)),
            boot_mean_minus_estimate=float(np.mean(x) - est),
            se_ratio_boot_to_linear=float(np.std(x, ddof=1) / lse),
            n_boot=int(len(draws)),
            n_converged=int(len(ok)),
            block_length=int(block),
        ))
    return pd.DataFrame(rows), draws


def plot_kinetics(runs, res, fits, prk, dataset):
    """fig13 Arrhenius check, fig14 parameter history, fig15 kinetics along each run."""
    # fig13: ln k against 1000/T, per-run points, global lines with 95 % bands
    Tall = np.concatenate([r["data"]["T"].to_numpy() for r in runs])
    T = np.linspace(Tall.min() - 5, Tall.max() + 5, 100)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for (name, ids, rr), c, ls in zip(fits, ["C7", "C0", "C2", "C3"], ["--", "-", "-.", ":"]):
        lnk, se = ln_k_at(rr, T)
        tq = student_t.ppf(0.975, rr["dof"])
        ax.plot(
            1e3 / T,
            lnk,
            ls,
            color=c,
            label=f"{name} ({', '.join(ids)}): Ea = {rr['theta'][1]:.1f} kJ/mol",
        )
        ax.fill_between(1e3 / T, lnk - tq * se, lnk + tq * se, color=c, alpha=0.15)
    yerr = [
        np.log(prk.k_run) - np.log(prk.k_run_ci95_low),
        np.log(prk.k_run_ci95_high) - np.log(prk.k_run),
    ]
    ax.errorbar(1e3 / prk.T_mean_K, np.log(prk.k_run), yerr=yerr, fmt="ko", ms=5, capsize=3,
                label="each run fitted alone (95 % CI)")
    for _, r in prk.iterrows():
        ax.annotate(f"{r.run} ({r.T_mean_K - 273.15:.0f} C)", (1e3 / r.T_mean_K, np.log(r.k_run)),
                    textcoords="offset points", xytext=(6, -12), fontsize=8)
    ax.set_xlabel("1000 / T (1/K)")
    ax.set_ylabel("ln k  (k in L/(mol min))")
    ax.set_title("Arrhenius check: one straight line through all runs?", fontsize=10)
    ax.legend(fontsize=7)
    fig.savefig(fig_path(dataset, "fig13_arrhenius"))
    plt.close(fig)

    # fig14: estimates and 95 % CIs after each refit
    labels = [f"{n}\n({', '.join(ids)})" for n, ids, _ in fits]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
    for j, (name, ids, rr) in enumerate(fits):
        tab, _ = report(rr)
        tq = student_t.ppf(0.975, rr["dof"])
        lnk, se = ln_k_at(rr, T_COMMON)
        vals = [(np.exp(lnk), np.exp(lnk - tq * se), np.exp(lnk + tq * se))] + \
               [(r.estimate, r.ci95_low, r.ci95_high) for r in tab.itertuples()][1:]
        for a, (est, lo, hi) in zip(ax, vals):
            a.errorbar([j], [est], yerr=[[est - lo], [hi - est]], fmt="o", capsize=5, color="C0")
            a.annotate(
                f"{est:.4g}\n[{lo:.4g}, {hi:.4g}]",
                (j, est),
                textcoords="offset points",
                xytext=(8, 0),
                fontsize=7,
                va="center",
            )
    for a, t in zip(
        ax, [f"k at {T_COMMON:.0f} K (L/(mol min))", "E_a (kJ/mol)", "dH_rxn (kJ/mol)"]
    ):
        a.set_title(t, fontsize=10)
        a.set_xticks(range(len(fits)))
        a.set_xticklabels(labels, fontsize=8)
        a.set_xlim(-0.5, len(fits) - 0.3)
    fig.suptitle("Parameter estimates and 95 % confidence intervals after each refit", fontsize=11)
    fig.subplots_adjust(top=0.82, wspace=0.45)
    fig.savefig(fig_path(dataset, "fig14_parameter_history"))
    plt.close(fig)

    # fig15: what the fitted kinetics do inside each bench run
    kin = kin_from_theta(res["theta"], res["T_ref"])
    fig, ax = plt.subplots(3, len(runs), figsize=(3.6 * len(runs), 8), squeeze=False, sharex="col")
    for j, run in enumerate(runs):
        d, cond = run["data"], run["cond"]
        rx = bench_reactor(cond)
        sim = simulate(rx, kin, d["t"].max(), n=600)
        ax[0, j].plot(sim.t, kin.k(sim["T"]), color="C0")
        ax[0, j].set_title(f"{run['run_id']}: T0 = {cond['T0'] - 273.15:.0f} C", fontsize=9)
        ax[1, j].plot(sim.t, sim.r, color="C3")
        ax[2, j].plot(sim.t, sim.Qrxn_W, label="reaction")
        ax[2, j].plot(sim.t, sim.Qjac_W, label="jacket")
        ax[2, j].plot(sim.t, sim.Qfeed_W, label="cold feed")
        ax[2, j].axhline(0, color="k", lw=0.6)
        ax[2, j].set_xlabel("t (min)")
        for a in ax[:, j]:
            mark_feed(a, rx.feed)
    ax[0, 0].set_ylabel("k(T(t))  (L/(mol min))")
    ax[1, 0].set_ylabel("r = k C_A C_B  (mol/(L min))")
    ax[2, 0].set_ylabel("heat flow (W)")
    ax[2, 0].legend(fontsize=7)
    fig.suptitle("Fitted kinetics inside each bench run (dotted line: feed stops)", fontsize=11)
    fig.savefig(fig_path(dataset, "fig15_kinetics_along_runs"))
    plt.close(fig)


def main(dataset):
    runs = load_runs(dataset)
    if not runs:
        print(f"No data for '{dataset}'.")
        return None
    print(f"Fitting {len(runs)} run(s): {[r['run_id'] for r in runs]}")
    res = fit(runs)
    kin = kin_from_theta(res["theta"], res["T_ref"])
    table, corr = report(res)
    table.to_csv(table_path(dataset, "part6_fitted_parameters"), index=False)
    corr.to_csv(table_path(dataset, "part6_parameter_correlation"))
    save_json(
        dict(
            k_ref=kin.k_ref,
            Ea_kJmol=kin.Ea / 1e3,
            dH_kJmol=kin.dH / 1e3,
            T_ref=res["T_ref"],
            theta=res["theta"],
            cov_theta=res["cov"],
            noise_sigma=res["sig"],
            s2=res["s2"],
            n_obs=res["n"],
            dof=res["dof"],
            JtJ_condition_number=res["cond_number"],
            runs=[r["run_id"] for r in runs],
        ),
        processed_path(dataset, "fitted_parameters.json"),
    )
    plot_runs(runs, kin, dataset)
    hist, fits = fit_history(runs, res)
    hist.to_csv(table_path(dataset, "part5_fit_history"), index=False)
    prk = per_run_k(runs, res)
    prk.to_csv(table_path(dataset, "part6_per_run_k"), index=False)
    plot_kinetics(runs, res, fits, prk, dataset)
    print("Per-run k (Arrhenius check):\n" + prk.round(5).to_string(index=False))
    loo = leave_one_run_out(runs, res)
    if not loo.empty:
        loo.to_csv(table_path(dataset, "part6_leave_one_run_out"), index=False)
        print("Leave-one-run-out:\n" + loo.round(3).to_string(index=False))
    boot, draws = bootstrap(runs, res)
    boot.to_csv(table_path(dataset, "part6_bootstrap"), index=False)
    draws.to_csv(table_path(dataset, "part6_bootstrap_draws"), index=False)
    print("Bootstrap vs linearised 95 % CI:\n"
          + boot.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    write_processed_runs(runs, kin, dataset)
    print(table.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print("Correlation:\n" + corr.round(3).to_string())
    print(f"Noise sigma (from residuals): {res['sig']}")

    truth = C.DATASETS[dataset]["experiments"] / "TRUE_PARAMS.json"
    if truth.exists():                     # synthetic only: did we recover the truth?
        t = json.loads(truth.read_text())
        k_true = t["k_ref"] * np.exp(
            -t["Ea_kJmol"] * 1e3 / C.R * (1 / res["T_ref"] - 1 / t["T_ref"])
        )
        true_vals = [k_true, t["Ea_kJmol"], t["dH_kJmol"]]
        chk = table[["parameter", "estimate", "ci95_low", "ci95_high"]].copy()
        chk["true"] = true_vals
        chk["true_inside_95CI"] = (chk["true"] >= chk["ci95_low"]) & (
            chk["true"] <= chk["ci95_high"]
        )
        chk.to_csv(table_path(dataset, "part6_truth_recovery_selftest"), index=False)
        print("Truth recovery:\n" + chk.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="real", choices=["real", "synthetic"])
    main(ap.parse_args().dataset)
