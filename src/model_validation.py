"""Part B - Validation against the held-out run using the fitted parameters UNCHANGED.

Reports RMSE / bias / max error per variable, T_max and t(T_max) errors, and a 95 %
prediction band from parameter uncertainty (Monte Carlo on the fitted covariance).

    python src/model_validation.py --dataset real|synthetic

Blind test of a new bench run (pre-registered prediction, scored before the run is fitted):

    python src/model_validation.py --predict R4 --T0 338.15 --q 0.08 --t_feed 12.5 \
        --Tc 338.15 --t_final 150
    # after the data file is in data/raw/ and runs.csv:
    python src/model_validation.py --score R4
"""

import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config as C
from common import (
    bench_reactor,
    fig_path,
    kin_from_theta,
    load_fit,
    load_runs,
    mark_feed,
    sample_kinetics,
    save_json,
    table_path,
)
from semi_batch_model import simulate

N_MC = 200
SUBMITTED = "submitted_parameters_fit3.json"  # frozen copy of the parameters sent to the TA


def main(dataset):
    runs = load_runs(dataset, validation=True)
    if not runs:
        print("No validation data yet (released after parameters are submitted).")
        return None
    kin, theta, cov, fit = load_fit(dataset)
    frozen = C.DATASETS[dataset]["processed"] / SUBMITTED
    if frozen.exists():
        # The brief requires the SUBMITTED parameters, unchanged; never a later refit.
        fit = json.loads(frozen.read_text())
        theta, cov = np.array(fit["theta"]), np.array(fit["cov_theta"])
        kin = kin_from_theta(theta, fit["T_ref"])
        print(f"Using the submitted parameters ({SUBMITTED}, runs {', '.join(fit['runs'])}).")
    sig = fit["noise_sigma"]
    samples = sample_kinetics(theta, cov, kin.T_ref, N_MC)
    rows = []
    for run in runs:
        d, cond = run["data"], run["cond"]
        rx = bench_reactor(cond)
        at = simulate(rx, kin, d["t"].max(), t_eval=d["t"].to_numpy())
        for v, unit in [("CA", "mol/L"), ("CB", "mol/L"), ("CC", "mol/L"), ("T", "K")]:
            e = at[v].to_numpy() - d[v].to_numpy()
            rmse = np.sqrt(np.mean(e**2))
            rows.append(dict(run=run["run_id"], variable=v, units=unit, RMSE=rmse, bias=e.mean(),
                             max_abs_error=np.abs(e).max(), noise_sigma=sig[v],
                             RMSE_over_noise=rmse / sig[v], bias_over_noise=e.mean() / sig[v]))
        sim = simulate(rx, kin, d["t"].max())
        i_d, i_m = d["T"].idxmax(), sim["T"].idxmax()
        rows.append(dict(run=run["run_id"], variable="T_max", units="K",
                         RMSE=np.nan, bias=sim["T"][i_m] - d["T"][i_d], max_abs_error=np.nan))
        rows.append(dict(run=run["run_id"], variable="t(T_max)", units="min",
                         RMSE=np.nan, bias=sim["t"][i_m] - d["t"][i_d], max_abs_error=np.nan))

        band = np.array(
            [
                simulate(rx, k, d["t"].max(), t_eval=sim["t"].to_numpy())[
                    ["CA", "CB", "CC", "T"]
                ].to_numpy()
                for k in samples
            ]
        )
        lo, hi = np.percentile(band, 2.5, axis=0), np.percentile(band, 97.5, axis=0)
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8))
        for j, (v, c) in enumerate(zip(["CA", "CB", "CC"], ["C0", "C1", "C2"])):
            a.fill_between(sim["t"], lo[:, j], hi[:, j], color=c, alpha=0.2)
            a.plot(sim["t"], sim[v], color=c, label=f"{v} model")
            a.plot(d["t"], d[v], "o", ms=3, color=c, label=f"{v} data")
        b.fill_between(
            sim["t"], lo[:, 3], hi[:, 3], color="C3", alpha=0.2, label="95 % parameter band"
        )
        b.plot(sim["t"], sim["T"], color="C3", label="model")
        b.plot(d["t"], d["T"], "o", ms=3, color="C3", label="data")
        for ax in (a, b):
            mark_feed(ax, rx.feed)
            ax.set_xlabel("t (min)")
        a.set_ylabel("C (mol/L)")
        b.set_ylabel("T (K)")
        a.legend(fontsize=7, ncol=2)
        b.legend(fontsize=7)
        fig.suptitle(f"Validation run {run['run_id']} - submitted parameters (Fit 3), no retuning")
        fig.savefig(fig_path(dataset, f"fig03_validation_{run['run_id']}"))
        plt.close(fig)
    table = pd.DataFrame(rows)
    table.to_csv(table_path(dataset, "part7_validation_errors"), index=False)
    print(table.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    return table


# ----------------------------------------------------------------------------- blind test
VARS = [("CA", "mol/L"), ("CB", "mol/L"), ("CC", "mol/L"), ("T", "K")]
# Pass criteria, fixed BEFORE the data arrive (saved with the prediction; never edited after).
CRITERIA = dict(rmse_over_sigma_max=1.5, abs_bias_over_sigma_max=0.5, peak_error_K_max=1.0,
                k_ratio_tolerance=0.02, abs_z_max=2.0)


def predict(dataset, run_id, cond, n_points=150):
    """Freeze the current fit's prediction of a run that has not been done yet. Writes the
    trajectory (mean and 95 % parameter band) and a JSON with the parameters, covariance, noise
    levels and pass criteria used, so the score can be computed later without refitting."""
    kin, theta, cov, fit = load_fit(dataset)
    rx = bench_reactor(cond)
    t = np.linspace(0.0, cond["t_final"], n_points)
    sim = simulate(rx, kin, cond["t_final"], t_eval=t)
    band = np.array([simulate(rx, k, cond["t_final"], t_eval=t)[[v for v, _ in VARS]].to_numpy()
                     for k in sample_kinetics(theta, cov, kin.T_ref, N_MC, seed=7)])
    out = pd.DataFrame({"time_min": t})
    for j, (v, _) in enumerate(VARS):
        out[f"{v}_pred"] = sim[v].to_numpy()
        out[f"{v}_lo95"] = np.percentile(band[:, :, j], 2.5, axis=0)
        out[f"{v}_hi95"] = np.percentile(band[:, :, j], 97.5, axis=0)
    out["XA_pred"] = sim["XA"].to_numpy()
    out.to_csv(table_path(dataset, f"part5_{run_id}_blind_prediction"), index=False)
    i = int(sim["T"].idxmax())
    summary = dict(
        run_id=run_id,
        conditions=cond,
        fitted_on=fit["runs"],
        T_ref=fit["T_ref"],
        theta=list(map(float, theta)),
        cov_theta=np.asarray(cov).tolist(),
        noise_sigma=fit["noise_sigma"],
        predicted=dict(
            T_peak_K=float(sim["T"][i]),
            t_peak_min=float(sim["t"][i]),
            T_peak_lo95_K=float(np.percentile(band[:, :, 3].max(axis=1), 2.5)),
            T_peak_hi95_K=float(np.percentile(band[:, :, 3].max(axis=1), 97.5)),
            XA_end=float(sim["XA"].iloc[-1]),
            CC_end_molL=float(sim["CC"].iloc[-1]),
        ),
        criteria=CRITERIA,
    )
    save_json(summary, table_path(dataset, f"part5_{run_id}_blind_prediction", "json"))
    print(json.dumps(summary["predicted"], indent=1))
    return summary


def score(dataset, run_id):
    """Score a run against its frozen prediction (parameters as they were when predicted)."""
    pf = table_path(dataset, f"part5_{run_id}_blind_prediction", "json")
    if not pf.exists():
        print(f"No frozen prediction for {run_id}: run --predict {run_id} before the data arrive.")
        return None
    pred = json.loads(pf.read_text())
    runs = [r for r in load_runs(dataset) if r["run_id"] == run_id]
    if not runs:
        print(
            f"No data for {run_id} yet: add the file to data/raw/ and the row to "
            "data/experiments/runs.csv."
        )
        return None
    run, crit, sig = runs[0], pred["criteria"], pred["noise_sigma"]
    theta = np.array(pred["theta"])
    kin = kin_from_theta(theta, pred["T_ref"])
    d = run["data"]
    sim = simulate(bench_reactor(run["cond"]), kin, d["t"].max(), t_eval=d["t"].to_numpy())
    rows = []
    for v, unit in VARS:
        e = sim[v].to_numpy() - d[v].to_numpy()
        rmse, bias = float(np.sqrt(np.mean(e ** 2))), float(e.mean())
        rows.append(
            dict(
                check=f"{v}: RMSE / noise",
                value=rmse / sig[v],
                limit=crit["rmse_over_sigma_max"],
                passed=rmse / sig[v] <= crit["rmse_over_sigma_max"],
                detail=f"RMSE {rmse:.4g} {unit}",
            )
        )
        rows.append(
            dict(
                check=f"{v}: |bias| / noise",
                value=abs(bias) / sig[v],
                limit=crit["abs_bias_over_sigma_max"],
                passed=abs(bias) / sig[v] <= crit["abs_bias_over_sigma_max"],
                detail=f"bias {bias:+.4g} {unit}",
            )
        )
    peak_err = float(d["T"].max() - pred["predicted"]["T_peak_K"])
    rows.append(
        dict(
            check="peak temperature error (K)",
            value=abs(peak_err),
            limit=crit["peak_error_K_max"],
            passed=abs(peak_err) <= crit["peak_error_K_max"],
            detail=f"measured {d['T'].max() - 273.15:.2f} C, predicted "
                   f"{pred['predicted']['T_peak_K'] - 273.15:.2f} C",
        )
    )
    from parameter_estimation import per_run_k  # same Arrhenius check as Part 6, frozen parameters

    res = dict(theta=theta, cov=np.array(pred["cov_theta"]), T_ref=pred["T_ref"], sig=sig)
    k = per_run_k([run], res).iloc[0]
    rows.append(
        dict(
            check="k (run alone) / k (frozen line)",
            value=abs(k.ratio_run_to_global - 1),
            limit=crit["k_ratio_tolerance"],
            passed=abs(k.ratio_run_to_global - 1) <= crit["k_ratio_tolerance"],
            detail=f"ratio {k.ratio_run_to_global:.4f} at mean T {k.T_mean_K - 273.15:.1f} C",
        )
    )
    rows.append(
        dict(
            check="Arrhenius |z|",
            value=abs(k.z),
            limit=crit["abs_z_max"],
            passed=abs(k.z) <= crit["abs_z_max"],
            detail=f"z {k.z:+.2f}",
        )
    )
    table = pd.DataFrame(rows)
    table.to_csv(table_path(dataset, f"part7_{run_id}_blind_score"), index=False)
    print(table.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    print(f"{run_id} blind test: " + ("ALL CRITERIA MET" if table.passed.all() else
                                       f"{(~table.passed).sum()} criteria NOT met"))

    band = pd.read_csv(table_path(dataset, f"part5_{run_id}_blind_prediction"))
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8))
    for v, c in zip(["CA", "CB", "CC"], ["C0", "C1", "C2"]):
        a.plot(band.time_min, band[f"{v}_pred"], color=c, label=f"{v} predicted")
        a.plot(d["t"], d[v], "o", ms=3, color=c, label=f"{v} measured")
    b.fill_between(
        band.time_min, band.T_lo95, band.T_hi95, color="C3", alpha=0.2, label="95 % parameter band"
    )
    b.plot(band.time_min, band.T_pred, color="C3", label="predicted")
    b.plot(d["t"], d["T"], "o", ms=3, color="C3", label="measured")
    for ax in (a, b):
        mark_feed(ax, bench_reactor(run["cond"]).feed)
        ax.set_xlabel("t (min)")
    a.set_ylabel("C (mol/L)")
    b.set_ylabel("T (K)")
    a.legend(fontsize=7, ncol=2)
    b.legend(fontsize=7)
    fig.suptitle(
        f"{run_id} blind test: prediction frozen from the fit on {', '.join(pred['fitted_on'])}"
    )
    fig.savefig(fig_path(dataset, f"fig16_{run_id}_blind_test"))
    plt.close(fig)
    return table


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="real", choices=["real", "synthetic"])
    ap.add_argument(
        "--predict", help="run id to predict blind (needs --T0 --q --t_feed --Tc --t_final)"
    )
    ap.add_argument("--score", help="run id to score against its frozen prediction")
    for name in ["T0", "q", "t_feed", "Tc", "t_final"]:
        ap.add_argument(f"--{name}", type=float)
    ap.add_argument("--T_feed", type=float, default=C.BENCH["T_feed"])
    ap.add_argument("--n_points", type=int, default=150)
    a = ap.parse_args()
    if a.predict:
        predict(
            a.dataset,
            a.predict,
            dict(T0=a.T0, q=a.q, t_feed=a.t_feed, Tc=a.Tc, t_final=a.t_final, T_feed=a.T_feed),
            a.n_points,
        )
    elif a.score:
        score(a.dataset, a.score)
    else:
        main(a.dataset)
