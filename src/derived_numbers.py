"""Report numbers that are derived from the model rather than read off an existing table.

Each value here was previously interpolated by hand or computed in a one-off check. This
module computes them with the same model and saves them, so every number in the report
cites a results file (CLAUDE.md section 6). No new analysis: same model, same criteria.

    results/tables/report_derived_numbers.json

    python src/derived_numbers.py --dataset real|synthetic
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.optimize import brentq

import config as C
from common import (
    bench_reactor,
    full_reactor,
    full_V_B,
    kin_from_theta,
    load_fit,
    load_runs,
    save_json,
    table_path,
)
from design_optimization import evaluate, reactor_for
from safety_analysis import T_SAFE_FAIL, T_SAFE_NORMAL
from semi_batch_model import constant_feed, metrics, simulate

R = 8.314
TC_DESIGN = 323.15
SUBMITTED = "submitted_parameters_fit3.json"


def k_of(kin, T):
    return kin.k_ref * np.exp(-kin.Ea / R * (1.0 / T - 1.0 / kin.T_ref))


def const_feed_metrics(kin, t_feed, Tc):
    rx = full_reactor(feed=constant_feed(full_V_B(), t_feed), T0=Tc, Tc=Tc)
    return metrics(simulate(rx, kin, max(C.BATCH_TIME, t_feed + 120), n=500))


def heat_split(df, i):
    r = df.loc[i]
    return dict(
        t_min=r.t,
        T_K=r["T"],
        T_C=r["T"] - 273.15,
        Qrxn_kW=r.Qrxn_W / 1e3,
        Qjac_kW=r.Qjac_W / 1e3,
        Qfeed_kW=r.Qfeed_W / 1e3,
        jacket_share_of_removal=r.Qjac_W / (r.Qjac_W + r.Qfeed_W),
        feed_share_of_removal=r.Qfeed_W / (r.Qjac_W + r.Qfeed_W),
    )


def main(dataset):
    kin, theta, cov, fit = load_fit(dataset)
    out = {"note": "Derived with the current fit; see each block for the case and criterion."}
    des = json.loads(table_path(dataset, "part10_design_summary", "json").read_text())[
        "recommended"
    ]
    UA0 = des["UA_W_K"] / des["UA_factor"]

    # 1. Recommended design: heat balance at the temperature peak and at the peak heat release
    df = simulate(reactor_for(des), kin, C.BATCH_TIME, n=4001)
    out["recommended_design_heat_split"] = {"at_T_peak": heat_split(df, int(df["T"].idxmax())),
                                            "at_Qrxn_peak": heat_split(df, int(df.Qrxn_W.idxmax()))}

    # 2. Constant feed at the 50 C design coolant (T0 = Tc = 50 C, installed UA): max safe feed
    Tc = TC_DESIGN
    tf = brentq(
        lambda t: const_feed_metrics(kin, t, Tc)["MTSR_max"] - T_SAFE_FAIL, 5.0, 200.0, xtol=1e-3
    )
    m_fast = const_feed_metrics(kin, 1.0, Tc)
    scan_q = [5.5, 7.30, 300.0]
    scan = {f"{q:g}": {k: v - 273.15 for k, v in const_feed_metrics(kin, full_V_B() / q, Tc).items()
                       if k in ("T_max", "MTSR_max")} for q in scan_q}
    t_feeds = np.geomspace(1, 400, 50)
    sc = pd.DataFrame([dict(q=full_V_B() / t, **const_feed_metrics(kin, t, Tc)) for t in t_feeds])
    sc["MV"] = np.gradient(sc.T_max.to_numpy(), np.log(sc.q.to_numpy())) / sc.T_max
    i_mv = int(sc.MV.idxmax())
    out["max_safe_feed_at_50C"] = {
        "case": "constant feed of all B, T0 = Tc = 50 C, installed UA",
        "MTSR_criterion_q_Lmin": full_V_B() / tf,
        "MTSR_criterion_min_feed_time_min": tf,
        "MTSR_bound_C": T_SAFE_FAIL - 273.15,
        "T_max_criterion": (
            f"not reached: T_max {m_fast['T_max'] - 273.15:.1f} C at {full_V_B():.0f} L/min "
            f"against {T_SAFE_NORMAL - 273.15:.0f} C"
        ),
        "Morbidelli_Varma_peak_q_Lmin": sc.q[i_mv] if 0 < i_mv < len(sc) - 1 else None,
        "T_max_and_MTSR_C_at_q_Lmin": scan,
    }

    # 3. Recommended design: UA range where it stays safe and meets TARGET_X
    def ev(f):
        return evaluate(kin, dict(des, UA_factor=f))
    f_safe = brentq(lambda f: ev(f)["margin_K"], 0.1, 0.25, xtol=1e-4)
    f_x = brentq(lambda f: ev(f)["XA_end"] - C.TARGET_X, 1.0, 1.5, xtol=1e-4)
    out["recommended_design_UA_range"] = {
        "criterion": "safe = T_max <= T_LIMIT - MARGIN_NORMAL and "
        "MTSR <= T_LIMIT - MARGIN_FAILURE; target X_A >= "
        f"{C.TARGET_X}",
        "UA_installed_W_K": UA0,
        "UA_min_safe_W_K": f_safe * UA0,
        "UA_max_meeting_target_W_K": f_x * UA0,
        "UA_min_as_fraction_of_installed": f_safe,
        "UA_max_as_multiple_of_installed": f_x,
    }

    # 4. Characteristic times and rate-constant ratios
    b, f = C.BENCH, C.FULL
    V_end = f["V0"] + full_V_B()
    V_end_bench = b["V0"] * (1.0 + f["B_to_A"] * b["CA0"] / b["CBf"])      # same B:A as the plant
    out["characteristic_times_min"] = {
        "cooling_bench_end_volume": b["rho"] * b["cp"] * V_end_bench / b["UA"] / 60.0,
        "cooling_plant_end_volume": f["rho"] * f["cp"] * V_end / des["UA_W_K"] / 60.0,
        "end_volume_L": {"bench": V_end_bench, "plant": V_end},
        "reaction_1_over_k_CA0": {
            f"{T - 273.15:.1f} C": 1.0 / (k_of(kin, T) * f["CA0"])
            for T in (298.15, 313.15, 323.15, 338.85)
        },
        "basis": "rho cp V_end / UA (rho kg/L, cp J/(kg K), V L, UA W/K); "
        "1/(k C_A0) with C_A0 = 2 mol/L",
    }
    out["k_ratios"] = {"k(310 K)/k(300 K)": k_of(kin, 310) / k_of(kin, 300),
                       "k(60 C)/k(50 C)": k_of(kin, 333.15) / k_of(kin, 323.15),
                       "k(60 C)/k(25 C)": k_of(kin, 333.15) / k_of(kin, 298.15)}

    # 5. Validation run: C_B error by phase, and C_B RMSE/noise in each fitting run
    #    (submitted parameters)
    sub = C.DATASETS[dataset]["processed"] / SUBMITTED
    if sub.exists():
        fs = json.loads(sub.read_text())
        k_sub, sig = kin_from_theta(np.array(fs["theta"]), fs["T_ref"]), fs["noise_sigma"]["CB"]
        per_run = {}
        for runs in (load_runs(dataset), load_runs(dataset, validation=True)):
            for run in runs:
                d = run["data"]
                at = simulate(
                    bench_reactor(run["cond"]), k_sub, d["t"].max(), t_eval=d["t"].to_numpy()
                )
                e = at.CB.to_numpy() - d.CB.to_numpy()
                per_run[run["run_id"]] = {"CB_RMSE_over_noise": np.sqrt(np.mean(e**2)) / sig}
        out["CB_RMSE_over_noise_per_run"] = per_run
        vruns = load_runs(dataset, validation=True)
        if vruns:
            run = vruns[0]
            d = run["data"]
            at = simulate(bench_reactor(run["cond"]), k_sub, d["t"].max(), t_eval=d["t"].to_numpy())
            e = at.CB.to_numpy() - d.CB.to_numpy()
            t = d.t.to_numpy()
            phases = {}
            for lo, hi in [(0, 16), (16, 40), (40, 100), (100, 1e9)]:
                s = (t >= lo) & (t < hi) if hi < 1e9 else (t >= lo)
                phases[f"{lo}-{'end' if hi >= 1e9 else hi} min"] = {
                    "RMSE_over_noise": np.sqrt(np.mean(e[s] ** 2)) / sig,
                    "bias_over_noise": e[s].mean() / sig,
                    "n": int(s.sum()),
                }
            out["validation_CB_by_phase"] = {
                "run": run["run_id"],
                "phases": phases,
                "lag1_autocorrelation": float(np.corrcoef(e[:-1], e[1:])[0, 1]),
            }

    # 6. Coolant temperature at which the recommended design just reaches TARGET_X (Tc = T0 swept)
    tc_x = brentq(
        lambda tc: evaluate(kin, dict(des, Tc=tc))["XA_end"] - C.TARGET_X, 313.15, 323.15, xtol=1e-3
    )
    out["recommended_design_min_coolant_for_target"] = {"Tc_K": tc_x, "Tc_C": tc_x - 273.15,
                                                        "headroom_below_design_K": TC_DESIGN - tc_x}

    # 7. Ea +/-10 % with k(T_ref) fixed: change in k at the normal and cooling-failure temperatures
    def dk(T):
        return {
            f"Ea {s:+d} %": np.exp(-(s / 100) * kin.Ea / R * (1.0 / T - 1.0 / kin.T_ref)) - 1.0
            for s in (-10, 10)
        }
    rec = json.loads(table_path(dataset, "part10_design_summary", "json").read_text())
    T_hot = [rec["worst_cooling_failure"][c]["T_max"] for c in rec["worst_cooling_failure"]]
    out["Ea_pm10_change_in_k"] = {"T_ref_K": kin.T_ref,
                                  "at_normal_peak_338.86K": dk(338.86),
                                  **{f"at_{T:.1f}K_worst_failure": dk(T) for T in T_hot}}

    # 8. Part 5 batch choice after Run 1: SE of Ea for the top-scoring pair vs the pair requested,
    #    computed with the Fit 1 parameters and noise (frozen copy of the Run-1-only fit)
    f1 = C.DATASETS[dataset]["processed"] / "fitted_parameters_fit1.json"
    if f1.exists():
        from experiment_planning import sensitivities
        d1 = json.loads(f1.read_text())
        th1, Tr1, sg1 = np.array(d1["theta"]), d1["T_ref"], d1["noise_sigma"]
        r1 = [r for r in load_runs(dataset) if r["run_id"] == "R1"][0]
        S = sensitivities(th1, r1["cond"], Tr1, r1["data"]["t"].to_numpy(), sg1)
        F0 = 1e-6 * np.eye(3) + S.T @ S

        def info(T0, t_feed):
            c = dict(T0=T0, q=0.08, t_feed=t_feed, Tc=T0, t_final=150.0)
            S = sensitivities(th1, c, Tr1, np.linspace(0, 150, 150), sg1)
            return S.T @ S
        a, b, c = info(333.15, 12.5), info(333.15, 18.75), info(315.15, 18.75)
        se = {
            k: np.sqrt(np.linalg.inv(F)[1, 1])
            for k, F in [
                ("after_R1_only", F0),
                ("top_pair_333K_333K", F0 + a + b),
                ("requested_pair_333K_315K", F0 + a + c),
            ]
        }
        out["part5_pair_choice_SE_Ea_kJmol"] = se

    path = table_path(dataset, "report_derived_numbers", "json")
    save_json(out, path)
    print(json.dumps(out, indent=1, default=float)[:4000])
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="real", choices=["real", "synthetic"])
    main(ap.parse_args().dataset)
