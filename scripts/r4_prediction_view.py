"""Visuals and tables of the FROZEN Run 4 prediction, for writing the student's own prediction.
Reads only: the frozen prediction files, the Fit 2 parameters stored inside them, and Runs 1-3.
Never reads the Run 4 data file."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config as C
from common import bench_reactor, fig_path, kin_from_theta, load_runs, table_path
from parameter_estimation import ln_k_at
from semi_batch_model import simulate

K = 273.15
pred = json.loads(table_path("real", "part5_R4_blind_prediction", "json").read_text())
band = pd.read_csv(table_path("real", "part5_R4_blind_prediction"))
cond = pred["conditions"]
theta, cov, T_ref = np.array(pred["theta"]), np.array(pred["cov_theta"]), pred["T_ref"]
kin = kin_from_theta(theta, T_ref)
runs = [r for r in load_runs("real") if r["run_id"] in pred["fitted_on"]]      # R1-R3 only
assert [r["run_id"] for r in runs] == pred["fitted_on"]

# --- table 1: predicted state at key times
rx = bench_reactor(cond)
key_t = [0, 5, 12.5, round(pred["predicted"]["t_peak_min"], 1), 30, 60, 100, 150]
sim = simulate(rx, kin, cond["t_final"], t_eval=key_t)
t1 = pd.DataFrame({"t (min)": key_t, "C_A (mol/L)": sim.CA, "C_B (mol/L)": sim.CB, "C_C (mol/L)": sim.CC,
                   "T (C)": sim["T"] - K, "X_A": sim.XA, "k (L/(mol min))": kin.k(sim["T"]),
                   "rate r (mol/(L min))": sim.r})
t1.to_csv(table_path("real", "part5_R4_prediction_key_times"), index=False)

# --- table 2: what the outcome would be if E_a were off (k at T_ref = 315 K held fixed)
rows = []
for f in [-0.10, -0.05, 0.0, 0.05, 0.10]:
    kk = kin.with_(Ea=kin.Ea * (1 + f))
    s = simulate(rx, kk, cond["t_final"], n=600)
    rows.append({"E_a change": f"{100 * f:+.0f} %", "E_a (kJ/mol)": kk.Ea / 1e3, "k at 65 C (L/(mol min))": kk.k(338.15),
                 "peak T (C)": s["T"].max() - K, "time of peak (min)": s.t[s["T"].idxmax()],
                 "X_A at 150 min": s.XA.iloc[-1], "C_C at 150 min (mol/L)": s.CC.iloc[-1]})
t2 = pd.DataFrame(rows)
t2.to_csv(table_path("real", "part5_R4_prediction_Ea_what_if"), index=False)

# --- table 3: Run 4 against the hottest run already measured (R2)
r2 = next(r for r in runs if r["run_id"] == "R2")
d2 = r2["data"]
t3 = pd.DataFrame([
    {"run": "R2 (measured, in the fit)", "T0 = Tc (C)": r2["cond"]["T0"] - K, "feed": "0.08 L/min x 12.5 min",
     "start T (C)": d2["T"].iloc[0] - K, "peak T (C)": d2["T"].max() - K, "rise (K)": d2["T"].max() - d2["T"].iloc[0],
     "X_A at 150 min": float(1 - d2["CA"].iloc[-1] * 3.0 / 4.0)},
    {"run": "R4 (predicted, frozen)", "T0 = Tc (C)": cond["T0"] - K, "feed": "0.08 L/min x 12.5 min",
     "start T (C)": cond["T0"] - K, "peak T (C)": pred["predicted"]["T_peak_K"] - K,
     "rise (K)": pred["predicted"]["T_peak_K"] - cond["T0"], "X_A at 150 min": pred["predicted"]["XA_end"]}])
t3.to_csv(table_path("real", "part5_R4_prediction_vs_R2"), index=False)

# --- figure: four panels
fig, ax = plt.subplots(2, 2, figsize=(12, 8.2))
a = ax[0, 0]
for v, c in zip(["CA", "CB", "CC"], ["C0", "C1", "C2"]):
    a.fill_between(band.time_min, band[f"{v}_lo95"], band[f"{v}_hi95"], color=c, alpha=0.2)
    a.plot(band.time_min, band[f"{v}_pred"], color=c, label=f"{v} predicted")
a.axvline(cond["t_feed"], color="grey", ls=":", lw=1)
a.set(xlabel="t (min)", ylabel="C (mol/L)", title="Run 4 predicted concentrations (dotted: feed stops)")
a.legend(fontsize=8)

a = ax[0, 1]
a.fill_between(band.time_min, band.T_lo95 - K, band.T_hi95 - K, color="C3", alpha=0.25, label="95 % parameter band")
a.plot(band.time_min, band.T_pred - K, color="C3", label="R4 predicted (65 C start)")
a.plot(d2["t"], d2["T"] - K, "o", ms=2.5, color="k", alpha=0.5, label="R2 measured (60 C start, same feed)")
a.axhline(C.PLAN_T_MAX - K, color="r", ls="--", lw=0.8, label="request screen 80 C")
a.axvline(cond["t_feed"], color="grey", ls=":", lw=1)
a.annotate(f"predicted peak {pred['predicted']['T_peak_K'] - K:.1f} C\nat {pred['predicted']['t_peak_min']:.1f} min",
           (pred["predicted"]["t_peak_min"], pred["predicted"]["T_peak_K"] - K), textcoords="offset points",
           xytext=(25, 5), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.6))
a.set(xlabel="t (min)", ylabel="T (C)", title="Run 4 predicted temperature, next to the hottest measured run")
a.legend(fontsize=8)

a = ax[1, 0]
T = np.linspace(295, 380, 200)
lnk, se = ln_k_at(dict(theta=theta, cov=cov, T_ref=T_ref), T)
a.plot(T - K, lnk, color="C0", label="Fit 2 Arrhenius line (95 % band)")
a.fill_between(T - K, lnk - 1.96 * se, lnk + 1.96 * se, color="C0", alpha=0.25)
pk = pd.read_csv(table_path("real", "part6_per_run_k"))
pk = pk[pk.run.isin(pred["fitted_on"])]      # R1-R3 only: the figure shows what was known before Run 4
a.plot(pk.T_mean_K - K, np.log(pk.k_run), "ko", label="R1 to R3, each fitted alone")
for _, r in pk.iterrows():
    a.annotate(r.run, (r.T_mean_K - K, np.log(r.k_run)), textcoords="offset points", xytext=(5, -10), fontsize=8)
a.axvspan(25, 71.3, color="grey", alpha=0.12, label="measured so far (25 to 71.3 C)")
a.axvspan(band.T_pred.min() - K, band.T_pred.max() - K, color="C2", alpha=0.25, label="R4 predicted range")
a.axvspan(88.5, 103.5, color="C3", alpha=0.15, label="cooling-failure peaks used in Part 9")
a.set(xlabel="T (C)", ylabel="ln k  (k in L/(mol min))", title="Where Run 4 sits on the Arrhenius line")
a.legend(fontsize=7, loc="lower right")

a = ax[1, 1]
for _, r in t2.iterrows():
    s = simulate(rx, kin.with_(Ea=r["E_a (kJ/mol)"] * 1e3), cond["t_final"], n=400)
    lw = 2.2 if r["E_a change"] == "+0 %" else 1.0
    a.plot(s.t, s["T"] - K, lw=lw, label=f"E_a {r['E_a change']}: peak {r['peak T (C)']:.1f} C")
a.set_xlim(0, 60)
a.set(xlabel="t (min)", ylabel="T (C)", title="What if E_a were off? (k at 315 K held fixed)")
a.legend(fontsize=8)
fig.suptitle(f"Run 4 blind prediction, frozen from the fit on {', '.join(pred['fitted_on'])} (Run 4 data not used)",
             fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = fig_path("real", "fig16_R4_prediction")
fig.savefig(out)
print(out)
pd.set_option("display.width", 200)
print(t1.round(4).to_string(index=False))
print(t2.round(4).to_string(index=False))
print(t3.round(2).to_string(index=False))
