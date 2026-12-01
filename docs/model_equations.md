# Model equations and calculation method

What the code computes, in equation form, with the function that does each step. The structure
follows the group's walk-through of the code (28 Nov); every equation below was checked against the
function named beside it. Numbers quoted are Fit 3 (Runs 1–4) unless marked and come from `results/`.

Units inside the code: L, mol, min, K, J. Heat rates are reported in W.

---

## 1. State and balances (Part A): `src/semi_batch_model.py: _rhs`

The solver integrates one state vector:

$$y(t) = \big[\,V(t),\ N_A(t),\ N_B(t),\ N_C(t),\ T(t)\,\big]$$

with $t$ in min, $V$ in L, $N_i$ in mol and $T$ in K.

**Mole and volume balances** (A charged at $t=0$, B fed, nothing leaves):

$$\frac{dV}{dt}=q(t),\qquad \frac{dN_A}{dt}=-rV,\qquad \frac{dN_B}{dt}=q(t)\,C_{Bf}-rV,\qquad \frac{dN_C}{dt}=+rV$$

**Rate law** (elementary, second order, $A+B\to C$):

$$rV = k(T)\,\frac{N_A N_B}{V},\qquad k(T)=k_{\mathrm{ref}}\exp\!\left[-\frac{E_a}{R}\left(\frac{1}{T}-\frac{1}{T_{\mathrm{ref}}}\right)\right]$$

The code clips $N_A, N_B \ge 0$ inside the rate, so round-off can never produce a negative rate.

**Why moles, not concentrations.** The volume grows with the feed. A concentration balance would carry a
dilution term, $dC_i/dt = (\ldots) - (q/V)\,C_i$; the mole form keeps the feed term explicit and makes
$N_A + N_C = N_{A0}$ and $N_B + N_C = C_{Bf}\int_0^t q\,ds$ exact identities (verification checks 1–2).

**Feed policies**: `semi_batch_model.py: constant_feed, staged_feed, feed_rate`

Constant feed of all $V_B$ litres over $t_{\mathrm{feed}}$:

$$q(t)=\begin{cases} q_0 = V_B/t_{\mathrm{feed}} & 0\le t<t_{\mathrm{feed}}\\ 0 & t\ge t_{\mathrm{feed}}\end{cases}$$

Two-stage feed (used by the recommended design): stage 1 delivers a fraction $f$ of $V_B$ at $q_1$,
stage 2 the rest at $q_2=q_1/\rho_q$, total time $t_{\mathrm{feed}}$:

$$t_1=t_{\mathrm{feed}}\,\frac{fV_B}{fV_B+\rho_q(1-f)V_B},\qquad q_1=\frac{fV_B}{t_1},\qquad q_2=\frac{(1-f)V_B}{t_{\mathrm{feed}}-t_1}$$

The recommended 92 % design has $f=0.3$, $\rho_q=3$, $t_{\mathrm{feed}}=99$ min.

With the interlock, $q(t)=0$ for $t\ge t_{\mathrm{cut}}$, where $t_{\mathrm{cut}}$ is the first time $T\ge T_{\mathrm{trip}}$.

The volume is the integral of the feed:

$$V(t)=V_0+\int_0^t q(s)\,ds$$

**Energy balance** (constant $\rho$ and $c_p$, so $\sum N_i C_{p,i} = \rho c_p V$):

$$\frac{dT}{dt}=\frac{q(t)\,\rho c_p\,(T_f-T)\;+\;(-\Delta H)\,rV\;+\;60\,UA\,(T_c-T)}{\rho c_p\,V}$$

The three numerator terms are the cold feed (a heat sink while $T>T_f$), the reaction heat, and the
jacket. The factor 60 converts $UA$ from J/(s K) to J/(min K), because the ODE is per minute.
$\rho c_p = 0.90\ \mathrm{kg/L}\times2000\ \mathrm{J/(kg\,K)}=1800\ \mathrm{J/(L\,K)}$.
After a cooling failure at $t_{\mathrm{fail}}$, $UA=0$ for $t\ge t_{\mathrm{fail}}$.

---

## 2. Derived quantities: `semi_batch_model.py: derived`

$$X_A(t)=1-\frac{N_A(t)}{N_{A0}}$$

$$Q_{\mathrm{rxn}}=\frac{(-\Delta H)\,rV}{60},\qquad Q_{\mathrm{jac}}=UA\,(T_c-T),\qquad Q_{\mathrm{feed}}=\frac{q\,\rho c_p\,(T_f-T)}{60}\qquad [\mathrm{W}]$$

**Maximum temperature of the synthesis reaction (Stoessel):**

$$\mathrm{MTSR}(t)=T(t)+\frac{(-\Delta H)\,\min\big(N_A(t),N_B(t)\big)}{\rho c_p\,V(t)}$$

MTSR is a conditional endpoint, not a trajectory: the temperature reached if cooling **and** feed stop at
$t$ and the limiting reactant already in the vessel reacts adiabatically. $T_{\max}$ is with cooling on;
MTSR is with cooling lost. Verification check 8 confirms that an adiabatic simulation started at
$t_{\mathrm{fail}}$ with the feed stopped ends at the MTSR (to $10^{-8}$ K).

**Accumulation:** $\mathrm{acc}(t)=\min(N_A,N_B)/N_{A0}$, the fraction of the charge that could still react.

**Semenov-type ratio** (heat generation slope over heat removal slope):

$$S(t)=\frac{Q_{\mathrm{rxn}}\,E_a/(R\,T^2)}{UA+q\,\rho c_p/60}$$

$S>1$ means a small temperature rise increases heat generation faster than removal (locally unstable).

---

## 3. From run data to three parameters (Part B): `src/parameter_estimation.py`

**Parameters:** $\theta=[\ln k_{\mathrm{ref}},\ E_a,\ \Delta H]$ with $E_a$ and $\Delta H$ in kJ/mol.
$T_{\mathrm{ref}}$ is the mean measured temperature of all runs rounded to 5 K (300 K for Fit 1, 315 K for
Fit 2); centring there reduces the correlation between $\ln k_{\mathrm{ref}}$ and $E_a$.

**Weighted residuals** for run $j$, variable $v\in\{C_A,C_B,C_C,T\}$, sample $i$ (`residuals`):

$$e_{jvi}(\theta)=\frac{y^{\mathrm{model}}_{jvi}(t_i;\theta)-y^{\mathrm{data}}_{jvi}(t_i)}{\sigma_v}$$

The model is simulated at each run's own conditions and evaluated at the TA's sample times $t_i$.

**Fit** (`fit`):

$$\hat\theta=\arg\min_\theta\ \Phi(\theta),\qquad \Phi(\theta)=\sum_j\sum_v\sum_i e_{jvi}^2$$

- `scipy.optimize.least_squares` from 8 starting points ($k\times\{0.3,3\}$ of the prior, $E_a\in\{40,90\}$,
  $\Delta H\in\{-40,-150\}$ kJ/mol), bounds $\ln k\in[-20,10]$, $E_a\in[1,400]$, $\Delta H\in[-1000,200]$.
- Two stages: stage 1 uses guessed $\sigma_v$ (0.05 mol/L, 1 K); then each $\sigma_v$ is set to the RMS
  residual of that variable pooled over all runs, and the fit is repeated from the stage-1 optimum.

**Uncertainty** (`fit`, `report`):

$$\mathrm{Cov}(\hat\theta)=s^2\,(J^{\mathsf T}J)^{-1},\qquad s^2=\frac{\Phi(\hat\theta)}{n-p},\qquad
\hat\theta_m\pm t_{0.975,\,n-p}\sqrt{\mathrm{Cov}_{mm}}$$

$J=\partial e/\partial\theta$ by central differences; $n$ = number of residuals (1800 for Fit 2), $p=3$.
$s^2\approx1$ means the residuals are the size of the noise. The CI on $k_{\mathrm{ref}}$ is
$\exp(\ln k\pm t\cdot\mathrm{se})$.

**k at any temperature, with its uncertainty** (`ln_k_at`, delta method):

$$\ln k(T)=\ln k_{\mathrm{ref}}-\frac{1000\,E_a}{R}\left(\frac1T-\frac1{T_{\mathrm{ref}}}\right),\qquad
\mathrm{Var}\big[\ln k(T)\big]=g^{\mathsf T}\,\mathrm{Cov}\,g,\quad g=\Big[1,\ -\tfrac{1000}{R}\big(\tfrac1T-\tfrac1{T_{\mathrm{ref}}}\big),\ 0\Big]$$

This puts fits with different $T_{\mathrm{ref}}$ on a common basis (fig14 uses 315 K).

**Arrhenius check, run by run** (`per_run_k`): for each run alone, fit only $\ln k_j$ at that run's mean
temperature $\bar T_j$, with $E_a$ and $\Delta H$ held at the global fit, and compare

$$z_j=\frac{\ln k_j-\ln k(\bar T_j)}{\sqrt{\mathrm{se}_j^2+\mathrm{se}^2_{\mathrm{global}}(\bar T_j)}}$$

If one Arrhenius line describes every run, all $|z_j|$ are small.

| Fit | Runs | $E_a$ (kJ/mol) | 95 % CI | $k$ at 315 K | 95 % CI | $s^2$ |
|---|---|---|---|---|---|---|
| Fit 1 | R1 | 47.15 | 24.89 to 69.41 | 0.0161 | 0.0105 to 0.0247 | 1.004 |
| Fit 2 | R1, R2, R3 | 57.70 | 57.42 to 57.98 | 0.01964 | 0.01953 to 0.01976 | 1.002 |

Source: `results/tables/part5_fit_history.csv`. Per-run check: `part6_per_run_k.csv` (all three runs
within 0.3 % of the global line, $|z|\le0.54$). Fit 1's $E_a$ was wide because Run 1 only spans 298–301 K,
so $\ln k$ barely changes with $1/T$.

---

## 4. Experimental design (Part 5): `src/experiment_planning.py`

Scaled output sensitivities at the planned sample times, by central differences:

$$S_{im}=\frac{1}{\sigma_i}\frac{\partial y_i}{\partial\theta_m},\qquad F=S^{\mathsf T}S,\qquad
\mathrm{gain}=\ln\det\big(F_0+S^{\mathsf T}S\big)-\ln\det F_0$$

$F_0$ is the information from the runs already done. The next run (or pair, chosen greedily) maximises
the gain, subject to predicted $T_{\max}\le80\,^\circ$C at the fitted $E_a$ and at both ends of its 95 % CI.

**Stopping rule:** stop when $0.8\le s^2\le1.25$ with no residual trend, and either every 95 % CI is
within ±5 % or the best next batch cuts the largest standard error by less than 10 %.

---

## 5. Validation (Part 7): `src/model_validation.py`

Parameters frozen at $\hat\theta$; for each variable $v$ with errors $e_{vi}=y^{\mathrm{model}}-y^{\mathrm{data}}$:

$$\mathrm{RMSE}_v=\sqrt{\frac1N\sum_i e_{vi}^2},\qquad \mathrm{bias}_v=\frac1N\sum_i e_{vi},\qquad \max_i|e_{vi}|$$

plus the error in peak temperature and its time. The 95 % prediction band is the 2.5–97.5 percentile of
200 simulations with $\theta\sim\mathcal N(\hat\theta,\mathrm{Cov})$.

---

## 6. Safety criteria and calculations (Part C): `src/safety_analysis.py`

**Criterion** (margins as defined in decision D3):

$$\text{safe}\iff T_{\max}\le85\,^\circ\mathrm{C}\ \ \text{and}\ \ \mathrm{MTSR}_{\max}\le95\,^\circ\mathrm{C}$$

$$\text{normal margin}=85\,^\circ\mathrm{C}-T_{\max},\qquad \text{failure margin}=95\,^\circ\mathrm{C}-\mathrm{MTSR}_{\max}$$

**Maximum safe feed rate.** For a constant feed of all $V_B$ over $t_{\mathrm{feed}}$, $q=V_B/t_{\mathrm{feed}}$.
The code scans 50 feed times from 1 to 400 min ($q$ from 300 to 0.75 L/min) and takes the largest $q$ that
passes each criterion. A criterion that passes at every scanned rate is reported as **not reached**,
never as the scan edge (the $T_{\max}$ criterion: 66.9 °C even with all B in 1 min). The MTSR criterion
binds at 14.0 L/min (Fit 3; the crossing is interpolated between scan points).

**Morbidelli–Varma parametric sensitivity:**

$$s(q)=\frac{d\ln T_{\max}}{d\ln q}=\frac{q}{T_{\max}}\frac{dT_{\max}}{dq}$$

computed by finite differences on the scan; the runaway boundary is the $q$ where $s$ peaks (4.15 L/min).
A peak at the edge of the scan is not counted.

**Cooling failure at $t_{\mathrm{fail}}$:** $UA=0$ for $t\ge t_{\mathrm{fail}}$, scanned over 30 failure times
from 0 to 30 min after the feed ends; the worst case is the largest peak. Two cases: the feed continues
(no interlock), or the feed is cut at $T\ge T_{\mathrm{trip}}$ (80 °C). Time to maximum rate:

$$\mathrm{TMR}=t\big(\arg\max_t\dot T\big)-t_{\mathrm{fail}}$$

The interlock lowers the peak but cannot remove the B already in the vessel, which is why the tripped
failure peaks above the trip temperature (88.8 °C for the recommended design, Fit 3; the failure-time scan is refined around the worst time).

---

## 7. Design search (Part D): `src/design_optimization.py`

Grid: feed policy (constant, or two-stage with $f\in\{0.3,0.5,0.7\}$ and $\rho_q=q_1/q_2\in\{1/3,\,3\}$, i.e. slow-then-fast or fast-then-slow) × 12 feed times
(15–200 min) × coolant temperature (30–70 °C) × jacket $UA$ (0.01× to 2× the scaled 672 W/K). Each point
is simulated for the 240 min batch and scored by $X_A(240)$, $T_{\max}$, $\mathrm{MTSR}_{\max}$ and

$$\text{margin}=\min\big(85\,^\circ\mathrm{C}-T_{\max},\ 95\,^\circ\mathrm{C}-\mathrm{MTSR}_{\max}\big)$$

Selection (decision D4): among safe designs with $X_A\ge0.92$ **at the installed jacket**, the largest
margin. Sensitivity holds the design fixed and changes $E_a$ by ±10 % (with $k$ at $T_{\mathrm{ref}}$
fixed) or plant $UA$ by −20 %; the Monte Carlo draws 300 parameter sets from $\mathcal N(\hat\theta,\mathrm{Cov})$.

**Jacket scaling:** $UA = 15\ \mathrm{W/K}\times(V/3\ \mathrm{L})^{2/3}$, giving 672 W/K at 900 L.
Heat release scales with $V$, removal with area $\propto V^{2/3}$, so $UA/V$ falls by $6.7\times$ from
bench (5.0 W/(K L)) to plant (0.75 W/(K L)).

---

## 8. How time is solved: `semi_batch_model.py: simulate`

The time axis is split at every feed switch and at $t_{\mathrm{fail}}$, so $q$ and $UA$ are constant inside
each segment and the solver never steps across a jump. Each segment is solved with `solve_ivp` (LSODA,
switching between stiff and non-stiff methods) at `rtol = atol = 1e-9`. The interlock is a terminal event:
the solver stops exactly where $T=T_{\mathrm{trip}}$, cuts the feed, and restarts.

The output times $t_i$ only set where results are recorded, not the solver's steps:

| Use | Output points |
|---|---|
| Parameter fit | the TA's sample times (150 per run) |
| Verification checks | 800 |
| Design grid | 300 |
| Profiles and figures | 600–1200 |

Recording at different output times on two scipy versions changed the conservation residuals from
$10^{-15}$ to $10^{-10}$ (still $10^4$ below the $10^{-6}$ tolerance), so the report states "below $10^{-9}$".

---

## 9. The chain from data to design

Data (`data/raw/`) → three parameters (`fitted_parameters.json`) → every Part C and D number. After the
fit, the safety and design steps never touch the run data again, so a data-handling error would become a
plant-scale safety number. That is why the fit, its residuals and the Arrhenius check are tested first.
