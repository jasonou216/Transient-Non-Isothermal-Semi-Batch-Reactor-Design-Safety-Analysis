# Prediction log

One line per prediction, written **before** the result is seen. Wrong predictions are the useful ones.
The model's own prediction is frozen by code (`python src/model_validation.py --predict <run>`) and
committed before the data arrive; the git commit time is the proof.

| Date (UTC) | What is about to be computed | Model prediction (frozen file) | My prediction (student, own words) | Outcome | What I learned |
|---|---|---|---|---|---|
| 2026-11-30 | Run 4 blind test: T0 = Tc = 65 °C, 0.08 L/min for 12.5 min, 150 min | Peak 76.6 °C at 15.1 min (95 % band 76.5 to 76.7 °C); X_A 0.951; C_C(150 min) 1.267 mol/L. Pass criteria: RMSE/noise ≤ 1.5, abs(bias)/noise ≤ 0.5 per variable; peak error ≤ 1.0 K; run-alone k within 2 % of the frozen Arrhenius line and abs(z) ≤ 2 (`results/tables/part5_R4_blind_prediction.json`) | (Jason, verbatim) 1. measured peaks in R1-R3 sit slightly above the model peak (likely noise, but slightly above), so R4's measured peak is expected slightly above 76.6 C. 2. looking at how previous runs sit closely next to arrhenius line, i assume run 4 might stay consistent. 3. I predict criterias will all be met, since the predicted max is still far away from alarm and limit temperatures | All 11 criteria met (`results/tables/part7_R4_blind_score.csv`): measured peak 76.45 C vs 76.62 C predicted (0.17 K below); run-alone k 0.07 % from the frozen line (z +0.09); RMSE/noise 0.36 to 1.03, abs(bias)/noise 0.04 to 0.12. | |
