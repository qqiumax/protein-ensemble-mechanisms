# Model-derived window residuals predict raw future local backbone flexibility: exploratory pilot (goal round 27, Tier 0)

Date: 2027-01-02. Old corrected ATLAS discovery data only; no new MD/model runs. Features: model-derived temporal residuals E (`ens_resid_z`), A (`slae_angular_resid_z`), C=(E+A)/2, D=E−A in a 20 ns window. Target: raw model-free future flexibility in the NEXT contiguous non-overlapping 20 ns window (W1→W5→W9→W13→W17): per-residue mean over three replicas of raw CA or N/CA/C RMSF about window mean. Baseline = current-window raw flexibility + protein FE. Four transitions ×393 residues =1572 rows with repeated residues/autocorrelation; descriptive exploratory only, not independent protein-level generalization or mechanism. No ENSEMBITS/SLAE outputs used as targets.

## 1. Baseline persistence and raw transition correlation

Rows n=1572. Current raw CA RMSF vs future raw CA RMSF Spearman overall: +0.925; current raw BB vs future BB: +0.927.

## 2. Adding each model-derived temporal residual to current raw flexibility baseline: future_ca_rmsf_A

| Feature added | Baseline R² | +feature R² | ΔR² | feature beta (standardized?) | p HC3 | Baseline LOPO R² | +feature LOPO R² |
|---|---:|---:|---:|---:|---:|---:|---:|
| E | 0.855 | 0.856 | +0.0002 | +0.00597 [-0.0034,+0.01534] | 0.2118 | +0.844 | +0.842 |
| A | 0.855 | 0.856 | +0.0009 | -0.01205 [-0.02323,-0.0008738] | 0.03459 | +0.844 | +0.844 |
| C_shared | 0.855 | 0.856 | +0.0001 | -0.004807 [-0.01764,+0.008028] | 0.4629 | +0.844 | +0.842 |
| D_discord | 0.855 | 0.857 | +0.0013 | +0.01224 [+0.003595,+0.02088] | 0.005521 | +0.844 | +0.845 |
## 2. Adding each model-derived temporal residual to current raw flexibility baseline: future_bb_rmsf_A

| Feature added | Baseline R² | +feature R² | ΔR² | feature beta (standardized?) | p HC3 | Baseline LOPO R² | +feature LOPO R² |
|---|---:|---:|---:|---:|---:|---:|---:|
| E | 0.864 | 0.865 | +0.0002 | +0.00559 [-0.003115,+0.0143] | 0.2082 | +0.854 | +0.851 |
| A | 0.864 | 0.865 | +0.0008 | -0.01136 [-0.02195,-0.0007592] | 0.03569 | +0.854 | +0.854 |
| C_shared | 0.864 | 0.864 | +0.0001 | -0.004557 [-0.01654,+0.007428] | 0.4562 | +0.854 | +0.851 |
| D_discord | 0.864 | 0.866 | +0.0012 | +0.01151 [+0.00329,+0.01973] | 0.006061 | +0.854 | +0.854 |

## 3. Per-transition Spearman of model residuals with future raw CA flexibility and change

| Transition | n | E→futureCA | A→futureCA | C→futureCA | D→futureCA | E→ΔCA | A→ΔCA | C→ΔCA | D→ΔCA |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| W1→W5 | 393 | -0.029 | +0.013 | -0.005 | -0.009 | -0.066 | -0.043 | -0.071 | +0.013 |
| W5→W9 | 393 | -0.000 | +0.098 | +0.066 | -0.045 | +0.124 | +0.090 | +0.137 | +0.051 |
| W9→W13 | 393 | -0.053 | +0.038 | -0.016 | -0.026 | +0.028 | -0.070 | -0.037 | +0.085 |
| W13→W17 | 393 | -0.068 | +0.021 | -0.043 | -0.056 | -0.046 | -0.106 | -0.096 | +0.044 |

## 4. Result and reading (Tier 0 exploratory, negative for this predictive target)

- Current raw flexibility is a very strong persistence baseline: current-to-future raw CA RMSF Spearman +.925 (BB +.927); current raw CA RMSF alone explains future raw CA RMSF R² .855 (protein-level LOPO +.844).
- Adding model-derived temporal residuals gives negligible incremental prediction: for future raw CA RMSF, ΔR² only +.0002(E)/+.0009(A)/+.0001(C)/+.0013(D); protein-level LOPO baseline +.844 → +.842(E)/+.844(A)/+.842(C)/+.845(D). For future raw BB RMSF, ΔR² +.0002/…/+.0012 with LOPO essentially unchanged or slightly lower. D has nominal HC3 p=.0055/.0061 for tiny positive coefficient, but effect magnitude negligible and LOPO gain ≤.001; not interpreted as a finding.
- Per-transition Spearman with future raw CA flexibility or ΔCA is weak and sign-inconsistent (most |ρ|≤.13; e.g. E→futureCA −.029,−.000,−.053,−.068 across W1→W5,…W13→W17). There is no evidence here that model-derived window residuals anticipate next-window raw local flexibility beyond current raw flexibility. The residuals are largely concurrent with flexibility, not a demonstrated anticipatory time-wave predictor for this target.
- This does not refute using model-derived features to predict other external behaviors (regional loop/contact state changes, independent MD events, experimental dynamics/function); it rejects only this simple future-global-flexibility target in discovery data. Repeated residues/transitions are not independent; no external held-out validation. Do not call mechanism.
