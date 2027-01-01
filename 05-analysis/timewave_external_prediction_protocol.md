# Temporal-wave external prediction protocol (goal round 28; prespecified draft, not results)

Date: 2027-01-02 overnight. Purpose: allow model-derived temporal signals as predictors of **external protein behavior**, without circularly predicting model outputs. Trigger: user accepts model-derived features if they explain/predict protein behavior; model-free version is optional best-case. The round-27 exploratory target (next-window raw local RMSF) was essentially fully explained by persistence/current raw flexibility; model residuals added negligible prediction. Do not repeat unfocused global-flexibility targets. This document defines better external targets and decision gates before new computation.

## 1. Signal definitions

- Model-derived region time wave: canonical 17-window residual scores E (`ens_resid_z`), A (`slae_angular_resid_z`), C=(E+A)/2, D=E−A; region means over frozen DHFR regions or prespecified structural segments. Discovery data only for hypothesis generation; independent MD for validation.
- Raw model-free control time wave: generic local backbone-neighborhood geometry dispersion (BNGD) per region/window from raw N/CA/C, no ENS/SLAE weights.
- Predictors must be measured up to an earlier cutoff time; targets measured strictly later/held-out trajectory. No target leakage from same frames.

## 2. Target hierarchy (external to model residuals)

### T1 — Independent DHFR temporal envelopes (already frozen; highest validation priority)
- Frozen prediction `DHFR-time-envelopes-v1`: Met20_end22–26 middle elevation then decline; FG_core119–123 late elevation; Cterm142–150 sustained elevation. Primary contrasts fixed in `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json`.
- Formal validator `05-analysis/dhfr_validation/run_frozen_dhfr_validation.py` refuses partial cohorts: completed `done.json status=ok`, complete triples of independent replicas, DCD≥1000 frames, two force fields/conditions, total ≥6–10 replicas per condition per frozen requirements. Six queued seeds = max two 3-replica cohorts; formal sign-flip/Holm needs enough independent cohorts; a single completed seed is **descriptive only**, not confirmation.
- Do not score partial DCD. When first seed finishes, a separately labeled single-trajectory descriptive check of raw phi/psi/contact and model region shapes may be prepared, but it cannot replace formal validation or be called confirmed.
- Prediction use after validation: if region envelopes replicate physically, test whether early region waves predict later raw loop/contact events or independent conditions; mechanism claim still requires perturbation/convergent evidence.

### T2 — Raw regional conformational events within/all-atom trajectories (model-independent targets)
Candidate raw observables computed directly from coordinates (no network outputs):
1. **DHFR loop-contact geometry:** minimum heavy/CA contact distance between Met20-end/other loop and C-terminal region over 1 ns frames; occupancy of specific contacts; transitions between contact states.
2. **Backbone torsion-state changes:** per-region circular mean/variance and transitions of raw φ/ψ in functional loops; dihedral divergence across replicas.
3. **Distal local backbone geometry deformation:** region-level BNGD/raw local-frame change relative to early baseline, separate from global RMSD/Rg.
4. **Hydrogen-bond/contact rewiring:** donor/acceptor or heavy-atom proximity state transitions in raw trajectories (distance-only proxy limitations stated).

Prediction framing: earlier-window model-derived region wave (e.g., Met20 early) predicts later raw distal region event (e.g., FG/Cterm contact/torsion transition) better than current raw state, global RMSD/Rg/drift, local RMSF, historical autocorrelation, and raw early BNGD control. Use non-overlapping windows with a real prediction gap; no overlapping-window leakage.

### T3 — Experimental/functional behavior (gold external validation)
NMR S²/relaxation, HDX, time-resolved dynamics, mutation/fitness/function readouts. Not locally ready; requires separate data scoping/permission. mdCATH multi-domain could test simulation behavior but only as secondary computational validation, not experimental mechanism. Single local mdCATH static BNGD pilot was weak/negative; do not expand blindly.

## 3. Statistical protocol before running

- Freeze predictors, target definitions, cutoffs, regions and metrics in this document/JSON; no reselection on validation.
- Protein/trajectory-level held-out splits (independent seeds/conditions/proteins); residues/windows within one trajectory are not independent replicates.
- Baselines always include raw current/past value of target and global drift metrics (RMSD, Rg, total flexibility); incremental ΔR²/MAE/skill, calibration for probabilities, permutation/block tests, uncertainty. Multiple regions/targets get multiplicity control or are labeled exploratory.
- Report effect sizes/CIs and negative results; no mechanistic wording from temporal precedence alone. Mechanism needs replicated distal sequence plus perturbation/experimental convergence.
- Sensitive to 20ns window overlap: primary temporal prediction uses non-overlapping/gapped windows or independent trajectories; overlapping-window analysis only descriptive.

## 4. Immediate overnight work order

1. Passive monitor external DHFR seed `20271101` until `done.json` exists; if other queued seeds start/finish record status. Never score partial DCD.
2. When valid completed data exist, follow frozen validator exactly for formal cohort; otherwise only explicitly labeled descriptive raw/single-trajectory analysis, no confirmation.
3. Quietly implement raw T2 region-time-series extraction on existing discovery ATLAS all-atom trajectories as a model-free target table; predefine contacts/phi-psi before checking associations. No model introspection, no downloads.
4. Morning brief leads with strongest verified result; if formal validation unavailable, say so plainly and present only validated descriptive/pilot findings.
