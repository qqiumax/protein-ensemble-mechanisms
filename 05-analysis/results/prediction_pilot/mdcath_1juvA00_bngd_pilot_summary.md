# Local mdCATH single-domain prediction feasibility pilot: raw BNGD at 320 K → thermal-stress RMSF (goal round 25, model-free)

Date: 2027-01-02. **Single domain `1juvA00` only; within-domain feasibility, not held-out protein generalization and not experimental validation.** Uses only existing local mdCATH HDF5 raw coordinates/RMSF; no ENSEMBITS or SLAE imports/weights, no downloads. BNGD computed standalone from raw backbone N/CA/C across five320 K replicas (frames per replica [430, 450, 450, 440, 440]): K=16 nearest-neighbor relative backbone-frame rotation/translation, own/neighbor dihedral and neighbor geometry dispersion, with total/within/between-replica RMS and ratios. Targets: mdCATH provided RMSF means across five replicas at 348/379 K and changes relative to320 K. Baseline conventional features here are limited to320 K RMSF mean/SD across replicas + DSSP320 fractions; future multi-domain version must add RSA/packing/residue-type/exposure baselines.

## 1. Spearman correlations with targets (n=193 residues, descriptive, spatial autocorrelation ignored)

| Feature | rmsf348 | delta348 | rmsf379 | delta379 | ratio379/320 | rmsf320 basline |
|---|---:|---:|---:|---:|---:|---:|
| bngd_between_rot_rms | +0.357 | +0.066 | +0.235 | -0.135 | -0.279 | +0.362 |
| bngd_within_rot_rms | +0.514 | +0.106 | +0.421 | -0.031 | -0.270 | +0.612 |
| bngd_between_trans_rms | +0.432 | +0.191 | +0.333 | -0.015 | -0.169 | +0.403 |
| bngd_within_trans_rms | +0.546 | +0.281 | +0.507 | +0.144 | -0.066 | +0.547 |
| bngd_between_dih_rms | +0.330 | +0.066 | +0.195 | -0.176 | -0.312 | +0.337 |
| bngd_within_dih_rms | +0.485 | +0.137 | +0.341 | -0.162 | -0.359 | +0.558 |
| bngd_rot_bw_ratio | +0.262 | +0.040 | +0.153 | -0.138 | -0.234 | +0.243 |
| bngd_trans_bw_ratio | +0.382 | +0.152 | +0.284 | -0.029 | -0.165 | +0.353 |
| bngd_dih_bw_ratio | +0.173 | +0.014 | +0.075 | -0.147 | -0.210 | +0.147 |
| bngd_total_own_dih_rms | +0.456 | +0.143 | +0.423 | +0.074 | -0.094 | +0.564 |
| bngd_total_nb_dih_rms | +0.468 | +0.128 | +0.320 | -0.174 | -0.366 | +0.535 |
| rmsf320_mean | +0.925 | +0.363 | +0.850 | +0.233 | -0.094 | +1.000 |

## 2. Partial Spearman with target controlling baseline (rank-residual OLS; descriptive)

| Feature | partial → delta348 | partial → delta379 | partial → rmsf379 |
|---|---:|---:|---:|
| bngd_between_rot_rms | -0.218 | -0.340 | -0.238 |
| bngd_within_rot_rms | -0.165 | -0.184 | -0.206 |
| bngd_between_trans_rms | -0.090 | -0.235 | -0.124 |
| bngd_within_trans_rms | +0.124 | +0.018 | +0.079 |
| bngd_between_dih_rms | -0.181 | -0.380 | -0.284 |
| bngd_within_dih_rms | -0.092 | -0.321 | -0.265 |
| bngd_rot_bw_ratio | -0.209 | -0.319 | -0.208 |
| bngd_trans_bw_ratio | -0.135 | -0.240 | -0.144 |
| bngd_dih_bw_ratio | -0.174 | -0.316 | -0.216 |
| bngd_total_own_dih_rms | -0.111 | -0.090 | -0.082 |
| bngd_total_nb_dih_rms | -0.099 | -0.327 | -0.271 |

## 3. Within-domain cross-validated prediction (Ridge alpha=1, standardized; 10 folds). Blocked = contiguous residue blocks (primary, less optimistic); shuffled=random residues (upper bound, ignores spatial autocorrelation). Single domain only.

| Target | Baseline blocked R² | +BNGD blocked R² | Δ blocked | Baseline shuffled R² | +BNGD shuffled R² | Δ shuffled |
|---|---:|---:|---:|---:|---:|---:|
| rmsf348_mean | 0.622 | 0.625 | +0.003 | 0.834 | 0.835 | +0.000 |
| rmsf379_mean | -0.113 | -0.056 | +0.057 | 0.565 | 0.585 | +0.020 |
| delta_rmsf_348_minus_320 | -0.827 | -0.788 | +0.039 | 0.208 | 0.210 | +0.002 |
| delta_rmsf_379_minus_320 | -1.467 | -1.328 | +0.138 | 0.042 | 0.087 | +0.045 |
| ratio_rmsf_348_over_320 | -1.201 | -1.134 | +0.068 | 0.204 | 0.222 | +0.017 |
| ratio_rmsf_379_over_320 | -1.459 | -1.547 | -0.088 | 0.073 | 0.093 | +0.020 |

## 4. Reading guardrails

- Single domain n=193; residue-level observations spatially autocorrelated; blocked CV is the more honest within-domain estimate but still not protein-level generalization. No p-value is treated as confirmatory; no multiple-comparison claim. Target is simulated mdCATH RMSF (thermal-stress conditions), not experimental dynamics/function.
- If BNGD adds held-out-domain prediction beyond conventional baselines after prespecified multi-domain evaluation, the Tier-1 hint would be on track to become an independent model-free predictor. If it does not, this pilot is a feasibility/negative signal only. Current result must be read from tables; do not call any incremental correlation a validated predictor.
- Next required step for any positive signal: prespecify multi-domain protocol and fetch a balanced subset via hf-mirror after approval; add RSA/packing/residue-type baselines; use CATH-domain/fold grouped split and independent experimental validation if possible. No full 3.3 TB download.
