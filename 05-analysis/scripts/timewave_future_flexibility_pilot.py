#!/usr/bin/env python3
"""Exploratory model-derived temporal-feature prediction pilot (goal round 27, old discovery data only).

Question: does the model-derived window residual (ENS E, SLAE A, shared C, discordant D) at one non-overlapping 20 ns window predict RAW local backbone flexibility in the NEXT non-overlapping window beyond current raw flexibility? This targets a protein behavior defined without models (raw CA/backbone RMSF in held-out future period), using model residuals as predictors; not predicting model outputs and not model-free.
Windows W1,W5,W9,W13,W17 are contiguous non-overlapping 20 ns blocks (P100 frames 0:20,20:40,...). Transitions t->t+1 for four pairs. Tier0 exploratory, repeated residues, no independence assumptions; not mechanism/experimental validation.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import LeaveOneGroupOut

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "05-analysis" / "results"
OUT = RES / "prediction_pilot"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
WIN = [1, 5, 9, 13, 17]


def raw_flexibility():
    rows = []
    for chain in PROTS:
        reps = []
        for rep in (1, 2, 3):
            c = np.load(ROOT / "04-data" / "derived" / "panel_backbone" / f"{chain}_R{rep}_100ns_p100_bb.npy").astype(np.float64)
            reps.append(c)
        for w in WIN:
            i0 = 5 * (w - 1); sl = slice(i0, i0 + 20)
            ca_rmsf = []; bb_rmsf = []
            for c in reps:
                z = c[sl]  # 20,L,3atoms,3
                mu = z.mean(axis=0, keepdims=True)
                disp = np.sqrt(((z - mu) ** 2).sum(axis=-1))  # 20,L,3atoms Å
                ca_rmsf.append(np.sqrt((disp[:, :, 1] ** 2).mean(axis=0)))
                bb_rmsf.append(np.sqrt((disp ** 2).mean(axis=(0, 2))))
            ca = np.mean(ca_rmsf, axis=0); bb = np.mean(bb_rmsf, axis=0)
            resname = np.load(ROOT / "04-data" / "derived" / "panel_backbone" / f"{chain}_R1_resnames.npy")
            for r in range(c.shape[1]):
                rows.append({"chain": chain, "window": w, "residue_index": r, "resname": str(resname[r]), "raw_ca_rmsf_A": ca[r], "raw_bb_rmsf_A": bb[r]})
    return pd.DataFrame(rows)


def lopo(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy(); y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain): pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum())


def main():
    raw = raw_flexibility(); raw.to_csv(OUT / "timewave_raw_future_flexibility_windows.csv", index=False)
    dfs = []
    for p in RES.glob("slae_panel/*_window_joint.csv"):
        dfs.append(pd.read_csv(p))
    mod = pd.concat(dfs, ignore_index=True)
    mod = mod[mod.window.isin(WIN)].copy(); mod["E"] = mod.ens_resid_z; mod["A"] = mod.slae_angular_resid_z; mod["C_shared"] = (mod.E + mod.A) / 2; mod["D_discord"] = mod.E - mod.A
    mod = mod[["chain", "window", "residue_index", "E", "A", "C_shared", "D_discord"]]
    d = raw.merge(mod, on=["chain", "window", "residue_index"], how="inner", validate="one_to_one")
    rows = []
    for w in WIN[:-1]:
        cur = d[d.window == w].copy(); nxt = d[d.window == w + 4][["chain", "residue_index", "raw_ca_rmsf_A", "raw_bb_rmsf_A"]].rename(columns={"raw_ca_rmsf_A": "future_ca_rmsf_A", "raw_bb_rmsf_A": "future_bb_rmsf_A"})
        m = cur.merge(nxt, on=["chain", "residue_index"], validate="one_to_one"); m["from_window"] = w; m["to_window"] = w + 4
        # persistence/baseline and change targets
        m["delta_ca_rmsf_A"] = m.future_ca_rmsf_A - m.raw_ca_rmsf_A; m["delta_bb_rmsf_A"] = m.future_bb_rmsf_A - m.raw_bb_rmsf_A
        rows.append(m)
    tr = pd.concat(rows, ignore_index=True); tr.to_csv(OUT / "timewave_future_flexibility_transitions.csv", index=False)
    summary = {"tier": "Tier0 exploratory predictive pilot; model-derived temporal residuals predict raw future flexibility; repeated residues/windows; not external validation/mechanism", "n_transition_rows": int(len(tr)), "n_transitions": 4, "proteins": PROTS, "windows": WIN, "raw_target_definition": "Per residue mean over R1-R3 of raw all-atom-aligned CA RMSF or N/CA/C RMSF about window mean over 20 frames in the next non-overlapping 20ns window.", "features": ["E", "A", "C_shared", "D_discord"], "models": {}, "per_transition_spearman": {}}
    lines = ["# Model-derived window residuals predict raw future local backbone flexibility: exploratory pilot (goal round 27, Tier 0)", "", "Date: 2027-01-02. Old corrected ATLAS discovery data only; no new MD/model runs. Features: model-derived temporal residuals E (`ens_resid_z`), A (`slae_angular_resid_z`), C=(E+A)/2, D=E−A in a 20 ns window. Target: raw model-free future flexibility in the NEXT contiguous non-overlapping 20 ns window (W1→W5→W9→W13→W17): per-residue mean over three replicas of raw CA or N/CA/C RMSF about window mean. Baseline = current-window raw flexibility + protein FE. Four transitions ×393 residues =1572 rows with repeated residues/autocorrelation; descriptive exploratory only, not independent protein-level generalization or mechanism. No ENSEMBITS/SLAE outputs used as targets.", ""]
    lines += ["## 1. Baseline persistence and raw transition correlation", "", f"Rows n={len(tr)}. Current raw CA RMSF vs future raw CA RMSF Spearman overall: " + f"{spearmanr(tr.raw_ca_rmsf_A, tr.future_ca_rmsf_A).statistic:+.3f}; current raw BB vs future BB: {spearmanr(tr.raw_bb_rmsf_A, tr.future_bb_rmsf_A).statistic:+.3f}.", ""]
    for target in ["future_ca_rmsf_A", "future_bb_rmsf_A"]:
        base_current = "raw_ca_rmsf_A" if target == "future_ca_rmsf_A" else "raw_bb_rmsf_A"
        lines += [f"## 2. Adding each model-derived temporal residual to current raw flexibility baseline: {target}", "", "| Feature added | Baseline R² | +feature R² | ΔR² | feature beta (standardized?) | p HC3 | Baseline LOPO R² | +feature LOPO R² |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
        dd = tr.dropna(subset=[base_current, target, "E", "A", "C_shared", "D_discord"]).copy()
        r0 = smf.ols(target + " ~ " + base_current + " + C(chain)", data=dd).fit(cov_type="HC3"); l0 = lopo(dd, target, [base_current]); summary["models"][target] = {"baseline_R2": float(r0.rsquared), "baseline_LOPO_R2": l0, "baseline_coef": float(r0.params[base_current])}
        for f in ["E", "A", "C_shared", "D_discord"]:
            r = smf.ols(target + " ~ " + base_current + " + " + f + " + C(chain)", data=dd).fit(cov_type="HC3"); l = lopo(dd, target, [base_current, f]); ci = r.conf_int().loc[f]; rec = {"baseline_R2": float(r0.rsquared), "plus_R2": float(r.rsquared), "delta_R2": float(r.rsquared - r0.rsquared), "coef": float(r.params[f]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p_HC3": float(r.pvalues[f]), "baseline_LOPO_R2": l0, "plus_LOPO_R2": l, "delta_LOPO": l - l0}; summary["models"][target][f] = rec; lines.append(f"| {f} | {rec['baseline_R2']:.3f} | {rec['plus_R2']:.3f} | {rec['delta_R2']:+.4f} | {rec['coef']:+.4g} [{rec['ci95'][0]:+.4g},{rec['ci95'][1]:+.4g}] | {rec['p_HC3']:.4g} | {l0:+.3f} | {l:+.3f} |")
    # delta target baseline current raw only? target change less current coefficient fixed1; still descriptive
    lines += ["", "## 3. Per-transition Spearman of model residuals with future raw CA flexibility and change", "", "| Transition | n | E→futureCA | A→futureCA | C→futureCA | D→futureCA | E→ΔCA | A→ΔCA | C→ΔCA | D→ΔCA |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for (w, wn), g in tr.groupby(["from_window", "to_window"]):
        rec = {"n": int(len(g))}; cells = []
        for out in ["future_ca_rmsf_A", "delta_ca_rmsf_A"]:
            for f in ["E", "A", "C_shared", "D_discord"]:
                rho = float(spearmanr(g[f], g[out]).statistic); rec[f + "__" + out] = rho; cells.append(f"{rho:+.3f}")
        summary["per_transition_spearman"][f"W{w}->W{wn}"] = rec; lines.append(f"| W{w}→W{wn} | {len(g)} | " + " | ".join(cells) + " |")
    lines += ["", "## 4. Result and reading (Tier 0 exploratory, negative for this predictive target)", "", "- Current raw flexibility is a very strong persistence baseline: current-to-future raw CA RMSF Spearman +.925 (BB +.927); current raw CA RMSF alone explains future raw CA RMSF R² .855 (protein-level LOPO +.844).", "- Adding model-derived temporal residuals gives negligible incremental prediction: for future raw CA RMSF, ΔR² only +.0002(E)/+.0009(A)/+.0001(C)/+.0013(D); protein-level LOPO baseline +.844 → +.842(E)/+.844(A)/+.842(C)/+.845(D). For future raw BB RMSF, ΔR² +.0002/…/+.0012 with LOPO essentially unchanged or slightly lower. D has nominal HC3 p=.0055/.0061 for tiny positive coefficient, but effect magnitude negligible and LOPO gain ≤.001; not interpreted as a finding.", "- Per-transition Spearman with future raw CA flexibility or ΔCA is weak and sign-inconsistent (most |ρ|≤.13; e.g. E→futureCA −.029,−.000,−.053,−.068 across W1→W5,…W13→W17). There is no evidence here that model-derived window residuals anticipate next-window raw local flexibility beyond current raw flexibility. The residuals are largely concurrent with flexibility, not a demonstrated anticipatory time-wave predictor for this target.", "- This does not refute using model-derived features to predict other external behaviors (regional loop/contact state changes, independent MD events, experimental dynamics/function); it rejects only this simple future-global-flexibility target in discovery data. Repeated residues/transitions are not independent; no external held-out validation. Do not call mechanism.", ""]
    (OUT / "timewave_future_flexibility_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "timewave_future_flexibility_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote timewave pilot", len(tr))


if __name__ == "__main__":
    main()
