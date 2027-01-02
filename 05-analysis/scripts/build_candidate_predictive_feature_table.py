#!/usr/bin/env python3
"""Build a discovery-only candidate predictive-feature table from existing corrected 17-window residuals (goal round 40 quiet work).

No target fitting, no p-values, no claims. Model-derived temporal-shape and discordance features per residue are combined with existing raw model-free persistent backbone-neighborhood geometry metrics. The table is a frozen-candidate feature inventory to be tested later against independent raw behaviors/held-out trajectories; it is NOT validated prediction.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]; RES = ROOT / "05-analysis/results"; OUT = RES / "prediction_pilot"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]


def shape_features(t, x):
    x = np.asarray(x, float); n = len(x); mu = x.mean(); sd = x.std(ddof=1); d = {}
    d["mean"] = mu; d["sd"] = sd; d["min"] = x.min(); d["max"] = x.max(); d["range"] = x.max() - x.min()
    d["slope_per_ns"] = np.polyfit(t, x, 1)[0] if n > 1 else np.nan
    d["lag1_autocorr"] = np.corrcoef(x[:-1], x[1:])[0, 1] if n > 2 and np.std(x[:-1]) > 0 and np.std(x[1:]) > 0 else np.nan
    d["sign_flips"] = int(np.sum(np.sign(x[:-1]) != np.sign(x[1:]))) if n > 1 else 0
    d["peak_window"] = int(np.argmax(x) + 1); d["trough_window"] = int(np.argmin(x) + 1)
    d["max_abs"] = float(np.max(np.abs(x))); d["frac_abs_gt1"] = float(np.mean(np.abs(x) > 1)); d["frac_abs_gt1p5"] = float(np.mean(np.abs(x) > 1.5))
    d["positive_fraction"] = float(np.mean(x > 0)); d["late_minus_early"] = float(x[-4:].mean() - x[:4].mean())
    return d


def main():
    rows = []
    for prot in PROTS:
        fname = {"3dau_A": "dhfr_slae_ensembits_window_joint.csv", "7rsa_A": "7rsa_A_slae_ensembits_window_joint.csv", "2pu9_A": "2pu9_A_slae_ensembits_window_joint.csv"}[prot]
        df = pd.read_csv(RES / "slae_panel" / fname)
        for ri, g in df.groupby("residue_index"):
            g = g.sort_values("window"); t = g.start_ns.to_numpy(float); E = g.ens_resid_z.to_numpy(float); A = g.slae_angular_resid_z.to_numpy(float); C = (E + A) / 2; D = E - A
            rec = {"chain": prot, "residue_index": int(ri), "resid": int(g.resid.iloc[0]), "resname": str(g.resname.iloc[0]), "n_windows": int(len(g))}
            for nm, arr in [("E", E), ("A", A), ("C", C), ("D", D)]:
                for k, v in shape_features(t, arr).items(): rec[f"shape_{nm}_{k}"] = v
            rec["shape_peak_lead_A_minus_E_windows"] = rec["shape_A_peak_window"] - rec["shape_E_peak_window"]
            rec["shape_D_spike_count_abs_gt1p5"] = rec["shape_D_frac_abs_gt1p5"] * len(g)
            rows.append(rec)
    sh = pd.DataFrame(rows); assert len(sh) == 393
    met = pd.read_csv(RES / "representation_deep_dive/ens_input_geometry_metrics.csv")
    geo_cols = ["chain", "residue_index", "ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_between_trans_rms_A", "ens_within_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_within_dih_rms", "ens_dih_bw_ratio", "ens_knn_turnover", "ens_knn_between_drop", "ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms"]
    can = pd.read_csv(RES / "slae_panel/cross_model_disagreement_with_chi123.csv")[["chain", "residue_index", "group", "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "chi1_circvar", "BW_z", "resid_z", "slae_angular_resid_z"]]
    out = can.merge(met[geo_cols], on=["chain", "residue_index"], how="left", validate="one_to_one").merge(sh.drop(columns=["resid", "resname", "n_windows"]), on=["chain", "residue_index"], how="left", validate="one_to_one"); assert len(out) == 393
    out.to_csv(OUT / "candidate_predictive_features_discovery_n393.csv", index=False)
    feature_cols = [c for c in out.columns if c.startswith("shape_") or c.startswith("ens_")]; meta = {"tier": "discovery-only candidate feature inventory; no outcome fitting/prediction claim; model-derived shape features plus raw model-free geometry metrics", "script": "05-analysis/scripts/build_candidate_predictive_feature_table.py", "n_residues": len(out), "n_features": len(feature_cols), "temporal_shape_features": [c for c in out.columns if c.startswith("shape_")], "geometry_features": [c for c in out.columns if c.startswith("ens_")], "windows": "17 overlapping20ns starts1,6,...81; shape features across all17 are descriptive and autocorrelated", "missing_counts": {c: int(out[c].isna().sum()) for c in feature_cols if out[c].isna().any()}, "notes": ["No target was loaded/fitted; no feature selected for positivity.", "Temporal-shape features are model-derived (E/A/C/D) and depend on ENSEMBITS/SLAE; geometry features are generic raw metrics but originally inspected via model context.", "Independent validation on new seeds/triples or external labels required before any predictive claim."]}
    (OUT / "candidate_predictive_features_metadata.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print("wrote candidate feature table", out.shape, "n_features", len(feature_cols), "missing_cols", list(meta["missing_counts"])) 


if __name__ == "__main__":
    main()
