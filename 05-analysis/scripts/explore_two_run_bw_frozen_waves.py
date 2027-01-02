#!/usr/bin/env python3
"""EXPLORATORY ONLY, non-frozen: two completed independent seeds (20271101+20271102) ENS latent between/within wave diagnostics.

User asked mid-run to see BW_z/frozen-wave status. Frozen validator correctly refuses anything except complete triples; this script does NOT touch frozen results/rules and NOT claim confirmation. With only two completed runs, between-replica distance B is the single pair d(R1,R2) and W is mean within-run split-half latent instability; residualization uses mean2 raw covariates. Same 17 windows, frozen regions/template/contrasts for descriptive comparison only. Third run was at ~14ns and not scored; no partial trajectory used.
"""
from __future__ import annotations
import importlib.util, json, time
from pathlib import Path
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr, pearsonr

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
VALP = ROOT / "05-analysis/dhfr_validation/run_frozen_dhfr_validation.py"; spec = importlib.util.spec_from_file_location("val", VALP); val = importlib.util.module_from_spec(spec); spec.loader.exec_module(val)
DIRS = [ROOT / "05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns", ROOT / "05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271102_100ns"]
OUT = ROOT / "05-analysis/dhfr_validation/exploratory_two_seed_results"; OUT.mkdir(exist_ok=True)
device = "cuda:0" if torch.cuda.is_available() else "cpu"
print("device", device, "loading frozen model code", flush=True)
t0 = time.time(); ens = val.load_model(val.SIB / "tools/Ensembits_release/ckpt/bioemu_cath_misato_lam10", device=device); model = ens.model; model.eval(); print("model loaded", round(time.time() - t0, 1), flush=True)
freeze = json.loads(val.FREEZE.read_text(encoding="utf-8")); runs = [val.load_run(d) for d in DIRS]
print("runs loaded", round(time.time() - t0, 1), "global rmsf means", [round(float(r["rmsf"].mean()), 3) for r in runs], flush=True)
chi = np.mean([x["chi1"] for x in runs], axis=0); rsa = np.mean([x["rsa"] for x in runs], axis=0); has = np.isfinite(chi).astype(int); chi0 = np.nan_to_num(chi, nan=0.0)
rows = []; times_ps = (np.arange(1000) + 1) * 100.0
for w, (start, end) in enumerate([(i * 5 + 1, i * 5 + 20) for i in range(17)]):
    idx = np.arange(w * 5, w * 5 + 20); pidx = np.arange(9, 1000, 10)
    tors_tables = {kind: val.torsion_divergence(runs, kind, pidx[idx]) for kind in ("phi", "psi")}
    Hs_all, rmsfs = [], []
    for ri, run in enumerate(runs):
        coords = run["coords"][idx]; ca = coords[:, :, 1, :].astype(float)
        rmsfs.append(np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0)))
        with torch.no_grad():
            desc = val._descriptor(torch.from_numpy(np.ascontiguousarray(coords)), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
            mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device); sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
            desc = ((desc - mu) / sd).transpose(0, 1).contiguous(); rng = np.random.default_rng(20270600 + 1000 * w + 100 * ri); zh = []
            for _ in range(20):
                perm = rng.permutation(20)
                z0 = model.encoder(desc[:, perm[:10], :].contiguous()).float().cpu().numpy(); z1 = model.encoder(desc[:, perm[10:], :].contiguous()).float().cpu().numpy(); zh.append(np.stack([z0, z1], axis=1))
            Hs_all.append(np.stack(zh, axis=0))
    H = np.stack(Hs_all)  # 2,20,2,159,128
    W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))  #159
    Hs = H.transpose(0, 1, 3, 2, 4).reshape(2, 40, 159, 128)
    diff = Hs[0][:, None] - Hs[1][None, :]; B = np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))  # single pair d12, NOT frozen 3-pair mean
    rmsf = np.mean(rmsfs, axis=0); X = np.column_stack([np.ones(159), np.log(rmsf), chi0, has, rsa]); y = np.log(B / W); beta = np.linalg.lstsq(X, y, rcond=None)[0]; resid = y - X @ beta; rz = (resid - resid.mean()) / resid.std(ddof=1)
    for i in range(159):
        rows.append({"n_runs": 2, "window": w + 1, "start_ns": start, "end_ns": end, "residue_index": i, "resid": i + 1, "two_run_B_pair_d12": float(B[i]), "two_run_W": float(W[i]), "two_run_BW_ratio": float((B / W)[i]), "window_CA_RMSF_A": float(rmsf[i]), "window_resid_z_exploratory": float(rz[i]), "phi_div_two_run": float(tors_tables["phi"][i]), "psi_div_two_run": float(tors_tables["psi"][i])})
    print("window", w + 1, "done elapsed", round(time.time() - t0, 1), flush=True)
df = pd.DataFrame(rows); df.to_csv(OUT / "two_run_exploratory_window_rows.csv", index=False)
rec = {"cohort": "EXPLORATORY two completed runs only 20271101+20271102", "n_runs": 2, "not_frozen_confirmation": True, "regions": {}, "template_correlations": {}, "primary_contrasts": {}}
for name, (a, b) in freeze["regions"].items():
    sub = df[(df.resid >= a) & (df.resid <= b)]
    series = sub.groupby("window").agg(mean_resid_z=("window_resid_z_exploratory", "mean"), mean_BW_z=("two_run_BW_ratio", "mean"), mean_CA_RMSF_A=("window_CA_RMSF_A", "mean"), phi_div=("phi_div_two_run", "mean"), psi_div=("psi_div_two_run", "mean")).sort_index(); rec["regions"][name] = series.round(6).reset_index().to_dict("records")
    tmpl_col = {"Met20_end_22_26": "Met20_end", "FG_core_119_123": "FG_core", "Cterm_142_150": "Cterm"}[name]
    tmpl = [r[3 + list(freeze["discovery_template_region_mean_residual_z"]["columns"][3:]).index(tmpl_col)] for r in freeze["discovery_template_region_mean_residual_z"]["rows"]]
    rec["template_correlations"][name] = {"spearman": float(spearmanr(series.mean_resid_z, tmpl).statistic), "pearson": float(pearsonr(series.mean_resid_z, tmpl).statistic)}
    z = series.mean_resid_z.to_numpy(); valn = float(np.mean(z[5:10]) - 0.5 * (np.mean(z[0:3]) + np.mean(z[13:17]))) if name.startswith("Met20") else (float(np.mean(z[8:17]) - np.mean(z[0:6])) if name.startswith("FG") else float(np.mean(z[4:17]) - np.mean(z[0:3])))
    rec["primary_contrasts"][name] = {"value": valn, "direction_positive": bool(valn > 0), "discovery_value": freeze["primary_contrasts"]["Met20_end" if name.startswith("Met20") else ("FG_core" if name.startswith("FG") else "Cterm")]["discovery_value"]}
summary = {"EXPLORATORY_ONLY": True, "warning": "NOT frozen validation/confirmation. Only 2 completed independent seeds; B is a single two-run pair distance d12 rather than frozen mean of 3 pairs; W split-half within each run averaged over2 runs; standardized residual wave has different null distribution. Third seed not scored. Do not report as confirmation.", "frozen_id": freeze["frozen_prediction_id"], "n_runs": 2, "seeds": [20271101, 20271102], "result": rec}
(OUT / "two_run_exploratory_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8"); print(json.dumps(rec, indent=1)); print("elapsed", round(time.time() - t0, 1))
