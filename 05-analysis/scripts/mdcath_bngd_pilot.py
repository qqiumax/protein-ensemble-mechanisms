#!/usr/bin/env python3
"""Model-free prediction feasibility pilot on the existing local mdCATH domain 1juvA00 (goal round 24).

No ENSEMBITS/SLAE imports or weights. Features are raw backbone-neighborhood geometry dispersion (BNGD) computed from N/CA/C coordinates at 320 K across five mdCATH replicas. Targets are raw mdCATH RMSF at 320/348/379 K; the prediction question is whether BNGD adds to simple conventional baselines for thermal-stress flexibility changes. Single domain only: within-domain pilot/feasibility, NOT held-out protein generalization and not experimental validation.
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import torch
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import KFold
import statsmodels.api as sm

warnings.filterwarnings("ignore")
torch.set_num_threads(4)
ROOT = Path(__file__).resolve().parents[2]
H5 = ROOT / "04-data" / "external" / "mdCATH" / "mdcath_dataset_1juvA00.h5"
OUT = ROOT / "05-analysis" / "results" / "prediction_pilot"
OUT.mkdir(parents=True, exist_ok=True)
K = 16; DIM = 256; ANGLE = 120.0


def gram_schmidt(x_axis, xy_plane, eps=1e-8):
    x = x_axis / torch.sqrt((x_axis ** 2).sum(-1, keepdim=True) + eps)
    e1 = xy_plane - x * (x * xy_plane).sum(-1, keepdim=True)
    e1 = e1 / torch.sqrt((e1 ** 2).sum(-1, keepdim=True) + eps)
    e2 = torch.cross(x, e1, dim=-1)
    return torch.stack([x, e1, e2], dim=-1)


def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1; b1 = p2 - p1; b2 = p3 - p2
    b1 = b1 / torch.sqrt((b1 ** 2).sum(-1, keepdim=True) + 1e-12)
    v = b0 - (b0 * b1).sum(-1, keepdim=True) * b1; w = b2 - (b2 * b1).sum(-1, keepdim=True) * b1
    x = (v * w).sum(-1); y = (torch.cross(b1, v, dim=-1) * w).sum(-1)
    return torch.atan2(y, x)


def phi_psi_sincos(bb):
    # bb F,L,3 atoms (N,CA,C),3
    B, L, _, _ = bb.shape; n, ca, c = bb[:, :, 0], bb[:, :, 1], bb[:, :, 2]
    phi = torch.zeros(B, L); psi = torch.zeros(B, L)
    phi[:, 1:] = dihedral(c[:, :-1], n[:, 1:], ca[:, 1:], c[:, 1:])
    psi[:, :-1] = dihedral(n[:, :-1], ca[:, :-1], c[:, :-1], n[:, 1:])
    # zero across chain breaks >2.5 A (none expected in folded domain; explicit check)
    cn = torch.linalg.norm(c[:, :-1] - n[:, 1:], dim=-1); breaks = cn > 2.5
    if breaks.any():
        bz = torch.zeros_like(phi[:, 1:]); phi[:, 1:] = torch.where(breaks, bz, phi[:, 1:])
        bz = torch.zeros_like(psi[:, :-1]); psi[:, :-1] = torch.where(breaks, bz, psi[:, :-1])
    return torch.stack([torch.sin(phi), torch.cos(phi), torch.sin(psi), torch.cos(psi)], dim=-1), breaks


def descriptors_raw(bb):
    # standalone generic geometry; NO pretrained model/weights imported or used
    B, L, _, _ = bb.shape; n, ca, c = bb[:, :, 0], bb[:, :, 1], bb[:, :, 2]
    rot = gram_schmidt(ca - c, n - ca); trans = ca
    dist = torch.cdist(ca, ca); vals, idx = torch.topk(-dist, k=K, dim=-1, largest=True, sorted=True)
    ar = torch.arange(L).view(1, L).expand(B, L)
    assert torch.equal(idx[:, :, 0], ar)
    idx9 = idx.unsqueeze(-1).expand(B, L, K, 9)
    nb_rot = torch.gather(rot.unsqueeze(2).expand(B, L, K, 3, 3).reshape(B, L, K, 9), 1, idx9).reshape(B, L, K, 3, 3)
    idx3 = idx.unsqueeze(-1).expand(B, L, K, 3)
    nb_trans = torch.gather(trans.unsqueeze(2).expand(B, L, K, 3), 1, idx3)  # B,L,K,3
    # T_r^-1 o T_j : R_r^T R_j ; R_r^T (t_j - t_r)
    rot_r_T = rot.transpose(-1, -2).unsqueeze(2)  # B,L,1,3,3 = R_r^T
    rel_rot = torch.matmul(rot_r_T, nb_rot)  # B,L,K,3,3 = R_r^T R_j
    rel_trans = torch.matmul(rot_r_T, (nb_trans - trans.unsqueeze(2)).unsqueeze(-1)).squeeze(-1)  # B,L,K,3
    rel = torch.cat([rel_rot.reshape(B, L, K, 9), rel_trans], dim=-1)  # B,L,K,12
    dih, breaks = phi_psi_sincos(bb)
    idx4 = idx.unsqueeze(-1).expand(B, L, K, 4)
    knn_dih = torch.gather(dih.unsqueeze(2).expand(B, L, K, 4), 1, idx4)  # B,L,K,4
    per_nb = torch.cat([rel, knn_dih], dim=-1)
    return per_nb.reshape(B, L, K * 16), idx, breaks


def rms_component(x, mask):
    z = x[:, :, mask]; mu = z.mean(axis=0, keepdims=True); return np.sqrt(((z - mu) ** 2).mean(axis=(0, 2)))


def main():
    t0 = time.time()
    with h5py.File(H5, "r") as f:
        g = f["1juvA00"]
        # reconstruct atom names/resids from embedded PDB first 3074 ATOM records, verified against h5 element earlier
        names = []; rids = []
        for l in g["pdb"][()].decode().splitlines():
            if l.startswith("ATOM"):
                names.append(l[12:16].strip()); rids.append(int(l[22:26]))
        names = np.array(names[:3074]); rids = np.array(rids[:3074])
        resids = np.unique(rids); L = len(resids); assert L == 193
        bb_idx = np.zeros((L, 3), dtype=int)
        for r in range(1, L + 1):
            for k, nm in enumerate(["N", "CA", "C"]):
                cand = np.where((rids == r) & (names == nm))[0]; assert len(cand) == 1; bb_idx[r - 1, k] = cand[0]
        xs = []
        for rep in range(5):
            rg = g["320"][str(rep)]; coords = rg["coords"][:]  # F,3074,3 Å
            bb = torch.from_numpy(coords[:, bb_idx, :].astype(np.float32))  # F,L,3,3
            desc, idx, breaks = descriptors_raw(bb); xs.append(desc.numpy()); assert not breaks.any()
            print("320K replica", rep, "frames", coords.shape[0], "breaks", int(breaks.sum()), f"elapsed={time.time()-t0:.1f}s", flush=True)
            del coords, desc
        counts = [x.shape[0] for x in xs]; x = np.concatenate(xs, axis=0); reps = np.concatenate([np.full(n, r) for r, n in enumerate(counts)]); F = x.shape[0]
        slot = np.repeat(np.arange(K), 16); sub = np.tile(np.arange(16), K)
        masks = {"rot": (slot >= 1) & (sub < 9), "trans": (slot >= 1) & (sub >= 9) & (sub < 12), "own_dih": (slot == 0) & (sub >= 12), "nb_dih": (slot >= 1) & (sub >= 12), "all": np.ones(DIM, bool)}
        feats = {}
        for nm, mask in masks.items():
            z = x[:, :, mask]; mu = z.mean(axis=0, keepdims=True); total = np.sqrt(((z - mu) ** 2).mean(axis=(0, 2))); feats[f"bngd_total_{nm}_rms"] = total
            if nm in ("rot", "trans", "dih") or nm == "all":
                mu_rep = np.stack([z[reps == r].mean(axis=0) for r in range(5)], axis=0); within = np.sqrt(((z - mu_rep[reps]) ** 2).mean(axis=(0, 2))); between = np.sqrt(((mu_rep - mu) ** 2).mean(axis=(0, 2)))
                feats[f"bngd_within_{nm}_rms"] = within; feats[f"bngd_between_{nm}_rms"] = between; feats[f"bngd_{nm}_bw_ratio"] = between / (within + 1e-12)
        # Dihedral total combined own+nb for between/within (mask 'dih' above not defined; compute now)
        mask = (sub >= 12); z = x[:, :, mask]; mu = z.mean(axis=0, keepdims=True); mu_rep = np.stack([z[reps == r].mean(axis=0) for r in range(5)], axis=0); within = np.sqrt(((z - mu_rep[reps]) ** 2).mean(axis=(0, 2))); between = np.sqrt(((mu_rep - mu) ** 2).mean(axis=(0, 2))); feats["bngd_total_dih_rms"] = np.sqrt(((z - mu) ** 2).mean(axis=(0, 2))); feats["bngd_within_dih_rms"] = within; feats["bngd_between_dih_rms"] = between; feats["bngd_dih_bw_ratio"] = between / (within + 1e-12)
        # targets from raw mdCATH RMSF arrays (nm); units reported as provided
        def ens_rmsf(T):
            arr = np.stack([g[T][str(r)]["rmsf"][:] for r in range(5)], axis=0); return arr.mean(axis=0), arr.std(axis=0, ddof=1), arr
        r320, sd320, arr320 = ens_rmsf("320"); r348, sd348, arr348 = ens_rmsf("348"); r379, sd379, arr379 = ens_rmsf("379")
        # dssp fractions at 320
        ds = np.concatenate([g["320"][str(r)]["dssp"][:] for r in range(5)], axis=0)
        codes = np.unique(ds); dssp_feats = {}
        for c in codes:
            label = c.decode().strip() if isinstance(c, (bytes, np.bytes_)) else str(c).strip()
            label = label if label else "blank"
            dssp_feats[f"dssp320_frac_{label}"] = (ds == c).mean(axis=0)
        # residue names per residue
        resnames = np.array([g["resname"][:][rids == r][0].decode() for r in range(1, L + 1)])
        df = pd.DataFrame({"resid": np.arange(1, L + 1), "resname": resnames, **feats, **dssp_feats, "rmsf320_mean": r320, "rmsf320_rep_sd": sd320, "rmsf348_mean": r348, "rmsf348_rep_sd": sd348, "rmsf379_mean": r379, "rmsf379_rep_sd": sd379})
        df["delta_rmsf_348_minus_320"] = df.rmsf348_mean - df.rmsf320_mean; df["delta_rmsf_379_minus_320"] = df.rmsf379_mean - df.rmsf320_mean
        df["ratio_rmsf_348_over_320"] = df.rmsf348_mean / df.rmsf320_mean; df["ratio_rmsf_379_over_320"] = df.rmsf379_mean / df.rmsf320_mean
        df.to_csv(OUT / "mdcath_1juvA00_bngd_features.csv", index=False)
    # analyses
    bngd_primary = ["bngd_between_rot_rms", "bngd_within_rot_rms", "bngd_between_trans_rms", "bngd_within_trans_rms", "bngd_between_dih_rms", "bngd_within_dih_rms", "bngd_rot_bw_ratio", "bngd_trans_bw_ratio", "bngd_dih_bw_ratio", "bngd_total_own_dih_rms", "bngd_total_nb_dih_rms"]
    # note actual names trans includes units suffix _rms from loop: bngd_total_trans_rms, bngd_within_trans_rms etc
    print("columns", [c for c in df.columns if c.startswith("bngd")], flush=True)
    baseline = ["rmsf320_mean", "rmsf320_rep_sd"] + [c for c in df.columns if c.startswith("dssp320_frac")]
    targets = ["rmsf348_mean", "rmsf379_mean", "delta_rmsf_348_minus_320", "delta_rmsf_379_minus_320", "ratio_rmsf_348_over_320", "ratio_rmsf_379_over_320"]
    summary = {"tier": "Single-domain model-free prediction feasibility pilot only; within-domain CV; NOT held-out protein generalization or experimental validation", "data": str(H5.relative_to(ROOT)), "domain": "1juvA00", "n_residues": int(L), "n_frames_320K_per_replica": counts, "total_frames": int(F), "feature_space": "raw N/CA/C backbone-neighborhood geometry dispersion (BNGD), standalone implementation, no ENSEMBITS/SLAE imports/weights", "target_source": "mdCATH provided residue RMSF at320/348/379 K (as stored in h5; units as provided)", "baseline_features": baseline, "bngd_primary": bngd_primary, "correlations": {}, "models": {}}
    lines = ["# Local mdCATH single-domain prediction feasibility pilot: raw BNGD at 320 K → thermal-stress RMSF (goal round 25, model-free)", "", "Date: 2027-01-02. **Single domain `1juvA00` only; within-domain feasibility, not held-out protein generalization and not experimental validation.** Uses only existing local mdCATH HDF5 raw coordinates/RMSF; no ENSEMBITS or SLAE imports/weights, no downloads. BNGD computed standalone from raw backbone N/CA/C across five320 K replicas (frames per replica "+str(counts)+"): K=16 nearest-neighbor relative backbone-frame rotation/translation, own/neighbor dihedral and neighbor geometry dispersion, with total/within/between-replica RMS and ratios. Targets: mdCATH provided RMSF means across five replicas at 348/379 K and changes relative to320 K. Baseline conventional features here are limited to320 K RMSF mean/SD across replicas + DSSP320 fractions; future multi-domain version must add RSA/packing/residue-type/exposure baselines.", ""]
    lines += ["## 1. Spearman correlations with targets (n=193 residues, descriptive, spatial autocorrelation ignored)", "", "| Feature | rmsf348 | delta348 | rmsf379 | delta379 | ratio379/320 | rmsf320 basline |", "|---|---:|---:|---:|---:|---:|---:|"]
    for c in bngd_primary + ["rmsf320_mean"]:
        if c not in df: print("MISSING", c); continue
        rec = {}
        for t in ["rmsf348_mean", "delta_rmsf_348_minus_320", "rmsf379_mean", "delta_rmsf_379_minus_320", "ratio_rmsf_379_over_320", "rmsf320_mean"]:
            rho, p = spearmanr(df[c], df[t]); rec[t] = {"rho": float(rho), "p": float(p)}
        summary["correlations"][c] = rec; lines.append(f"| {c} | " + " | ".join(f"{rec[t]['rho']:+.3f}" for t in ["rmsf348_mean", "delta_rmsf_348_minus_320", "rmsf379_mean", "delta_rmsf_379_minus_320", "ratio_rmsf_379_over_320", "rmsf320_mean"]) + " |")
    # partial correlation BNGD vs target controlling baseline via OLS on ranks
    lines += ["", "## 2. Partial Spearman with target controlling baseline (rank-residual OLS; descriptive)", "", "| Feature | partial → delta348 | partial → delta379 | partial → rmsf379 |", "|---|---:|---:|---:|"]
    summary["partial_correlations_controlling_baseline"] = {}
    def rank_resid(y, X):
        ry = pd.Series(y).rank().to_numpy(); R = np.column_stack([np.ones(len(df)), pd.DataFrame(X).rank().to_numpy()]); return ry - R @ np.linalg.lstsq(R, ry, rcond=None)[0]
    Ys = {t: rank_resid(df[t], df[baseline]) for t in ["delta_rmsf_348_minus_320", "delta_rmsf_379_minus_320", "rmsf379_mean"]}
    for c in bngd_primary:
        if c not in df: continue
        rx = rank_resid(df[c], df[baseline]); rec = {}
        for t, ry in Ys.items(): r, p = pearsonr(rx, ry); rec[t] = {"rho": float(r), "p": float(p)}
        summary["partial_correlations_controlling_baseline"][c] = rec; lines.append(f"| {c} | {rec['delta_rmsf_348_minus_320']['rho']:+.3f} | {rec['delta_rmsf_379_minus_320']['rho']:+.3f} | {rec['rmsf379_mean']['rho']:+.3f} |")
    # CV models Ridge alpha1, 10-fold contiguous blocks and shuffled upper bound
    lines += ["", "## 3. Within-domain cross-validated prediction (Ridge alpha=1, standardized; 10 folds). Blocked = contiguous residue blocks (primary, less optimistic); shuffled=random residues (upper bound, ignores spatial autocorrelation). Single domain only.", "", "| Target | Baseline blocked R² | +BNGD blocked R² | Δ blocked | Baseline shuffled R² | +BNGD shuffled R² | Δ shuffled |", "|---|---:|---:|---:|---:|---:|---:|"]
    bl = [c for c in baseline]; bg = [c for c in bngd_primary if c in df]
    # folds: contiguous blocks assigned via indices modulo? Use 10 contiguous chunks
    fold_blocks = np.array_split(np.arange(L), 10); blocked_splits = [(np.setdiff1d(np.arange(L), b), b) for b in fold_blocks]
    rng = np.random.default_rng(20271101); perm = rng.permutation(L); kf = KFold(n_splits=10, shuffle=False); shuffled_splits = [(perm[tr], perm[te]) for tr, te in kf.split(np.arange(L))]
    def cv_r2(cols, target, splits):
        y = df[target].to_numpy(); pred = np.empty(len(df)); X = df[cols].to_numpy(float)
        for tr, te in splits:
            model = make_pipeline(StandardScaler(), Ridge(alpha=1.0)); model.fit(X[tr], y[tr]); pred[te] = model.predict(X[te])
        return float(1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()), pred
    for t in ["rmsf348_mean", "rmsf379_mean", "delta_rmsf_348_minus_320", "delta_rmsf_379_minus_320", "ratio_rmsf_348_over_320", "ratio_rmsf_379_over_320"]:
        b1, _ = cv_r2(bl, t, blocked_splits); b2, _ = cv_r2(bl + bg, t, blocked_splits); s1, _ = cv_r2(bl, t, shuffled_splits); s2, _ = cv_r2(bl + bg, t, shuffled_splits)
        summary["models"][t] = {"n_features_baseline": len(bl), "n_features_bngd": len(bg), "blocked_R2_baseline": b1, "blocked_R2_plus_BNGD": b2, "blocked_delta": b2 - b1, "shuffled_R2_baseline": s1, "shuffled_R2_plus_BNGD": s2, "shuffled_delta": s2 - s1}; lines.append(f"| {t} | {b1:.3f} | {b2:.3f} | {b2-b1:+.3f} | {s1:.3f} | {s2:.3f} | {s2-s1:+.3f} |")
    lines += ["", "## 4. Reading guardrails", "", "- Single domain n=193; residue-level observations spatially autocorrelated; blocked CV is the more honest within-domain estimate but still not protein-level generalization. No p-value is treated as confirmatory; no multiple-comparison claim. Target is simulated mdCATH RMSF (thermal-stress conditions), not experimental dynamics/function.", "- If BNGD adds held-out-domain prediction beyond conventional baselines after prespecified multi-domain evaluation, the Tier-1 hint would be on track to become an independent model-free predictor. If it does not, this pilot is a feasibility/negative signal only. Current result must be read from tables; do not call any incremental correlation a validated predictor.", "- Next required step for any positive signal: prespecify multi-domain protocol and fetch a balanced subset via hf-mirror after approval; add RSA/packing/residue-type baselines; use CATH-domain/fold grouped split and independent experimental validation if possible. No full 3.3 TB download.", ""]
    (OUT / "mdcath_1juvA00_bngd_pilot_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "mdcath_1juvA00_bngd_pilot_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote pilot outputs", f"elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
