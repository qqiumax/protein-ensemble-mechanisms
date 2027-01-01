#!/usr/bin/env python3
"""Corrected raw side-chain torsional audit for chi1/chi2/chi3 on identical P100 frames.

Why: the earlier raw_sidechain_rotamer_chi123.csv was written before the chi1 axis-bug
fix (it used the same faulty time-axis aggregation as the old covariate script).  This
script recomputes torsional amplitude and rotamer occupancy directly from the raw ATLAS
trajectories with mdtraj 1.11's compute_chi1/chi2/chi3 and explicit per-residue
aggregation over the TIME axis.

Canonical definitions (matching compute_flexibility_covariates.py for chi1):
- frames: the 100 P100 frames at trajectory times 1, 2, ..., 100 ns (nearest saved frame).
- per replica and residue: circular variance CV = 1 - |mean_t exp(i theta_t)| on P100.
- reported amplitude: arithmetic mean of the three replica CV values.
- rotamer occupancy (descriptive): angles in degrees modulo 360 binned into three
  staggered wells [0,120) gauche+, [120,240) trans, [240,360) gauche-.  For each
  replica: dominant occupancy = max well fraction; normalized entropy =
  -sum p ln p / ln 3 in [0,1].  Reported as mean over replicas.
- Positive control: recomputed chi1 per-replica CV must equal R{r}_chi1 in the corrected
  conventional_covariates/<prot>_conventional_covariates.csv.  Abort on mismatch.

Outputs (overwrite canonical paths):
- 05-analysis/results/slae_panel/raw_sidechain_rotamer_chi123.csv
- 05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv (replaces stale
  appended chi columns with these corrected columns)
- 05-analysis/results/slae_panel/raw_sidechain_rotamer_chi123.provenance.json
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUTDIR = ROOT / "05-analysis" / "results" / "slae_panel"
COVDIR = ROOT / "05-analysis" / "results" / "conventional_covariates"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
REPS = (1, 2, 3)
FUNCS = {"chi1": md.compute_chi1, "chi2": md.compute_chi2, "chi3": md.compute_chi3}


def circular_stats(angles_rad: np.ndarray):
    """angles_rad: (n_frames, n_angles) in radians. Returns per-angle arrays."""
    cv = 1.0 - np.abs(np.exp(1j * angles_rad).mean(axis=0))
    x = np.mod(np.degrees(angles_rad), 360.0)
    b = np.floor(x / 120.0).astype(int)
    b[b == 3] = 2
    n = angles_rad.shape[0]
    counts = np.stack([(b == k).sum(axis=0) for k in range(3)], axis=0).astype(float)  # 3,n
    p = counts / n
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(p > 0, p * np.log(p), 0.0)
    entropy = -terms.sum(axis=0) / np.log(3.0)
    return cv, p, p.max(axis=0), entropy


def main():
    warnings.filterwarnings("ignore", category=RuntimeWarning, message="Mean of empty slice")
    t_start = time.time()
    records = []
    control = {}
    for prot in PROTS:
        L = None
        cov = pd.read_csv(COVDIR / f"{prot}_conventional_covariates.csv")
        L = len(cov)
        resnames = [None] * L
        # accumulate per-replica per-torsion arrays
        acc = {k: {"cv": [], "p": [], "dom": [], "ent": []} for k in FUNCS}
        for r in REPS:
            t0 = time.time()
            pdb = RAW / prot / f"{prot}.pdb"
            xtc = RAW / prot / f"{prot}_prod_R{r}_fit.xtc"
            traj = md.load_xtc(str(xtc), top=str(pdb))
            t = np.round(traj.time.astype(float), 6)
            idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
            if len(set(idx.tolist())) != 100:
                raise RuntimeError(f"P100 frame selection not unique for {prot} R{r}")
            sub = traj[idx]
            del traj
            if resnames[0] is None:
                for res in sub.topology.residues:
                    resnames[res.index] = res.name
            for k, fn in FUNCS.items():
                atom_idx, angles = fn(sub)
                cv_k, p_k, dom_k, ent_k = circular_stats(angles)
                cv = np.full(L, np.nan); p = np.full((3, L), np.nan)
                dom = np.full(L, np.nan); ent = np.full(L, np.nan)
                for j, row in enumerate(atom_idx):
                    ri = sub.topology.atom(int(row[0])).residue.index
                    cv[ri] = cv_k[j]; p[:, ri] = p_k[:, j]; dom[ri] = dom_k[j]; ent[ri] = ent_k[j]
                acc[k]["cv"].append(cv); acc[k]["p"].append(p); acc[k]["dom"].append(dom); acc[k]["ent"].append(ent)
                if k == "chi1":
                    ref = cov[f"R{r}_chi1"].to_numpy(dtype=float)
                    diff = np.nanmax(np.abs(cv - ref)) if np.any(np.isfinite(ref)) else np.nan
                    # also ensure NaN pattern identical
                    same_nan = np.array_equal(np.isnan(cv), np.isnan(ref))
                    control.setdefault(prot, {})[f"R{r}"] = {"max_abs_diff_vs_corrected_covariate": float(diff), "same_nan_pattern": bool(same_nan), "n_with_angle": int(np.isfinite(cv).sum())}
                    # mdtraj returns float32 dihedral angles; agreement to <1e-5 is exact to
                    # the storage precision of the corrected covariate table.
                    if not same_nan or not (diff < 1e-5):
                        raise RuntimeError(f"chi1 positive control failed {prot} R{r}: diff={diff} same_nan={same_nan}")
            print(f"{prot} R{r}: chi1 n={int(np.isfinite(acc['chi1']['cv'][-1]).sum())} chi2 n={int(np.isfinite(acc['chi2']['cv'][-1]).sum())} chi3 n={int(np.isfinite(acc['chi3']['cv'][-1]).sum())} ({time.time()-t0:.1f}s)", flush=True)
        df = pd.DataFrame({"chain": prot, "residue_index": np.arange(L), "resname": resnames})
        for k in FUNCS:
            cv = np.stack(acc[k]["cv"], axis=0)          # 3,L
            p = np.stack(acc[k]["p"], axis=0)            # 3,3,L
            dom = np.stack(acc[k]["dom"], axis=0)
            ent = np.stack(acc[k]["ent"], axis=0)
            mean = np.nanmean(cv, axis=0)
            df[f"{k}_circvar_mean"] = mean
            df[f"{k}_has_angle"] = np.isfinite(mean)
            for i, r in enumerate(REPS):
                df[f"{k}_R{r}_circvar"] = cv[i]
            df[f"{k}_gplus_occ_mean"] = np.nanmean(p[:, 0, :], axis=0)
            df[f"{k}_trans_occ_mean"] = np.nanmean(p[:, 1, :], axis=0)
            df[f"{k}_gminus_occ_mean"] = np.nanmean(p[:, 2, :], axis=0)
            df[f"{k}_dominant_occ_mean"] = np.nanmean(dom, axis=0)
            df[f"{k}_occ_entropy_mean"] = np.nanmean(ent, axis=0)
            # chi1 mean must equal corrected covariate
            if k == "chi1":
                ref = cov["chi1_circvar"].to_numpy(dtype=float)
                d = np.nanmax(np.abs(mean - ref))
                control[prot]["mean_vs_cov_chi1_circvar_max_abs_diff"] = float(d)
                if not d < 1e-5:
                    raise RuntimeError(f"chi1 mean mismatch {prot}: {d}")
        records.append(df)
    raw = pd.concat(records, ignore_index=True)
    # canonical overwrite
    raw.to_csv(OUTDIR / "raw_sidechain_rotamer_chi123.csv", index=False)

    # refresh appended columns in merged corrected per-residue table
    merged_path = OUTDIR / "cross_model_disagreement_with_chi123.csv"
    m = pd.read_csv(merged_path)
    add_cols = [c for c in raw.columns if c not in ("chain", "residue_index", "resname", "chi1_R1_circvar", "chi1_R2_circvar", "chi1_R3_circvar")]
    # drop every previously appended chi column (all raw columns except keys)
    raw_chi_cols = [c for c in raw.columns if c not in ("chain", "residue_index", "resname")]
    m = m.drop(columns=[c for c in raw_chi_cols if c in m.columns])
    m = m.merge(raw[["chain", "residue_index"] + raw_chi_cols], on=["chain", "residue_index"], how="left", validate="one_to_one")
    m.to_csv(merged_path, index=False)
    # verification: corrected chi1 raw value equals covariate-derived chi1_circvar column
    if "chi1_circvar" in m.columns:
        d = np.nanmax(np.abs(m["chi1_circvar_mean"].to_numpy() - m["chi1_circvar"].to_numpy()))
        control["merged_chi1_circvar_mean_vs_corrected_chi1_circvar_max_abs_diff"] = float(d)
        if not d < 1e-5:
            raise RuntimeError(f"merged chi1 mismatch: {d}")
    prov = {"script": "05-analysis/scripts/audit_sidechain_torsions.py", "ran_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "mdtraj_version": md.__version__, "numpy_version": np.__version__, "protocol": "P100 frames at nearest saved trajectory times 1..100 ns per replica; circular variance = 1-|mean_t exp(i theta)|; group mean over R1-R3; occupancy bins [0,120) g+, [120,240) trans, [240,360) g-; dominant occupancy=max well fraction per replica; entropy normalized by ln3; values reported as arithmetic means over replicas", "positive_control_chi1_vs_corrected_conventional_covariates": control, "n_residues": {p: int((raw.chain == p).sum()) for p in PROTS}, "n_with_angle": {k: int(raw[f"{k}_has_angle"].sum()) for k in FUNCS}, "wall_seconds": round(time.time() - t_start, 1)}
    (OUTDIR / "raw_sidechain_rotamer_chi123.provenance.json").write_text(json.dumps(prov, indent=1), encoding="utf-8")
    print(json.dumps(control, indent=1))
    print("wrote", OUTDIR / "raw_sidechain_rotamer_chi123.csv", "rows", len(raw), "wall", round(time.time()-t_start,1))


if __name__ == "__main__":
    main()
