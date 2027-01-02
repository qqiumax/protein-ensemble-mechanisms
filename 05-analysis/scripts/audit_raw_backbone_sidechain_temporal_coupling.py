#!/usr/bin/env python3
"""Tier-0 exploratory raw temporal backbone->sidechain coupling target (goal round 55).

For each of 3 discovery proteins x R1-R3 ATLAS all-atom trajectories, take P100 frames, raw phi/psi (own residue) and chi1 angles. Define model-free held-out time-block predictability: a Ridge map from backbone torsion embedding [sin/cos phi, sin/cos psi] to sidechain [sin/cos chi1] evaluated by 5 contiguous time-block CV; score = max(0, OOS R2 averaged over sin/cos chi1), averaged over replicas. This asks whether local backbone torsional state predicts sidechain rotamer geometry out of sample in time, beyond static marginals. Then (separate quick model) test ENS/SLAE residual/temporal features vs this raw coupling controlling conventional flexibilities. No model introspection, no frozen wave scoring. Single discovery dataset, autocorrelated frames, small3 proteins; exploratory only.
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np, pandas as pd, mdtraj as md
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = Path(__file__).resolve().parents[2]; RAW = ROOT / "04-data/raw/atlas/extracted"; OUT = ROOT / "05-analysis/results/prediction_pilot"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]


def r2_oos_timeblocks(X, Y, n_splits=5, alpha=1.0):
    # contiguous blocked CV; frames are autocorrelated, this is conservative relative to random CV
    n = len(X); edges = np.linspace(0, n, n_splits + 1).astype(int); sse = 0.0; sst = ((Y - Y.mean(0)) ** 2).sum()
    for k in range(n_splits):
        te = np.arange(edges[k], edges[k + 1]); tr = np.setdiff1d(np.arange(n), te)
        m = make_pipeline(StandardScaler(), Ridge(alpha=alpha)); m.fit(X[tr], Y[tr]); pred = m.predict(X[te]); sse += ((Y[te] - pred) ** 2).sum()
    return float(1 - sse / sst) if sst > 0 else np.nan


def main():
    t0 = time.time(); rows = []; logs = []
    for prot in PROTS:
        per_res = {}
        for rep in (1, 2, 3):
            traj = md.load_xtc(str(RAW / prot / f"{prot}_prod_R{rep}_fit.xtc"), top=str(RAW / prot / f"{prot}.pdb")); n = traj.n_frames
            # P100 = evenly spaced at 1,2,...100 ns; discovery raw fit has 10001 frames at 10 ps; fallback generic linspace to nearest indices
            # ATLAS fit trajectories here have 10001 frames every 10 ps (0..100000 ps); P100 = frames 100,200,...,10000 (1000..100000 ps).
            idx = np.arange(100, n, 100, dtype=int)
            if len(idx) != 100:
                idx = np.unique(np.round(np.linspace(n * 0.01, n - 1, 100)).astype(int))
            sub = traj[idx]
            atoms = list(sub.topology.atoms)
            pi, ph = md.compute_phi(sub); si, ps = md.compute_psi(sub); ci, ch = md.compute_chi1(sub)
            phi_res = np.array([atoms[int(i)].residue.index for i in pi[:, 1]], int); psi_res = np.array([atoms[int(i)].residue.index for i in si[:, 0]], int); chi_res = np.array([atoms[int(i)].residue.index for i in ci[:, 1]], int)
            phi_map = {int(r): ph[:, k] for k, r in enumerate(phi_res)}; psi_map = {int(r): ps[:, k] for k, r in enumerate(psi_res)}; chi_map = {int(r): ch[:, k] for k, r in enumerate(chi_res)}
            for ri in sorted(set(phi_map) & set(psi_map) & set(chi_map)):
                P = np.column_stack([np.sin(phi_map[ri]), np.cos(phi_map[ri]), np.sin(psi_map[ri]), np.cos(psi_map[ri])]); C = np.column_stack([np.sin(chi_map[ri]), np.cos(chi_map[ri])])
                # remove no mean here: Ridge handles intercept and R2 centred; sin/cos representative
                sc = max(0.0, r2_oos_timeblocks(P, C)); per_res.setdefault(ri, []).append(sc)
            del traj, sub, ph, ps, ch
            logs.append(f"{prot} R{rep}: frames={n} phi={len(phi_res)} psi={len(psi_res)} chi1={len(chi_res)}")
        for ri, vals in per_res.items(): rows.append({"chain": prot, "residue_index": ri, "raw_backbone_to_chi1_OOS_R2_mean": float(np.mean(vals)), "raw_backbone_to_chi1_OOS_R2_max_rep": float(np.max(vals)), "n_reps": len(vals), "rep_scores": json.dumps([round(float(v), 4) for v in vals])})
        print(prot, "residues", len(per_res), "elapsed", round(time.time() - t0, 1), flush=True)
    out = pd.DataFrame(rows); out.to_csv(OUT / "raw_backbone_to_chi1_temporal_coupling_discovery.csv", index=False)
    summary = {"tier": "Tier0 exploratory raw temporal coupling target; discovery only; P100 autocorrelated frames, blocked CV conservative, score clipped at0;3 proteins", "n_residues": len(out), "mean_coupling": float(out.raw_backbone_to_chi1_OOS_R2_mean.mean()), "positive_fraction": float((out.raw_backbone_to_chi1_OOS_R2_mean > 0.01).mean()), "formula": "max(0, OOS R2 of Ridge predicting sin/cos chi1 from sin/cos own phi/psi across contiguous time blocks), averaged over3 replicas", "logs": logs}
    (OUT / "raw_backbone_to_chi1_temporal_coupling_metadata.json").write_text(json.dumps(summary, indent=1), encoding="utf-8"); print(summary)


if __name__ == "__main__":
    main()
