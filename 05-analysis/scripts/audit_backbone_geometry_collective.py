#!/usr/bin/env python3
"""Higher-order raw backbone geometry audit: DSSP secondary-structure occupancy and collective Cα modes.

Tier 0 exploratory raw-coordinate descriptors on identical P100 frames (1..100 ns nearest saved)
of ATLAS v2 raw trajectories R1-R3 for 3dau_A,7rsa_A,2pu9_A.

Metrics per residue
-------------------
- dssp_H_occ, dssp_E_occ, dssp_C_occ: fraction of P100 frames assigned by mdtraj.compute_dssp
  (simplified=True: H helix incl. G/I collapses, E strand incl. B, C coil/turn/bend/blank),
  averaged over replicas.
- Collective Cα modes: Cα coordinates (Å) from all 300 P100 frames (R1-R3) per protein are
  mean-centred globally; SVD of the 300 x 3L matrix. Eigenvalues λ_k = s_k²/(n-1).
  For each residue i, total mean-square displacement = sum over xyz of variance across frames.
  topK variance contribution = sum_{k<=K} λ_k (v_{k,i,x}²+v_{k,i,y}²+v_{k,i,z}²).
  ca_pca_top10_var_fraction = top10 contribution / total variance per residue
  ca_pca_top10_rms_A = sqrt(top10 contribution) (collective displacement RMS captured by top10)
  ca_pca_top1_var_fraction analogous K=1.
This is one collective-correlated-displacement descriptor, not an exhaustive higher-order
geometry; global PCA across pooled replicas can mix replica-difference and within-replica
motion. Exploratory only.

Outputs canonical:
  dssp_secondary_structure_occupancy.csv
  backbone_geometry_collective_profiles.csv
  backbone_geometry_collective_profiles.provenance.json
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
REPS = (1, 2, 3)
TOPK = 10


def main():
    t0 = time.time(); rows = []; global_pca = {}
    for prot in PROTS:
        ca_frames = []; dssp_frames = []
        for r in REPS:
            traj = md.load_xtc(str(RAW / prot / f"{prot}_prod_R{r}_fit.xtc"), top=str(RAW / prot / f"{prot}.pdb"))
            t = np.round(traj.time.astype(float), 6)
            idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
            assert len(set(idx.tolist())) == 100
            sub = traj[idx]; del traj
            ca_idx = sub.topology.select("protein and name CA")
            assert len(ca_idx) == sub.n_residues
            ca_frames.append(sub.xyz[:, ca_idx, :].astype(np.float64) * 10.0)  # nm -> Å
            dssp = md.compute_dssp(sub, simplified=True)
            dssp_frames.append(dssp)
            if r == 1:
                residues = list(sub.topology.residues)
                rid = np.array([res.resSeq for res in residues]); rn = np.array([res.name for res in residues])
        ca = np.concatenate(ca_frames, axis=0)  # 300,L,3 Å
        n, L, _ = ca.shape
        X = ca.reshape(n, L * 3)
        Xc = X - X.mean(axis=0, keepdims=True)
        U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
        eig = (S ** 2) / (n - 1)
        total_var_res = Xc.reshape(n, L, 3).var(axis=0, ddof=1).sum(axis=1)  # Å² per residue (diagonal variance)
        def contrib(K):
            return ((Vt[:K].reshape(K, L, 3) ** 2) * eig[:K, None, None]).sum(axis=0).sum(axis=1)
        c10 = contrib(TOPK); c1 = contrib(1)
        frac10 = c10 / total_var_res; frac1 = c1 / total_var_res
        # DSSP occupancy average across replicas
        occ = {k: np.mean([(d == k).mean(axis=0) for d in dssp_frames], axis=0) for k in ["H", "E", "C"]}
        rows.append(pd.DataFrame({"chain": prot, "residue_index": np.arange(L), "resid": rid, "resname": rn, "dssp_H_occ": occ["H"], "dssp_E_occ": occ["E"], "dssp_C_occ": occ["C"], "ca_pca_top10_var_fraction": frac10, "ca_pca_top10_rms_A": np.sqrt(c10), "ca_pca_top1_var_fraction": frac1, "ca_total_var_A2": total_var_res}))
        global_pca[prot] = {"n_frames": int(n), "n_residues": int(L), "top10_eigenvalue_sum_A2": float(eig[:TOPK].sum()), "total_variance_sum_A2": float(eig.sum()), "top10_fraction_of_total_coordinate_variance": float(eig[:TOPK].sum() / eig.sum()), "top1_fraction_of_total_coordinate_variance": float(eig[0] / eig.sum()), "top10_eigenvalues_A2": [float(x) for x in eig[:TOPK]]}
        print(prot, "n", n, "L", L, "top10 variance frac", round(float(eig[:TOPK].sum() / eig.sum()), 3), "wall", round(time.time() - t0, 1), flush=True)
    geom = pd.concat(rows, ignore_index=True)
    geom.to_csv(OUT / "backbone_geometry_collective_profiles.csv", index=False)
    geom[["chain", "residue_index", "resid", "resname", "dssp_H_occ", "dssp_E_occ", "dssp_C_occ"]].to_csv(OUT / "dssp_secondary_structure_occupancy.csv", index=False)
    prov = {"script": "05-analysis/scripts/audit_backbone_geometry_collective.py", "ran_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "mdtraj_version": md.__version__, "numpy_version": np.__version__, "frames": "P100 per replica at nearest saved times 1..100 ns, R1-R3 pooled per protein", "dssp": "mdtraj.compute_dssp(simplified=True) on each replica P100; occupancy fraction per class averaged over replicas", "pca": "SVD of globally mean-centred concatenated Cα Cartesian coordinates (Å), 300 frames x 3L; eigenvalues s^2/(n-1); per-residue variance contributions from topK loadings; topK=10 prespecified; exploratory", "global_pca": global_pca, "wall_seconds": round(time.time() - t0, 1)}
    (OUT / "backbone_geometry_collective_profiles.provenance.json").write_text(json.dumps(prov, indent=1), encoding="utf-8")
    print("wrote", len(geom), "rows wall", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
