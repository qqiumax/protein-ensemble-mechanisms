#!/usr/bin/env python3
"""CPU-only raw-geometry probe of the 2pu9_A high-residual active-site cluster.

Uses original ATLAS full trajectories, no GPU/model calls. Tests whether the
continuous latent residual is simply raw backbone dihedral variance and whether
redox-active Cys50-Cys80 S-gamma geometry differs between replicas.
"""
from __future__ import annotations
from pathlib import Path
import json
import mdtraj as md
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data/raw/atlas/extracted/2pu9_A"
RES = ROOT / "05-analysis/results"
OUT = RES / "cpu_geometry_2pu9"
OUT.mkdir(exist_ok=True)


def main():
    perrep = {}
    sgrows = []
    for r in (1, 2, 3):
        traj = md.load_xtc(str(RAW / f"2pu9_A_prod_R{r}_fit.xtc"), top=str(RAW / "2pu9_A.pdb"))
        assert traj.n_frames == 10001 and traj.n_residues == 110
        iphi, phi = md.compute_phi(traj); ipsi, psi = md.compute_psi(traj)
        pcv = np.full(110, np.nan); qcv = np.full(110, np.nan)
        for row, ang in zip(iphi, phi):
            ri = traj.topology.atom(int(row[1])).residue.index
            pcv[ri] = 1 - np.abs(np.exp(1j * ang).mean())
        for row, ang in zip(ipsi, psi):
            ri = traj.topology.atom(int(row[0])).residue.index
            qcv[ri] = 1 - np.abs(np.exp(1j * ang).mean())
        perrep[r] = pd.DataFrame({"residue_index": np.arange(110), "resid": np.arange(1, 111),
                                  f"phi_cv_R{r}": pcv, f"psi_cv_R{r}": qcv})
        # SG-SG distances for selected cysteine pairs (Angstrom).
        sg = {res.resSeq: next(a.index for a in res.atoms if a.name == "SG")
              for res in traj.topology.residues if res.name in ("CYS", "CYX")}
        for a, b in [(50, 80), (48, 67), (48, 69), (67, 69), (48, 78), (67, 78), (69, 78), (78, 80)]:
            if a in sg and b in sg:
                d = md.compute_distances(traj, [[sg[a], sg[b]]]).ravel() * 10.0
                sgrows.append({"replica": r, "resA": a, "resB": b, "median_A": float(np.median(d)), "mean_A": float(d.mean()),
                               "sd_A": float(d.std()), "min_A": float(d.min()), "max_A": float(d.max()),
                               "frac_below_2p5A": float((d < 2.5).mean()), "frac_below_3p0A": float((d < 3.0).mean())})
        print("processed replica", r, "SG atoms", sorted(sg), flush=True)
    df = perrep[1]
    for r in (2, 3): df = df.merge(perrep[r], on=["residue_index", "resid"])
    for kind in ("phi_cv", "psi_cv"):
        df[f"{kind}_mean"] = df[[f"{kind}_R{r}" for r in (1, 2, 3)]].mean(axis=1)
        df[f"{kind}_rep_sd"] = df[[f"{kind}_R{r}" for r in (1, 2, 3)]].std(axis=1)
    df["raw_dihedral_cv_sum"] = df.phi_cv_mean + df.psi_cv_mean
    lat = pd.read_csv(RES / "panel_scan/2pu9_A_latent_residual_table.csv")
    m = lat.merge(df[["residue_index", "phi_cv_mean", "psi_cv_mean", "raw_dihedral_cv_sum", "phi_cv_rep_sd", "psi_cv_rep_sd"]], on="residue_index")
    sg = pd.DataFrame(sgrows); sg.to_csv(OUT / "2pu9_sg_distances.csv", index=False)
    rec = {"n": int(len(m)), "spearman_raw_dihedral_vs_latent": {}}
    for x in ["phi_cv_mean", "psi_cv_mean", "raw_dihedral_cv_sum", "phi_cv_rep_sd", "psi_cv_rep_sd"]:
        rec["spearman_raw_dihedral_vs_latent"][x] = {y: {"spearman": float(spearmanr(m[[x, y]].dropna()[x], m[[x, y]].dropna()[y]).statistic), "n": int(len(m[[x, y]].dropna()))} for y in ["BW_z", "resid_z", "CA_RMSF_A", "rsa_median"]}
    rec["raw_dihedral_percentile_of_latent_top"] = {}
    m["raw_dihedral_pct"] = m.raw_dihedral_cv_sum.rank(pct=True) * 100
    for r in [3, 72, 73, 75, 77, 78, 79, 80, 81, 108]:
        row = m[m.resid == r].iloc[0]
        rec["raw_dihedral_percentile_of_latent_top"][str(r)] = {"resname": row.resname, "resid_z": float(row.resid_z), "BW_z": float(row.BW_z), "raw_phi_cv_mean": float(row.phi_cv_mean), "raw_psi_cv_mean": float(row.psi_cv_mean), "raw_dihedral_cv_sum": float(row.raw_dihedral_cv_sum), "raw_dihedral_percentile": float(row.raw_dihedral_pct), "CA_RMSF_A": float(row.CA_RMSF_A)}
    rec["sg_distance_summary_selected"] = sg[sg.apply(lambda x: (x.resA, x.resB) in [(50, 80), (48, 78), (67, 78), (69, 78), (78, 80)], axis=1)].to_dict("records")
    (OUT / "2pu9_cpu_geometry_summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    m.to_csv(OUT / "2pu9_raw_dihedral_vs_latent.csv", index=False)
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
