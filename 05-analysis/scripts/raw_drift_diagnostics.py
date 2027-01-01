#!/usr/bin/env python3
"""Raw structural drift diagnostics for the RNase A temporal regime.

Computes per replica/window: C-alpha RMSD to the starting frame and radius of
gyration (Angstrom). Computes across-replica circular-mean phi/psi divergence
per residue/window from all saved frames. Outputs window-level summaries and
correlates hotspot torsion divergence with latent residual-z windows.
"""
from __future__ import annotations
import json
from pathlib import Path
import mdtraj as md
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data/raw/atlas/extracted/7rsa_A"
OUT = ROOT / "05-analysis/results/rnase_drift_diagnostics"
OUT.mkdir(parents=True, exist_ok=True)
WINDOWS = [(i * 5 + 1, i * 5 + 20) for i in range(17)]
HOTSPOTS = [101, 118, 32, 15, 16, 28, 14, 121, 87, 24, 41, 48, 12, 119]


def main():
    dr = {}
    tor = {}
    for r in (1, 2, 3):
        traj = md.load_xtc(str(RAW / f"7rsa_A_prod_R{r}_fit.xtc"), top=str(RAW / "7rsa_A.pdb"))
        t = np.round(traj.time.astype(float), 6)
        ca = np.array([next(a.index for a in res.atoms if a.name == "CA") for res in traj.topology.residues])
        rmsd = md.rmsd(traj, traj, frame=0, atom_indices=ca, precentered=False).astype(float) * 10.0
        rg = md.compute_rg(traj).astype(float) * 10.0
        iphi, phi = md.compute_phi(traj); ipsi, psi = md.compute_psi(traj)
        L = traj.n_residues
        for w, (a, b) in enumerate(WINDOWS):
            mask = (t >= a * 1000 - 1) & (t < (b + 1) * 1000 - 1)
            dr[(r, w)] = {"rmsd_mean_A": float(rmsd[mask].mean()), "rmsd_end_A": float(rmsd[mask][-1]), "rg_mean_A": float(rg[mask].mean())}
            for kind, ang, idx, col in (("phi", phi, iphi, 1), ("psi", psi, ipsi, 0)):
                ms = np.sin(ang[mask]).mean(axis=0); mc = np.cos(ang[mask]).mean(axis=0)
                for k, row in enumerate(idx):
                    ri = traj.topology.atom(int(row[col])).residue.index
                    tor[(r, w, kind, int(ri))] = (float(ms[k]), float(mc[k]))
        print("R", r, "loaded", traj.n_frames, "frames; final RMSD", round(float(rmsd[-1]), 2), "A", flush=True)
    drows = []
    for w, (a, b) in enumerate(WINDOWS):
        rec = {"window": w + 1, "start_ns": a, "end_ns": b}
        for r in (1, 2, 3):
            rec[f"R{r}_rmsd_mean_A"] = dr[(r, w)]["rmsd_mean_A"]
            rec[f"R{r}_rmsd_end_A"] = dr[(r, w)]["rmsd_end_A"]
            rec[f"R{r}_rg_mean_A"] = dr[(r, w)]["rg_mean_A"]
        drows.append(rec)
    dfr = pd.DataFrame(drows)
    dfr.to_csv(OUT / "rnase_rmsd_rg_windows.csv", index=False)
    # Across-replica circular divergence per residue/window: 1 - resultant length of replica mean unit vectors.
    L = 124
    rows = []
    for w in range(17):
        for ri in range(L):
            sp = []
            for kind in ("phi", "psi"):
                vs = [tor[(r, w, kind, ri)] for r in (1, 2, 3) if (r, w, kind, ri) in tor]
                if len(vs) == 3:
                    sx = np.mean([v[0] for v in vs]); cx = np.mean([v[1] for v in vs]); sp.append(1 - np.sqrt(sx * sx + cx * cx))
            if sp:
                rows.append({"window": w + 1, "start_ns": WINDOWS[w][0], "residue_index": ri, "resid_internal": ri + 1, "torsion_div": float(np.mean(sp))})
    dt = pd.DataFrame(rows)
    dt.to_csv(OUT / "rnase_torsion_divergence_by_window.csv", index=False)
    glob = dt.groupby("window").agg(global_mean_torsion_div=("torsion_div", "mean"), global_median=("torsion_div", "median")).reset_index()
    # Hotspot residue IDs in ATLAS likely match sequence numbering; report both assumed resid and internal index columns.
    hotrows = []
    for r in HOTSPOTS:
        ri = r - 1
        sub = dt[dt.residue_index == ri][["window", "torsion_div"]].rename(columns={"torsion_div": f"hot{r}"})
        hotrows.append(sub.set_index("window"))
    dto = pd.concat(hotrows, axis=1).reset_index()
    out = glob.merge(dto, on="window")
    dfr2 = dfr.merge(out, on="window")
    dfr2.to_csv(OUT / "rnase_window_summary.csv", index=False)
    print(dfr2[["window", "start_ns", "R1_rmsd_mean_A", "R2_rmsd_mean_A", "R3_rmsd_mean_A", "global_mean_torsion_div", "hot101", "hot118", "hot32"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    # Correlate each hotspot torsion divergence time series with that residue's latent window residual z.
    lat = pd.read_csv(ROOT / "05-analysis/results/window_spectrum_7rsa/7rsa_A_sliding20_residual.csv")
    corr = {}
    for r in HOTSPOTS:
        sub = lat[lat.resid == r][["window", "window_resid_z"]].merge(dt[dt.residue_index == r - 1][["window", "torsion_div"]], on="window")
        if len(sub) == 17:
            corr[str(r)] = {"spearman_torsion_vs_latent_resid": float(spearmanr(sub.torsion_div, sub.window_resid_z).statistic)}
    # Global divergence time trend.
    corr["global_torsion_windows_trend"] = {"spearman_window_vs_global_torsion_div": float(spearmanr(dfr2.window, dfr2.global_mean_torsion_div).statistic)}
    (OUT / "rnase_drift_summary.json").write_text(json.dumps({"hotspot_correlations": corr, "final_rmsd_A": {f"R{r}": dr[(r, 16)]["rmsd_end_A"] for r in (1, 2, 3)}, "rg_range_A": dfr2[[f"R{r}_rg_mean_A" for r in (1, 2, 3)]].agg(["min", "max"]).to_dict()}, indent=2), encoding="utf-8")
    print(json.dumps(corr, indent=2))


if __name__ == "__main__":
    main()
