#!/usr/bin/env python3
"""Associate continuous latent divergence BW_z with independent physical/SLAE readouts (pilot)."""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd
from scipy.stats import spearmanr

RES = Path(__file__).resolve().parent / "results"


def main() -> None:
    lat = pd.read_csv(RES / "pilot_continuous_latent_metrics.csv")
    names = {
        "BW_phi_psi": ("pilot_phi_psi_replica_metrics.csv", "BW_phi_psi"),
        "phi_psi_energy_BW": ("pilot_phi_psi_energy_distance.csv", "BW_energy"),
        "ca_local_energy_BW": ("pilot_ca_local_geometry_energy.csv", "BW_energy"),
        "ca_shell_energy_BW": ("pilot_ca_neighbor_shell_energy.csv", "BW_energy"),
    }
    summary = {}
    for prot in ("2qev_A", "3mx7_A"):
        g = lat[lat.protein == prot][["protein", "residue_index", "BW_z", "rdet_L0_strict"]].copy()
        for outname, (fn, col) in names.items():
            m = pd.read_csv(RES / fn)
            m = m[m.protein == prot][["residue_index", col]].rename(columns={col: outname})
            g = g.merge(m, on="residue_index", how="left")
        s = pd.read_csv(RES / "pilot_residue_sensors_extended.csv")
        s = s[s.protein == prot].groupby("residue_index").agg(ca_rmsf_A=("ca_rmsf_A", "mean"), chi1_circvar=("chi1_circvar", "mean"),
                                                              rsa_median=("rsa_median", "mean"), slae_disp=("slae_disp", "mean"),
                                                              slae_mean_norm=("slae_mean_norm", "mean"), slae_rel=("rel_disp", "mean"),
                                                              slae_ang=("angular_disp", "mean")).reset_index()
        g = g.merge(s, on="residue_index", how="left")
        rec = {}
        for c in g.columns:
            if c in ("protein", "residue_index", "BW_z", "rdet_L0_strict"):
                continue
            h = g[["BW_z", c]].dropna()
            rec[c] = {"spearman_rho": float(spearmanr(h.BW_z, h[c]).statistic), "n": int(len(h))}
        q90 = g.BW_z.quantile(0.90)
        summary[prot] = {"associations": rec, "bwz_q90": float(q90),
                         "rdet_in_top10pct": int((g.rdet_L0_strict & (g.BW_z >= q90)).sum()),
                         "n_rdet": int(g.rdet_L0_strict.sum()), "n_top10pct": int((g.BW_z >= q90).sum())}
    (RES / "pilot_continuous_latent_associations.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
