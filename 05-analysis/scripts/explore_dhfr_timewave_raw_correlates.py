#!/usr/bin/env python3
"""Overnight exploratory (round 30): concurrent raw regional correlates of DHFR model-derived temporal waves in discovery data only.

No independent MD; no confirmatory p-values; 17 overlapping windows not independent. Uses raw regional target tables from round29 and canonical DHFR smoothed window residuals E/A plus C/D. Reports Spearman correlations within each frozen region (window-aggregated over replicas). Purpose: interpret what the temporal waves physically track on discovery data before independent validation. Outputs under results/prediction_pilot/.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "05-analysis/results/prediction_pilot"
REGIONS = {"Met20_end": (22, 26), "FG_core": (119, 123), "Cterm": (142, 150)}
RAWCOLS = ["raw_region_CA_RMSF_A", "raw_phi_circvar_mean", "raw_psi_circvar_mean", "global_CA_RMSD_to_first_A", "global_Rg_A", "contact_Met20_end--Cterm_mean_A", "contact_Met20_end--Cterm_min_A", "contact_Met20_end--FG_core_mean_A", "contact_FG_core--Cterm_mean_A", "contact_FG_core--Cterm_min_A"]
LABELS = {"raw_region_CA_RMSF_A": "raw region CA RMSF", "raw_phi_circvar_mean": "raw phi circular variance", "raw_psi_circvar_mean": "raw psi circular variance", "global_CA_RMSD_to_first_A": "global CA RMSD to first frame", "global_Rg_A": "global Rg", "contact_Met20_end--Cterm_mean_A": "contact Met20-end--Cterm mean", "contact_Met20_end--Cterm_min_A": "contact Met20-end--Cterm min", "contact_Met20_end--FG_core_mean_A": "contact Met20-end--FG-core mean", "contact_FG_core--Cterm_mean_A": "contact FG-core--Cterm mean", "contact_FG_core--Cterm_min_A": "contact FG-core--Cterm min"}


def main():
    w = pd.read_csv(OUT / "dhfr_raw_regional_dynamics_windows.csv")
    num = [c for c in w.select_dtypes(include=[np.number]).columns if c not in ("replica", "window", "start_ns", "end_ns")]
    raw = w.groupby(["window", "region"])[num].mean().reset_index()
    mod = pd.read_csv(ROOT / "05-analysis/results/slae_panel/dhfr_slae_ensembits_window_joint.csv")
    mod["E"] = mod.ens_resid_z; mod["A"] = mod.slae_angular_resid_z; mod["C"] = (mod.E + mod.A) / 2; mod["D"] = mod.E - mod.A
    parts = []
    for name, (a, b) in REGIONS.items():
        g = mod[(mod.resid >= a) & (mod.resid <= b)].groupby("window")[["E", "A", "C", "D"]].mean().reset_index(); g["region"] = name; parts.append(g)
    d = raw.merge(pd.concat(parts), on=["window", "region"], how="inner"); assert len(d) == 51
    d.to_csv(OUT / "dhfr_timewave_raw_correlates_discovery_windows.csv", index=False)
    summary = {"tier": "Tier0 exploratory discovery-only concurrent correlates; 17 overlapping windows per region, not independent; no causal/mechanism or confirmatory claim", "n_rows": len(d), "raw_columns": RAWCOLS, "correlations": {}}
    lines = ["# DHFR model-derived temporal waves: exploratory concurrent raw regional correlates in discovery data only (goal round 30 overnight)", "", "Date: 2027-01-02. Uses existing corrected discovery data only; 17 overlapping 20 ns windows per region averaged over three replicas for raw metrics; overlapping windows autocorrelated and discovery trajectory already used to define frozen regions. **Tier0 exploratory physical interpretation, not independent validation, not mechanism/causation.** No new MD/model run. Raw contacts are CA minimum/mean distances between frozen regions; phi/psi are raw circular variances within windows.", "", "| Region | Wave | Raw CA RMSF | phi circvar | psi circvar | global RMSD | Rg | contact Met20–Cterm mean | contact Met20–FG mean | contact FG–Cterm mean |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for reg in REGIONS:
        g = d[d.region == reg]; summary["correlations"][reg] = {}
        for m in ["E", "A", "C", "D"]:
            rec = {}; cells = []
            for c in ["raw_region_CA_RMSF_A", "raw_phi_circvar_mean", "raw_psi_circvar_mean", "global_CA_RMSD_to_first_A", "global_Rg_A", "contact_Met20_end--Cterm_mean_A", "contact_Met20_end--FG_core_mean_A", "contact_FG_core--Cterm_mean_A"]:
                z = g[[m, c]].dropna(); rho = float(spearmanr(z[m], z[c]).statistic) if len(z) > 3 else np.nan; rec[c] = None if not np.isfinite(rho) else rho; cells.append("NA" if not np.isfinite(rho) else f"{rho:+.3f}")
            summary["correlations"][reg][m] = rec; lines.append(f"| {reg} | {m} | " + " | ".join(cells) + " |")
    lines += ["", "## Reading notes (exploratory only; signs/values must replicate in independent MD)", "", "- **Met20_end:** ENS residual E wave is negatively associated with raw local CA RMSF (−.47), global CA RMSD (−.49), Rg (−.64), Met20-end–Cterm contact distance (−.49) and Met20-end–FG-core distance (−.57); its mid-window elevation occurs while raw global geometry still relatively compact/contacts closer, before the largest late drift. SLAE A in contrast is positively associated with raw local CA RMSF (+.59), phi/psi circular variance (+.60/+.70) and near-zero with global RMSD. C/D carry mixtures. This suggests ENS E residual is not raw mobility amplitude; it captures backbone geometric differences relative to conventional flexibility, whereas SLAE A wave more closely follows local conformational flexibility.", "- **FG_core:** later ENS E/C/D elevation is strongly concurrent with global CA RMSD (+.73), Rg (+.79), Met20-end–FG-core separation (+.77) and negatively with FG-core–Cterm contact mean (−.51); raw local flexibility/phi−psi also positive (+.42/+.47/+.44 for E). Could reflect genuine late loop remodeling, but raw global drift is a strong inseparable concurrent correlate in discovery; cannot attribute to mechanism.", "- **Cterm:** SLAE A wave correlates very strongly with raw Cterm CA RMSF (+.93), phi/psi circvar (+.72/+.86), global RMSD (+.89), Rg (+.94) and Met20–Cterm separation (+.89). ENS E only moderately (+.46/+.61), so Cterm A wave is largely a representation-specific smooth correlate of raw local flexibility/global drift; C blends both.", "- **Implications:** temporal waves have interpretable physical correlates but are not one phenomenon: ENS residual waves (especially Met20) are not reducible to raw flexibility and may be representation-sensitive local backbone geometry; SLAE A waves track conventional local mobility/global drift more closely. These discovery signs provide hypotheses for the frozen independent validator physical correlations; only independent MD can test whether patterns replicate and are not shared drift artifacts. Do not call mechanism or predictor from this table.", ""]
    (OUT / "dhfr_timewave_raw_correlates_discovery_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "dhfr_timewave_raw_correlates_discovery_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote timewave raw correlate exploratory outputs", len(d))


if __name__ == "__main__":
    main()
