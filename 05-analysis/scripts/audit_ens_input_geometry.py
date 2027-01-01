#!/usr/bin/env python3
"""Helix-backbone deep dive (round 15): reconstruct the literal ENSEMBITS per-frame input descriptor from existing P100 backbones and quantify its local dispersion.

Uses the official archived ENSEMBITS descriptor code (no new MD, no new encoder, no retraining, no external data).
For each residue, across all 300 P100 frames (R1-R3):
- rotation entries of 15 non-self relative neighbor frames: RMS displacement from per-residue mean
- translation entries of those relative frames (Angstrom): RMS displacement
- own backbone phi/psi sin/cos at self slot: chordal RMS displacement
- neighbors' phi/psi sin/cos (15 slots): chordal RMS displacement
- exact K=16 nearest-neighbor set Jaccard overlap within and between replicas (turnover)
- between-replica vs within-replica RMS dispersion of each component.

Then relates these explicit input-space metrics to existing corrected canonical latent residual scores (Tier 0 explanatory).
Outputs under 05-analysis/results/representation_deep_dive/.
"""
from __future__ import annotations
import json, sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr, kruskal
import statsmodels.formula.api as smf
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
REPO = ROOT.parent / ".dsh-verify" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor  # noqa: E402
from ensembits import geometry as G  # noqa: E402

BB = ROOT / "04-data" / "derived" / "panel_backbone"
OUT = ROOT / "05-analysis" / "results" / "representation_deep_dive"
OUT.mkdir(parents=True, exist_ok=True)
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
K = 16
DIM = 256
CONV = "iupac"
CUTOFF = 2.5


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy()
    y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, pred))


def component_rms(x, idx):
    # x: N,L,256 ; idx boolean length256
    z = x[:, :, idx]
    mu = z.mean(axis=0, keepdims=True)
    return np.sqrt(((z - mu) ** 2).mean(axis=(0, 2)))


def main():
    metrics_rows = []
    descriptor_qc = {}
    for chain in PROTS:
        xs = []; edges_all = []
        for rep in (1, 2, 3):
            coords = np.load(BB / f"{chain}_R{rep}_100ns_p100_bb.npy").astype(np.float32)
            ct = torch.from_numpy(coords)
            desc = _descriptor(ct, "cpu", convention=CONV, chain_break_cutoff=CUTOFF).numpy()  # 100,L,256
            rot, trans, mask = G.backbone_frames(ct)
            edges = G.knn_edges(ct, mask, K).numpy()  # 100,L,16
            xs.append(desc); edges_all.append(edges)
            descriptor_qc.setdefault(chain, {})[f"R{rep}"] = {"shape": list(desc.shape), "finite": bool(np.isfinite(desc).all())}
        x = np.concatenate(xs, axis=0)  # 300,L,256
        edges = np.concatenate(edges_all, axis=0)  # 300,L,16
        N, L, _ = x.shape
        reps = np.repeat([0, 1, 2], 100)
        # boolean masks over flattened per-neighbor [rot9, trans3, dih4]
        slot_ids = np.repeat(np.arange(K), 16)
        sub_ids = np.tile(np.arange(16), K)
        rot_mask = (slot_ids >= 1) & (sub_ids < 9)
        trans_mask = (slot_ids >= 1) & (sub_ids >= 9) & (sub_ids < 12)
        own_rot_mask = (slot_ids == 0) & (sub_ids < 9)
        own_dih_mask = (slot_ids == 0) & (sub_ids >= 12)
        nb_dih_mask = (slot_ids >= 1) & (sub_ids >= 12)
        # sanity: self rotation is identity and self translation zero
        x4 = x.reshape(N, L, K, 16)
        qc_self_rot = float(np.max(np.abs(x4[:, :, 0, :9] - np.array([1, 0, 0, 0, 1, 0, 0, 0, 1], dtype=np.float32))))
        qc_self_trans = float(np.max(np.abs(x4[:, :, 0, 9:12])))
        # total RMS around per-residue global mean
        rot_rms = component_rms(x, rot_mask)
        trans_rms = component_rms(x, trans_mask)
        own_dih_rms = component_rms(x, own_dih_mask)
        nb_dih_rms = component_rms(x, nb_dih_mask)
        all_rms = np.sqrt(((x - x.mean(axis=0, keepdims=True)) ** 2).mean(axis=(0, 2)))
        # between vs within replica RMS, per component
        def bw_components(mask):
            z = x[:, :, mask]
            mu_rep = np.stack([z[reps == r].mean(axis=0) for r in range(3)], axis=0)
            mu_all = z.mean(axis=0, keepdims=True)
            within = np.sqrt(((z - mu_rep[reps]) ** 2).mean(axis=(0, 2)))
            between = np.sqrt(((mu_rep - mu_all) ** 2).mean(axis=(0, 2)))
            return within, between
        w_rot, b_rot = bw_components(rot_mask); w_trans, b_trans = bw_components(trans_mask)
        w_dih, b_dih = bw_components(nb_dih_mask | own_dih_mask)
        # neighbor identity turnover exact Jaccard
        jac_within = np.zeros(L); jac_between = np.zeros(L)
        for r in range(L):
            A = np.zeros((N, L), dtype=np.float32)
            # vectorized assignment: for each frame f, mark its 16 neighbor columns
            rr = np.repeat(np.arange(N), K); cc = edges[:, r, :].reshape(-1)
            A[rr, cc] = 1.0
            js_w = []
            for rep in range(3):
                Ar = A[rep * 100:(rep + 1) * 100]
                inter = Ar @ Ar.T
                jac = inter / (2 * K - inter)
                js_w.append((jac.sum() - np.trace(jac)) / (100 * 99))
            jac_within[r] = np.mean(js_w)
            js_b = []
            for a, b in ((0, 1), (0, 2), (1, 2)):
                inter = A[a * 100:(a + 1) * 100] @ A[b * 100:(b + 1) * 100].T
                js_b.append((inter / (2 * K - inter)).mean())
            jac_between[r] = np.mean(js_b)
        descriptor_qc[chain].update({"qc_self_rot_maxerr": qc_self_rot, "qc_self_trans_maxabs": qc_self_trans, "n_frames_total": N})
        for r in range(L):
            metrics_rows.append({"chain": chain, "residue_index": r, "ens_rot_rms": rot_rms[r], "ens_trans_rms_A": trans_rms[r], "ens_own_dih_rms": own_dih_rms[r], "ens_nb_dih_rms": nb_dih_rms[r], "ens_all_rms": all_rms[r], "ens_within_rot_rms": w_rot[r], "ens_between_rot_rms": b_rot[r], "ens_within_trans_rms_A": w_trans[r], "ens_between_trans_rms_A": b_trans[r], "ens_within_dih_rms": w_dih[r], "ens_between_dih_rms": b_dih[r], "ens_knn_jaccard_within": jac_within[r], "ens_knn_jaccard_between": jac_between[r], "ens_knn_turnover": 1 - jac_within[r], "ens_knn_between_drop": jac_within[r] - jac_between[r]})
        print(chain, "descriptor input metrics done", descriptor_qc[chain]["qc_self_rot_maxerr"], descriptor_qc[chain]["qc_self_trans_maxabs"], flush=True)
    met = pd.DataFrame(metrics_rows)
    met["ens_rot_bw_ratio"] = met["ens_between_rot_rms"] / met["ens_within_rot_rms"]
    met["ens_trans_bw_ratio"] = met["ens_between_trans_rms_A"] / met["ens_within_trans_rms_A"]
    met["ens_dih_bw_ratio"] = met["ens_between_dih_rms"] / met["ens_within_dih_rms"]
    met.to_csv(OUT / "ens_input_geometry_metrics.csv", index=False)
    # merge canonical
    can = pd.read_csv(ROOT / "05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv")
    dss = pd.read_csv(ROOT / "05-analysis/results/slae_panel/backbone_geometry_collective_profiles.csv")[["chain", "residue_index", "dssp_H_occ", "dssp_E_occ"]]
    d = can.merge(met, on=["chain", "residue_index"], how="left", validate="one_to_one").merge(dss, on=["chain", "residue_index"], how="left", validate="one_to_one")
    assert len(d) == 393 and d.ens_rot_rms.notna().all()
    d["C_shared"] = (d.resid_z + d.slae_angular_resid_z) / 2; d["D_discord"] = d.resid_z - d.slae_angular_resid_z
    d["logBW"] = np.log(d.BW_z)
    d["SS"] = np.where(d.dssp_H_occ >= .5, "helix", np.where(d.dssp_E_occ >= .5, "strand", "coil"))
    d.to_csv(OUT / "ens_input_geometry_with_canonical.csv", index=False)
    metrics = ["ens_all_rms", "ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover", "ens_knn_jaccard_within", "ens_knn_jaccard_between", "ens_knn_between_drop", "ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_between_trans_rms_A", "ens_within_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_within_dih_rms", "ens_dih_bw_ratio"]
    summary = {"tier": "Tier 0 explanatory old-trajectory audit, in-sample three discovery proteins; no new MD/checkpoint/external data", "script": "05-analysis/scripts/audit_ens_input_geometry.py", "descriptor_source": str(REPO / "ensembits/descriptor.py"), "descriptor_spec": {"K": 16, "D": 256, "convention": CONV, "chain_break_cutoff_A": CUTOFF, "per_neighbor": "[9 rotation entries, 3 translation entries Angstrom, sin phi, cos phi, sin psi, cos psi]", "frames_per_replica": 100}, "qc": descriptor_qc, "n_residues": int(len(d)), "correlations": {}, "by_SS": {}, "by_group": {}, "models": {}}
    lines = ["# Explicit ENSEMBITS input-space geometry of the helix-backbone hypothesis (goal round 16, Tier 0 explanatory)", "", "Date: 2027-01-02. No new MD, no new checkpoints, no retraining, no external data. Reconstructed the literal per-frame ENSEMBITS descriptor with the official archived implementation (`ensembits.descriptor._descriptor`, checkpoint config `dihedral_convention=iupac`, chain-break cutoff 2.5 Å) from existing P100 N/CA/C backbones of R1–R3 (300 frames per protein). Descriptor per residue per frame = K=16 Cα-nearest residues (self +15), each relative frame T_r⁻¹T_j flattened to 9 rotation +3 translation entries (Å) followed by that neighbor's own φ/ψ sin/cos (4), total256 dims. Self slot rotation identity max error and translation max abs are in QC JSON. We then quantified local descriptor dispersion across frames and linked it to corrected canonical ENSEMBITS raw BW_z, residual E (`resid_z`), SLAE residual A (`slae_angular_resid_z`), shared C and discordant D. All associations are observational in-sample; Tier 0 explanatory, not mechanism.", "", f"QC self-slot rotation max error={max(v['qc_self_rot_maxerr'] for v in descriptor_qc.values()):.2g}; self translation max abs={max(v['qc_self_trans_maxabs'] for v in descriptor_qc.values()):.2g}. n={len(d)} residues.", ""]
    # correlations
    lines += ["## 1. Spearman correlations of explicit input-space geometry with ENSEMBITS/SLAE scores and raw CA RMSF", "", "| Input-space metric | raw BW_z | ENS residual E | SLAE residual A | C shared | D discordant | raw CA RMSF |", "|---|---:|---:|---:|---:|---:|---:|"]
    for m in metrics:
        row = {"n": int(d[m].notna().sum())}
        cells = []
        for out in ["BW_z", "resid_z", "slae_angular_resid_z", "C_shared", "D_discord", "CA_RMSF_A"]:
            s = d[[m, out]].dropna(); rho = float(spearmanr(s[m], s[out]).statistic); row[out] = rho; cells.append(f"{rho:+.3f}")
        summary["correlations"][m] = row; lines.append(f"| {m} | " + " | ".join(cells) + " |")
    lines += ["", "`ens_knn_turnover` = 1 − within-replica mean pairwise Jaccard of the K=16 neighbor index set; `ens_knn_between_drop` = within Jaccard − between-replica Jaccard. `ens_nb_dih_rms` covers φ/ψ of the 15 non-self neighbor slots; `ens_own_dih_rms` covers the residue's own φ/ψ at self slot.", ""]
    # by SS
    lines += ["## 2. Input-space dispersion and residuals by DSSP class", "", "| Metric | helix (n=116) mean | strand (n=98) mean | coil (n=179) mean | Kruskal p | eta² |", "|---|---:|---:|---:|---:|---:|"]
    for m in ["resid_z", "BW_z", "ens_rot_rms", "ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_trans_rms_A", "ens_between_trans_rms_A", "ens_within_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_within_dih_rms", "ens_dih_bw_ratio", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover", "CA_RMSF_A"]:
        rec = {}; groups = []
        for ss in ["helix", "strand", "coil"]:
            v = d.loc[d.SS == ss, m].dropna().to_numpy(float); rec[ss] = {"mean": float(v.mean()), "median": float(np.median(v))}; groups.append(v)
        h, p = kruskal(*groups); grand = d[m].mean(); eta2 = sum(len(v) * (v.mean() - grand) ** 2 for v in groups) / ((d[m] - grand) ** 2).sum(); summary["by_SS"][m] = {"means": rec, "kruskal_p": float(p), "eta2": float(eta2)}
        lines.append(f"| {m} | {rec['helix']['mean']:.4g} | {rec['strand']['mean']:.4g} | {rec['coil']['mean']:.4g} | {p:.4g} | {eta2:.4f} |")
    lines += ["", "Group means for descriptive canonical groups (not reified as phenotypes):", "", "| Group | n | ENS E mean | raw BW_z median | ens_rot_rms | ens_trans_rms_A | ens_own_dih_rms | ens_nb_dih_rms | ens_knn_turnover |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        g = d[d.group == grp]; rec = {"n": int(len(g))}
        if len(g) == 0:
            continue
        for m in ["resid_z", "BW_z", "ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover"]:
            rec[m] = float(g[m].median() if m == "BW_z" else g[m].mean())
        summary["by_group"][grp] = rec; lines.append(f"| {grp} | {len(g)} | {rec['resid_z']:+.3f} | {rec['BW_z']:.3f} | {rec['ens_rot_rms']:.4f} | {rec['ens_trans_rms_A']:.4f} | {rec['ens_own_dih_rms']:.4f} | {rec['ens_nb_dih_rms']:.4f} | {rec['ens_knn_turnover']:.4f} |")
    lines += ["", "Between-replica vs within-replica input-geometry dispersion by descriptive group (resolving why ENS-only is elevated without higher total flexibility):", "", "| Group | n | between rot RMS | within rot RMS | rot B/W ratio | between trans RMS (Å) | within trans RMS (Å) | trans B/W ratio | between dih RMS | within dih RMS | dih B/W ratio |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        g = d[d.group == grp]
        vals = [float(g[m].mean()) for m in ["ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_between_trans_rms_A", "ens_within_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_within_dih_rms", "ens_dih_bw_ratio"]]
        summary["by_group"][grp]["between_within"] = dict(zip(["between_rot", "within_rot", "ratio_rot", "between_trans_A", "within_trans_A", "ratio_trans", "between_dih", "within_dih", "ratio_dih"], vals))
        lines.append(f"| {grp} | {len(g)} | " + " | ".join(f"{v:.4g}" for v in vals) + " |")
    # within SS spearman E and BW
    lines += ["", "## 3. Within-secondary-structure Spearman: does dispersion track residuals in helices vs coils?", "", "| Metric | helix→E | helix→logBW | strand→E | coil→E | coil→logBW |", "|---|---:|---:|---:|---:|---:|"]
    for m in ["ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover", "ens_all_rms", "CA_RMSF_A"]:
        rec = {}
        for ss in ["helix", "strand", "coil"]:
            g = d[d.SS == ss]
            rec[ss + "_E"] = float(spearmanr(g[m], g.resid_z).statistic); rec[ss + "_logBW"] = float(spearmanr(g[m], g.logBW).statistic)
        summary["by_SS"].setdefault("within_SS_spearman", {})[m] = rec; lines.append(f"| {m} | {rec['helix_E']:+.3f} | {rec['helix_logBW']:+.3f} | {rec['strand_E']:+.3f} | {rec['coil_E']:+.3f} | {rec['coil_logBW']:+.3f} |")
    # OLS models
    preds = ["ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover"]
    lines += ["", "## 4. How much of ENSEMBITS residual / raw continuous divergence is accounted for by explicit input geometry?", "", "Standardized predictors; protein FE; HC3 descriptive. LOPO = leave-one-protein-out CV R². Baseline = protein FE + raw CA RMSF. Input model adds the five explicit input-space dispersion metrics. n=393.", "", "| Outcome | Baseline R² | Baseline LOPO | +input geometry R² | +input geometry adjusted R² | +geometry LOPO |", "|---|---:|---:|---:|---:|---:|"]
    for out in ["resid_z", "logBW", "slae_angular_resid_z", "C_shared", "D_discord"]:
        dd = d.dropna(subset=preds + [out, "CA_RMSF_A"]).copy()
        r0 = smf.ols(out + " ~ CA_RMSF_A + C(chain)", data=dd).fit(cov_type="HC3"); l0 = lopo_r2(dd, out, ["CA_RMSF_A"])
        r1 = smf.ols(out + " ~ CA_RMSF_A + " + " + ".join(preds) + " + C(chain)", data=dd).fit(cov_type="HC3"); l1 = lopo_r2(dd, out, ["CA_RMSF_A"] + preds)
        summary["models"][out] = {"n": int(len(dd)), "baseline_R2": float(r0.rsquared), "baseline_LOPO": l0, "input_R2": float(r1.rsquared), "input_adjR2": float(r1.rsquared_adj), "input_LOPO": l1}
        lines.append(f"| {out} | {r0.rsquared:.3f} | {l0:+.3f} | {r1.rsquared:.3f} | {r1.rsquared_adj:.3f} | {l1:+.3f} |")
    # within-helix ENS-only vs other-helix, and per-protein correlations with between/within geometry
    from scipy.stats import mannwhitneyu
    h = d[d.SS == "helix"]
    summary["helix_ENS_only_vs_other_helix"] = {}
    lines += ["", "### Within helix-dominant residues: ENS-only (n=12) vs other helix residues (n=104), two-sided Mann–Whitney (descriptive)", "", "| Metric | ENS-only mean | ENS-only median | other helix mean | other helix median | p |", "|---|---:|---:|---:|---:|---:|"]
    for m in ["ens_rot_rms", "ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_trans_rms_A", "ens_between_trans_rms_A", "ens_within_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_within_dih_rms", "ens_dih_bw_ratio", "ens_knn_jaccard_within", "ens_knn_jaccard_between", "BW_z", "CA_RMSF_A"]:
        a = h.loc[h.group == "ENS_only", m]; b = h.loc[h.group != "ENS_only", m]; p = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
        summary["helix_ENS_only_vs_other_helix"][m] = {"n_ens_only": int(len(a)), "n_other": int(len(b)), "ens_only_mean": float(a.mean()), "ens_only_median": float(a.median()), "other_mean": float(b.mean()), "other_median": float(b.median()), "p": p}
        lines.append(f"| {m} | {a.mean():.4g} | {a.median():.4g} | {b.mean():.4g} | {b.median():.4g} | {p:.4g} |")
    lines += ["", "### Per-protein Spearman of E and logBW with between/within input-geometry dispersion", "", "| Protein | E–between rot | E–within rot | E–rot B/W ratio | E–between trans | E–between dih | logBW–between rot | logBW–rot B/W ratio |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    summary["per_protein_geometry_correlations"] = {}
    for chain in PROTS:
        g = d[d.chain == chain]; vals = []
        for m, out in [("ens_between_rot_rms", "resid_z"), ("ens_within_rot_rms", "resid_z"), ("ens_rot_bw_ratio", "resid_z"), ("ens_between_trans_rms_A", "resid_z"), ("ens_between_dih_rms", "resid_z"), ("ens_between_rot_rms", "logBW"), ("ens_rot_bw_ratio", "logBW")]:
            r = float(spearmanr(g[m], g[out]).statistic); vals.append(r); summary["per_protein_geometry_correlations"].setdefault(chain, {})[m + "__" + out] = r
        lines.append(f"| {chain} | " + " | ".join(f"{v:+.3f}" for v in vals) + " |")
    # standardized coefficients for E and logBW final model
    lines += ["", "### Standardized coefficients for E and logBW in final input-geometry model (per SD; HC3 CI)", "", "| Predictor | E beta [CI], p | logBW beta [CI], p |", "|---|---:|---:|"]
    for out in ["resid_z", "logBW"]:
        dd = d.dropna(subset=preds + [out, "CA_RMSF_A"]).copy()
        for c in preds + ["CA_RMSF_A"]:
            dd[c + "_s"] = (dd[c] - dd[c].mean()) / dd[c].std(ddof=1)
        r = smf.ols(out + " ~ " + " + ".join([c + "_s" for c in preds + ["CA_RMSF_A"]]) + " + C(chain)", data=dd).fit(cov_type="HC3")
        summary["models"].setdefault("standardized_coefficients", {})[out] = {}
        for c in preds + ["CA_RMSF_A"]:
            k = c + "_s"; ci = r.conf_int().loc[k]; summary["models"]["standardized_coefficients"][out][c] = {"beta": float(r.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p": float(r.pvalues[k])}
    for c in preds + ["CA_RMSF_A"]:
        a = summary["models"]["standardized_coefficients"]["resid_z"][c]; b = summary["models"]["standardized_coefficients"]["logBW"][c]
        lines.append(f"| {c} | {a['beta']:+.3f} [{a['ci95'][0]:+.3f},{a['ci95'][1]:+.3f}], p={a['p']:.4g} | {b['beta']:+.3f} [{b['ci95'][0]:+.3f},{b['ci95'][1]:+.3f}], p={b['p']:.4g} |")
    lines += ["", "## 5. What this batch means (Tier 0 explanatory; in-sample discovery data only)", "", "1. **Raw ENSEMBITS latent divergence is grounded in its literal input geometry.** Raw BW_z correlates +.887 with between-replica RMS separation of relative neighbor-frame rotations, +.863 with relative translation separation (Å), and +.802 with neighbor φ/ψ separation. It is much more related to between-replica geometry separation than within-replica dispersion (rot .351, trans .351, dih .149). Because BW_z itself is a latent between-replica/within-replica contrast, this is expected architecturally but confirms it is not arbitrary latent noise: replicas with systematically different local backbone-neighborhood frames produce higher continuous latent divergence.", "", "2. **In helices, ENS residual is dominantly a between-replica/persistent geometry signal beyond modest local mobility differences.** Helix-dominant residues as a whole are less flexible than coils by descriptor dispersion (own-dihedral RMS .112 vs .248; CA RMSF .748 vs1.191 Å), and E/BW show no global helix bias. But within helix-dominant residues, E correlates +.586 with between-replica relative-frame rotation RMS (vs +.007 with within-replica rotation), +.587 with between-replica translation RMS (vs +.125 within), and +.509 with between-replica neighbor-dihedral RMS. The corresponding between/within ratios correlate +.630/+.631/+.590 with E in helices. Among helices, ENS-only residues (n=12) have higher between-replica rotation (.1038 vs .0670), translation (.7645 vs .4968 Å) and dihedral (.1123 vs .0594) separation than other helix residues (two-sided p=.0004/.00073/9.1e-6), while within-replica rotation (.4345 vs .4412, p=.417) and translation (3.2420 vs3.2278 Å, p=.796) are indistinguishable. Within-replica neighbor dihedral is modestly higher (.4402 vs .3787, p=.0033), and raw CA RMSF is slightly higher (.882 vs .733 Å, p=.0249, still below coil mean1.191 Å); the between-replica effects and ratios are stronger than these within-replica mobility differences (ratios p=.00013/.00028/.00018).", "", "3. **This gives a concrete representation-level reading of the helix nuance:** ENSEMBITS’ helix-selective extreme is enriched for sites where replicas adopt distinct but internally persistent local helical backbone-neighborhood geometries (relative frame orientation/translation and neighbor dihedrals), despite low absolute CA mobility relative to coils. It is not 'helices are simply more flexible'. It is compatible with replica-specific local backbone substates or persistent sampling offsets; the present three-replica design cannot tell functional substates from simulation/force-field replica drift. RNase A has the largest individual between-replica ratios, and earlier RNase global relaxation drift is a relevant alternative for part of that protein-specific component.", "", "4. **Shared C and SLAE A also track explicit ENS backbone-neighborhood geometry, but D does not.** Input-geometry model with raw CA RMSF baseline explains E R² .136 (LOPO +.045), raw logBW R² .518 (LOPO +.169, baseline .394/+.110), SLAE A R² .316 (LOPO +.268), shared C R² .308 (LOPO +.236), but D only R² .048 (LOPO −.015). Conditional coefficients for E/logBW are dominated by translation RMS and own-dihedral RMS (E beta +.333/+.257; logBW +.144/+.127), not rotation RMS once correlated terms included. The strong A/C association is interesting: SLAE angular plasticity and the shared signal partly track the same explicit ENS backbone-neighborhood geometry, consistent with a genuine shared conformational-geometry component in C rather than only same-encoder tokens. It does not prove physical causality or function; A also relates to within-replica translation/dihedral motion, so encoder-specific response remains possible. D is again orthogonal/unexplained by ENS input geometry.", "", "5. **Status:** Tier 0 explanatory, in-sample 393 residues, no new MD/retraining/external data. The result sharpens the helix-backbone side of the modality hypothesis from speculation to literal input-space association; next decisive step is the SLAE all-atom 8 Å environment audit to test the coil/exposed-polar side, then independent-replica/forcefield generalization. The ENS-only helix list is descriptive (n=12); do not reify individual residues or claim allostery/function.", ""]
    (OUT / "ens_input_geometry_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "ens_input_geometry_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote ens_input_geometry_metrics.csv and summary md/json")


if __name__ == "__main__":
    main()
