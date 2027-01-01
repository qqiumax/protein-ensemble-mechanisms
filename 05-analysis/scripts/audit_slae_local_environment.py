#!/usr/bin/env python3
"""Coil / exposed-side-chain deep dive (goal round 17): approximate SLAE-input-matched local all-atom environment dispersion from existing ATLAS P100 heavy atoms.

SLAE inputs are heavy-atom graphs within 8 Å (atom chemical type + distance/direction). We do not retrain or run SLAE here. From existing trajectories we build, for every residue and P100 frame, an external heavy-atom environment fingerprint: element-type-resolved triangular radial density of all protein heavy atoms within 8 Å of any atom of the residue (own-residue atoms excluded), plus the set of neighbor residues having any heavy atom within 8 Å. Dispersion across frames/replicas is then linked to SLAE residual A and to coil/exposed-polar residue context, beyond raw mobility/exposure/torsions and explicit ENSEMBITS backbone-neighbor geometry. Tier 0 explanatory, in-sample, old data only.
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr, kruskal, mannwhitneyu
import statsmodels.formula.api as smf
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
import mdtraj as md

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUT = ROOT / "05-analysis" / "results" / "representation_deep_dive"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
CUT_A = 8.0
BIN = 0.5
NB = 18
ELEMS = ["C", "N", "O", "S"]
NF = NB * len(ELEMS)


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy()
    y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, pred))


def fingerprint_metrics(fp):
    # fp: 300,L,NF
    mu = fp.mean(axis=0, keepdims=True)
    total_rms = np.sqrt(((fp - mu) ** 2).mean(axis=(0, 2)))
    mean_norm = np.sqrt((mu[0] ** 2).mean(axis=1)) + 1e-12
    rel_total = total_rms / mean_norm
    # component-wise relative dispersion
    comp = {}
    for k, t in enumerate(ELEMS):
        sl = slice(k * NB, (k + 1) * NB)
        z = fp[:, :, sl]; m = z.mean(axis=0, keepdims=True)
        comp[t] = (np.sqrt(((z - m) ** 2).mean(axis=(0, 2))), np.sqrt((m[0] ** 2).mean(axis=1)) + 1e-12)
    # replicate between/within for total fingerprint
    mu_rep = np.stack([fp[r * 100:(r + 1) * 100].mean(axis=0) for r in range(3)], axis=0)
    within = np.sqrt(((fp - mu_rep[np.repeat(np.arange(3), 100)]) ** 2).mean(axis=(0, 2)))
    between = np.sqrt(((mu_rep - mu) ** 2).mean(axis=(0, 2)))
    return {"sla_env_rms_total": total_rms, "sla_env_rel_total": rel_total, "sla_env_rel_C": comp["C"][0] / comp["C"][1], "sla_env_rel_N": comp["N"][0] / comp["N"][1], "sla_env_rel_O": comp["O"][0] / comp["O"][1], "sla_env_rel_polar": np.sqrt(comp["N"][0] ** 2 + comp["O"][0] ** 2) / (np.sqrt(comp["N"][1] ** 2 + comp["O"][1] ** 2) + 1e-12), "sla_env_within_rms": within, "sla_env_between_rms": between, "sla_env_bw_ratio": between / (within + 1e-12)}


def main():
    t0 = time.time(); rows = []; qc = {}
    for chain in PROTS:
        pdb = RAW / chain / f"{chain}.pdb"
        top = md.load_topology(str(pdb))
        atoms = list(top.atoms)
        residues = list(top.residues); L = len(residues)
        elems_all = np.array([a.element.symbol for a in atoms])
        protmask = np.array([a.residue.is_protein for a in atoms])
        heavy_idx = np.where((elems_all != "H") & protmask)[0]
        atom_elem = elems_all[heavy_idx]
        atom_res = np.array([atoms[i].residue.index for i in heavy_idx], dtype=int)
        assert L == len(residues) and np.all(np.diff(atom_res) >= 0)
        starts = np.r_[0, np.where(np.diff(atom_res) != 0)[0] + 1]
        res_atom_idx = [np.where(atom_res == r)[0] for r in range(L)]
        assert len(starts) == L
        type_masks = [atom_elem == e for e in ELEMS]
        fp_all = np.zeros((300, L, NF), dtype=np.float32)
        presence = np.zeros((300, L, L), dtype=bool)
        for rep in (1, 2, 3):
            traj = md.load_xtc(str(RAW / chain / f"{chain}_prod_R{rep}_fit.xtc"), top=str(pdb))
            t = np.round(traj.time.astype(float), 6)
            idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
            if len(set(idx.tolist())) != 100:
                raise RuntimeError("P100 frames not unique")
            sub = traj[idx]; del traj
            coords = sub.xyz[:, heavy_idx, :].astype(np.float64) * 10.0  # Å
            F = coords.shape[0]; assert F == 100 and coords.shape[1] == len(heavy_idx)
            for f in range(F):
                D = cdist(coords[f], coords[f])
                f_store = (rep - 1) * 100 + f
                for r in range(L):
                    ci = res_atom_idx[r]
                    dmin = D[ci, :].min(axis=0)
                    dmin_res = np.minimum.reduceat(dmin, starts)
                    pres = dmin_res <= CUT_A; pres[r] = False
                    presence[f_store, r, :] = pres
                    ext = (dmin <= CUT_A); ext[ci] = False
                    row = np.zeros(NF, dtype=np.float32)
                    for ti, tm in enumerate(type_masks):
                        mask = ext & tm
                        if not mask.any():
                            continue
                        pos = dmin[mask] / BIN
                        i0 = np.floor(pos).astype(int); frac = pos - i0
                        i0 = np.clip(i0, 0, NB - 2)
                        bc = np.bincount(i0, weights=1.0 - frac, minlength=NB) + np.bincount(i0 + 1, weights=frac, minlength=NB)
                        row[ti * NB:(ti + 1) * NB] = bc.astype(np.float32)
                    fp_all[f_store, r, :] = row
            print(chain, "R", rep, "P100 env fingerprints done", f"elapsed={time.time()-t0:.1f}s", flush=True)
            del sub, coords
        fm = fingerprint_metrics(fp_all.astype(np.float64))
        # neighbor residue set Jaccard within/between replicas
        jac_within = np.zeros(L); jac_between = np.zeros(L)
        for r in range(L):
            A = presence[:, r, :].astype(np.float64)  # 300,L
            sizes = A.sum(axis=1)
            jw = []
            for rep in range(3):
                Ar = A[rep * 100:(rep + 1) * 100]; sr = sizes[rep * 100:(rep + 1) * 100]
                inter = Ar @ Ar.T; union = sr[:, None] + sr[None, :] - inter
                jac = np.divide(inter, union, out=np.ones_like(inter), where=union > 0)
                jw.append((jac.sum() - np.trace(jac)) / (100 * 99))
            jac_within[r] = np.mean(jw); jb = []
            for a, b in ((0, 1), (0, 2), (1, 2)):
                Aa = A[a * 100:(a + 1) * 100]; Ab = A[b * 100:(b + 1) * 100]; sa = sizes[a * 100:(a + 1) * 100]; sb = sizes[b * 100:(b + 1) * 100]
                inter = Aa @ Ab.T; union = sa[:, None] + sb[None, :] - inter
                jac = np.divide(inter, union, out=np.ones_like(inter), where=union > 0)
                jb.append(jac.mean())
            jac_between[r] = np.mean(jb)
        for r in range(L):
            rec = {"chain": chain, "residue_index": r, "sla_env_neighbor_jaccard_within": jac_within[r], "sla_env_neighbor_jaccard_between": jac_between[r], "sla_env_neighbor_turnover": 1 - jac_within[r], "sla_env_neighbor_between_drop": jac_within[r] - jac_between[r]}
            for k, v in fm.items(): rec[k] = float(v[r])
            rows.append(rec)
        qc[chain] = {"n_residues": L, "n_heavy_atoms": int(len(heavy_idx)), "element_counts": {e: int((atom_elem == e).sum()) for e in ELEMS}, "n_frames_total": 300, "cutoff_A": CUT_A, "bin_A": BIN}
    met = pd.DataFrame(rows)
    met.to_csv(OUT / "sla_env_geometry_metrics.csv", index=False)
    can = pd.read_csv(ROOT / "05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv")
    dss = pd.read_csv(ROOT / "05-analysis/results/slae_panel/backbone_geometry_collective_profiles.csv")[["chain", "residue_index", "dssp_H_occ", "dssp_E_occ"]]
    ens = pd.read_csv(OUT / "ens_input_geometry_metrics.csv")
    d = can.merge(met, on=["chain", "residue_index"], how="left", validate="one_to_one").merge(dss, on=["chain", "residue_index"], how="left", validate="one_to_one").merge(ens, on=["chain", "residue_index"], how="left", validate="one_to_one")
    assert len(d) == 393 and d.sla_env_rel_total.notna().all() and d.ens_rot_rms.notna().all()
    d["C_shared"] = (d.resid_z + d.slae_angular_resid_z) / 2; d["D_discord"] = d.resid_z - d.slae_angular_resid_z
    d["logBW"] = np.log(d.BW_z); d["SS"] = np.where(d.dssp_H_occ >= .5, "helix", np.where(d.dssp_E_occ >= .5, "strand", "coil"))
    d["charged"] = d.resname.isin(["ASP", "GLU", "LYS", "ARG"])
    d["exposed"] = d.rsa_median >= d.rsa_median.median()
    d.to_csv(OUT / "sla_env_geometry_with_canonical.csv", index=False)
    summary = {"tier": "Tier 0 explanatory old-trajectory approximate SLAE-input-matched environment audit; in-sample three discovery proteins; no new MD/training/external data", "script": "05-analysis/scripts/audit_slae_local_environment.py", "definition": "External heavy-atom environment fingerprint around each residue: all protein heavy atoms within 8 Å of any residue atom (own-residue atoms excluded), element-type-resolved (C,N,O,S) triangular radial densities on 0–8.5 Å bins 0.5 Å; plus set of neighbor residues with any heavy atom ≤8 Å. Approximate physical input-space proxy, not SLAE latent or exact learned graph features.", "qc": qc, "n_residues": int(len(d)), "correlations": {}, "by_SS": {}, "by_group": {}, "models": {}}
    mets = ["sla_env_rms_total", "sla_env_rel_total", "sla_env_rel_C", "sla_env_rel_N", "sla_env_rel_O", "sla_env_rel_polar", "sla_env_between_rms", "sla_env_within_rms", "sla_env_bw_ratio", "sla_env_neighbor_jaccard_within", "sla_env_neighbor_jaccard_between", "sla_env_neighbor_turnover", "sla_env_neighbor_between_drop"]
    lines = ["# SLAE local all-atom environment dispersion and the coil/exposed-polar hypothesis (goal round 17, Tier 0 explanatory)", "", "Date: 2027-01-02. Existing ATLAS P100 frames only; no new MD/training/external data. Approximate SLAE physical-input proxy from heavy-atom protein coordinates: for each residue/frame, element-type-resolved radial density (C,N,O,S; 0.5 Å triangular bins up to8 Å) of external heavy atoms within8 Å of any residue atom (own residue excluded), plus the set of neighbor residues having any heavy atom within8 Å. Dispersion over 300 frames decomposes into total relative RMS, replica within/between components and neighbor-set Jaccard turnover. This is a deliberate input-space approximation, not the exact SLAE learned embedding or full directional graph. Linked in-sample to corrected canonical A (`slae_angular_resid_z`), E, shared C, discordant D and raw covariates. Tier0 explanatory only.", ""]
    lines += ["## 1. Spearman correlations of local environment dispersion with SLAE/ENS scores and raw covariates", "", "| Environment metric | SLAE A | ENS E | raw BW_z | shared C | discordant D | raw sidechain RMSF | raw CA RMSF | RSA |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for m in mets:
        row = {"n": int(d[m].notna().sum())}; cells = []
        for out in ["slae_angular_resid_z", "resid_z", "BW_z", "C_shared", "D_discord", "sidechain_heavy_RMSF_A", "CA_RMSF_A", "rsa_median"]:
            s = d[[m, out]].dropna(); rho = float(spearmanr(s[m], s[out]).statistic); row[out] = rho; cells.append(f"{rho:+.3f}")
        summary["correlations"][m] = row; lines.append(f"| {m} | " + " | ".join(cells) + " |")
    lines += ["", "## 2. Local environment dispersion by DSSP class and by canonical descriptive group", "", "| Metric | helix mean | strand mean | coil mean | Kruskal p | eta² |", "|---|---:|---:|---:|---:|---:|"]
    for m in ["slae_angular_resid_z", "sla_env_rel_total", "sla_env_rel_polar", "sla_env_rel_C", "sla_env_bw_ratio", "sla_env_neighbor_turnover", "sidechain_heavy_RMSF_A", "CA_RMSF_A"]:
        rec = {}; groups = []
        for ss in ["helix", "strand", "coil"]:
            v = d.loc[d.SS == ss, m].dropna().to_numpy(float); rec[ss] = float(v.mean()); groups.append(v)
        h, p = kruskal(*groups); grand = d[m].mean(); eta2 = sum(len(v) * (v.mean() - grand) ** 2 for v in groups) / ((d[m] - grand) ** 2).sum(); summary["by_SS"][m] = {"means": rec, "kruskal_p": float(p), "eta2": float(eta2)}; lines.append(f"| {m} | {rec['helix']:.4g} | {rec['strand']:.4g} | {rec['coil']:.4g} | {p:.4g} | {eta2:.4f} |")
    lines += ["", "| Group | n | SLAE A mean | SLAE-only n | env rel total | env rel polar | env bw ratio | neighbor turnover |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        g = d[d.group == grp]; summary["by_group"][grp] = {"n": int(len(g)), **{m: float(g[m].mean()) for m in ["slae_angular_resid_z", "sla_env_rel_total", "sla_env_rel_polar", "sla_env_bw_ratio", "sla_env_neighbor_turnover"]}}; rec = summary["by_group"][grp]; lines.append(f"| {grp} | {len(g)} | {rec['slae_angular_resid_z']:+.3f} | {int((g.group=='SLAE_only').sum())} | {rec['sla_env_rel_total']:.4f} | {rec['sla_env_rel_polar']:.4f} | {rec['sla_env_bw_ratio']:.4f} | {rec['sla_env_neighbor_turnover']:.4f} |")
    # context subsets
    lines += ["", "### Within coil / exposed-polar contexts: Spearman of env metrics with SLAE A", "", "| Context | n | env rel total | env rel polar | env rel C | env bw ratio | neighbor turnover | raw sidechain RMSF |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    summary["contexts"] = {}
    subsets = {"coil": d[d.SS == "coil"], "coil_exposed_polar": d[(d.SS == "coil") & d.exposed & d.resname.isin(["ASP", "GLU", "LYS", "ARG", "ASN", "GLN", "SER", "THR", "HIS", "TYR", "TRP"])], "SLAE_only": d[d.group == "SLAE_only"], "SLAE_only_coil": d[(d.group == "SLAE_only") & (d.SS == "coil")], "all": d}
    for name, g in subsets.items():
        rec = {"n": int(len(g))}; vals = []
        for m in ["sla_env_rel_total", "sla_env_rel_polar", "sla_env_rel_C", "sla_env_bw_ratio", "sla_env_neighbor_turnover", "sidechain_heavy_RMSF_A"]:
            z = g[[m, "slae_angular_resid_z"]].dropna(); rho = float(spearmanr(z[m], z.slae_angular_resid_z).statistic) if len(z) >= 5 else np.nan; rec[m] = rho; vals.append(f"{rho:+.3f}")
        summary["contexts"][name] = rec; lines.append(f"| {name} | {len(g)} | " + " | ".join(vals) + " |")
    summary["per_protein_A_env_bw_ratio"] = {}
    lines += ["", "Per-protein Spearman of SLAE A with `sla_env_bw_ratio` (all residues / coil only):", "", "| Protein | all rho (n) | coil rho (n) |", "|---|---:|---:|"]
    for chain in PROTS:
        g = d[d.chain == chain]; c = g[g.SS == "coil"]; r1 = float(spearmanr(g.sla_env_bw_ratio, g.slae_angular_resid_z).statistic); r2 = float(spearmanr(c.sla_env_bw_ratio, c.slae_angular_resid_z).statistic); summary["per_protein_A_env_bw_ratio"][chain] = {"all_rho": r1, "all_n": int(len(g)), "coil_rho": r2, "coil_n": int(len(c))}; lines.append(f"| {chain} | {r1:+.3f} ({len(g)}) | {r2:+.3f} ({len(c)}) |")
    # models incremental
    env_pred = ["sla_env_rel_total", "sla_env_rel_polar", "sla_env_rel_C", "sla_env_bw_ratio", "sla_env_neighbor_turnover"]
    ens_pred = ["ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover"]
    base = ["CA_RMSF_A", "sidechain_heavy_RMSF_A", "rsa_median", "dssp_H_occ", "dssp_E_occ"]
    lines += ["", "## 3. Incremental variance beyond conventional raw mobility/exposure/structure and explicit ENS backbone-neighbor geometry", "", "OLS with protein FE, complete cases n=377 (raw sidechain RMSF missing16), HC3 descriptive; standardized predictors; LOPO leave-one-protein-out CV R². Baseline B = CA RMSF, raw sidechain RMSF, RSA, DSSP H/E. Blocks add five env metrics (E) or five explicit ENS input-geometry metrics (G).", "", "| Outcome | Baseline R² | Baseline LOPO | +env R² | +env LOPO | +ENSgeo R² | +ENSgeo LOPO | +both R² | +both LOPO |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for out in ["slae_angular_resid_z", "C_shared", "D_discord", "resid_z", "logBW"]:
        dd = d.dropna(subset=base + env_pred + ens_pred + [out]).copy()
        for c in base + env_pred + ens_pred: dd[c + "_s"] = (dd[c] - dd[c].mean()) / dd[c].std(ddof=1)
        def fit(cols, lopo_cols):
            r = smf.ols(out + " ~ " + " + ".join([c + "_s" for c in cols]) + " + C(chain)", data=dd).fit(cov_type="HC3"); return float(r.rsquared), lopo_r2(dd, out, lopo_cols), r
        r0, l0, m0 = fit(base, base); re, le, me = fit(base + env_pred, base + env_pred); rg, lg, mg = fit(base + ens_pred, base + ens_pred); rb, lb, mb = fit(base + env_pred + ens_pred, base + env_pred + ens_pred)
        summary["models"][out] = {"n": int(len(dd)), "baseline_R2": r0, "baseline_LOPO": l0, "env_R2": re, "env_LOPO": le, "ensgeo_R2": rg, "ensgeo_LOPO": lg, "both_R2": rb, "both_LOPO": lb}; lines.append(f"| {out} | {r0:.3f} | {l0:+.3f} | {re:.3f} | {le:+.3f} | {rg:.3f} | {lg:+.3f} | {rb:.3f} | {lb:+.3f} |")
    lines += ["", "### Standardized coefficients for SLAE A in +both model (per SD; HC3 CI)", "", "| Predictor | beta [95% CI] | p |", "|---|---:|---:|"]
    dd = d.dropna(subset=base + env_pred + ens_pred + ["slae_angular_resid_z"]).copy(); cols_all = base + env_pred + ens_pred
    for c in cols_all: dd[c + "_s"] = (dd[c] - dd[c].mean()) / dd[c].std(ddof=1)
    rA = smf.ols("slae_angular_resid_z ~ " + " + ".join([c + "_s" for c in cols_all]) + " + C(chain)", data=dd).fit(cov_type="HC3"); summary["models"]["A_both_standardized_coeffs"] = {}
    for c in cols_all:
        k = c + "_s"; ci = rA.conf_int().loc[k]; rec = {"beta": float(rA.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p": float(rA.pvalues[k])}; summary["models"]["A_both_standardized_coeffs"][c] = rec; lines.append(f"| {c} | {rec['beta']:+.3f} [{rec['ci95'][0]:+.3f},{rec['ci95'][1]:+.3f}] | {rec['p']:.4g} |")
    lines += ["", "## 4. What this batch means (Tier 0 explanatory; approximate radial environment proxy)", "", "1. **Total relative external-environment dispersion is largely a conventional mobility/exposure composite, not a SLAE-specific chemical signal.** `sla_env_rel_total` correlates +.885 with raw CA RMSF, +.829 with raw sidechain RMSF and +.826 with RSA; its Spearman with SLAE A is only +.179 (raw sidechain RMSF itself +.172). It is lowest in helix (.265) and highest in coil (.331), but SLAE-only coil/exposed-polar residues do not show a distinct environment extreme: SLAE-only mean rel-total .297 vs other .286 (both-high higher .337). Within coils A–rel_total is only +.086; coil+exposed+polar is −.109, and charged vs non-charged coils have nearly identical mean A (.001 vs .005).", "", "2. **But replica-persistent all-atom environment differences track the ENS raw divergence and shared component.** `sla_env_bw_ratio` (between-replica RMS / within-replica RMS of the external chemical environment fingerprint) correlates raw BW_z +.751, ENS E +.523, shared C +.457, SLAE A +.234 and D +.228. Absolute between-replica env RMS correlates BW_z +.638/E +.475/C +.442/A +.252. Thus all-atom environments also show persistent replica differences at sites of high ENS latent divergence; this strengthens the view that replica-persistent geometry is not only an ENS input artifact. Same trajectories are still used, so not independent data.", "", "3. **Within coils, SLAE A modestly tracks persistent external-environment dispersion, but without exposed-polar/charged specificity.** A–env_bw_ratio rho is +.367 in all coils (n179), +.276 in coil+exposed+polar (n81), and +.377 in the 19 SLAE-only residues (+.464 in 11 SLAE-only coils); per-protein coil correlations are all positive (DHFR +.235, RNase +.585, 2pu9 +.323) though modest. This is hypothesis-compatible for a generic coil/all-atom environment component but does not localize to exposed polar or charged chemistry. Small n for SLAE-only coils (11) is underpowered and posthoc.", "", "4. **Incremental models: environment block adds some out-of-sample signal for A over raw conventional covariates, but explicit ENS backbone-neighbor geometry is stronger and largely subsumes it.** Baseline proteinFE + CA RMSF + sidechain RMSF + RSA + DSSP gives SLAE A R² .050, LOPO −.004; +env block R² .201, LOPO +.072; +ENS explicit geometry R² .325, LOPO +.249; +both R² .347, LOPO +.206 (no LOPO gain over ENS alone). For C baseline .024/−.010; +env .346/+.068; +ENSgeo .313/+.199; both .433/+.142. For raw logBW baseline .397/+.086; +env .660/+.547; +ENSgeo .521/+.157; both .674/+.514. For D env .129/−.079 and for E .348/−.029: no cross-protein generalization. In the A +both model, ENS own-dihedral RMS (+.520, p=1.2e-12) and relative translation RMS (+.287, p=.0013) carry robust conditional coefficients; env relative-total/C coefficients are large with opposite signs and wide CIs (collinear, non-significant), so no independent environment effect on A survives alongside explicit ENS geometry.", "", "5. **Reading and limits.** Our approximate all-atom radial environment fingerprint does not reveal a distinct SLAE-only exposed-polar chemical-environment axis; most of its relative variation is conventional mobility/exposure. It does reveal replica-persistent all-atom differences shared with ENS raw divergence, and a modest generic coil association with A. This does **not** refute SLAE sensitivity to side-chain rotamer/directional local geometry: the fingerprint omits direction, atom-pair angular geometry, and own-residue internal side-chain shape, and is not the learned SLAE embedding. If pursued, next tests should target internal side-chain shape/rotamer geometry and, if feasible, controlled SLAE latent perturbation with side-chain-only changes; otherwise move to independent-replica/force-field generalization of the robust between-replica backbone geometry finding. All results Tier 0 explanatory, in-sample, no new MD/training/external data, no mechanism claim.", ""]
    (OUT / "sla_env_geometry_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "sla_env_geometry_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote sla_env_geometry_metrics.csv, with_canonical.csv, summary.md/json", f"elapsed={time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
