#!/usr/bin/env python3
"""Optional SLAE deep dive (goal round 18): internal/directional side-chain shape dispersion from existing ATLAS P100 frames.

Round-17 radial environment fingerprints excluded own-residue side-chain internal geometry and direction. Here, for every residue/frame, heavy side-chain atoms (all protein heavy atoms except backbone N,CA,C,O,OXT) are expressed in the residue's own orthonormal backbone frame (origin CA, axes from N/CA/C; same Gram-Schmidt as ENSEMBITS descriptor). We quantify across 300 frames:
- RMS displacement of side-chain local coordinates from per-residue mean (A): orientation + internal conformation relative to backbone
- normalized relative local displacement
- RMS dispersion of intra-residue side-chain heavy-atom pair distances (A): pure internal shape, available for residues with >=2 side-chain heavy atoms
- between-replica vs within-replica RMS and ratio for local coordinates.
Then relate to SLAE A, ENS E, shared C, discordant D, raw mobility/exposure and incremental OLS beyond conventional covariates/radial env/explicit ENS geometry. Tier 0 explanatory, old data only.
"""
from __future__ import annotations
import json, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr, kruskal, mannwhitneyu
import statsmodels.formula.api as smf
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
import mdtraj as md

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
REPO = ROOT.parent / ".dsh-verify" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits import geometry as G  # noqa: E402
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUT = ROOT / "05-analysis" / "results" / "representation_deep_dive"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy(); y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, pred))


def main():
    t0 = time.time(); rows = []; qc = {}
    for chain in PROTS:
        pdb = RAW / chain / f"{chain}.pdb"; top = md.load_topology(str(pdb)); atoms = list(top.atoms); residues = list(top.residues); L = len(residues)
        # residue order of topology; require protein-only
        assert all(r.is_protein for r in residues)
        bb_idx = np.zeros((L, 3), dtype=int); missing = []
        for r in residues:
            for k, nm in enumerate(["N", "CA", "C"]):
                cand = [a.index for a in r.atoms if a.name == nm]
                if len(cand) != 1: missing.append((r.index, nm))
                else: bb_idx[r.index, k] = cand[0]
        assert not missing, missing
        atoms_list = list(top.atoms)
        sc_idx = []; sc_res = []; sc_names = []
        for r in residues:
            for a in r.atoms:
                if a.element.symbol != "H" and a.name not in BACKBONE:
                    sc_idx.append(a.index); sc_res.append(r.index); sc_names.append(a.name)
        sc_idx = np.array(sc_idx); sc_res = np.array(sc_res, dtype=int)
        res_sc = [np.where(sc_res == r)[0] for r in range(L)]
        # storage per residue local coordinates concat across reps
        localls = [np.zeros((300, len(res_sc[r]), 3), dtype=np.float64) for r in range(L)]
        for rep in (1, 2, 3):
            traj = md.load_xtc(str(RAW / chain / f"{chain}_prod_R{rep}_fit.xtc"), top=str(pdb)); t = np.round(traj.time.astype(float), 6)
            idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
            if len(set(idx.tolist())) != 100: raise RuntimeError("P100 frames not unique")
            sub = traj[idx]; del traj
            xyz = sub.xyz.astype(np.float64) * 10.0  # F,Nall,3 Å
            F = xyz.shape[0]
            bb = torch.from_numpy(xyz[:, bb_idx, :].astype(np.float32))  # F,L,3atoms,3
            rot, trans, mask = G.backbone_frames(bb)
            assert bool(mask.all())
            rot = rot.numpy().astype(np.float64); trans = trans.numpy().astype(np.float64)
            sc = xyz[:, sc_idx, :]
            for r in range(L):
                ai = res_sc[r]
                if len(ai) == 0: continue
                diff = sc[:, ai, :] - trans[:, r, None, :]  # F,nr,3
                # local = R^T diff; R columns are local axes, R[i,j]=axis_j component i => local_j=sum_i R_ij diff_i
                loc = np.einsum("fji,fai->faj", rot[:, r, :, :], diff)
                localls[r][(rep - 1) * 100:rep * 100] = loc
            print(chain, "R", rep, "internal side-chain local frames done", f"elapsed={time.time()-t0:.1f}s", flush=True)
            del sub, xyz
        for r in range(L):
            loc = localls[r]; nr = loc.shape[1]
            rec = {"chain": chain, "residue_index": r, "resname": residues[r].name, "n_sidechain_heavy_atoms": nr}
            if nr == 0:
                rec.update({"sc_local_rms_A": 0.0, "sc_local_rel_rms": 0.0, "sc_local_within_rms_A": 0.0, "sc_local_between_rms_A": 0.0, "sc_local_bw_ratio": np.nan, "sc_pairdist_rms_A": np.nan, "sc_pairdist_mean_A": np.nan})
            else:
                mu = loc.mean(axis=0, keepdims=True); rms = float(np.sqrt(((loc - mu) ** 2).mean()))
                meanrad = float(np.sqrt((loc ** 2).mean())) + 1e-12; rel = rms / meanrad
                mu_rep = np.stack([loc[a * 100:(a + 1) * 100].mean(axis=0) for a in range(3)], axis=0)
                within = float(np.sqrt(((loc - mu_rep[np.repeat(np.arange(3), 100)]) ** 2).mean())); between = float(np.sqrt(((mu_rep - mu[0]) ** 2).mean())); ratio = between / (within + 1e-12)
                rec.update({"sc_local_rms_A": rms, "sc_local_rel_rms": rel, "sc_local_within_rms_A": within, "sc_local_between_rms_A": between, "sc_local_bw_ratio": ratio})
                if nr >= 2:
                    iu, ju = np.triu_indices(nr, k=1); dist = np.linalg.norm(loc[:, iu, :] - loc[:, ju, :], axis=-1)  # F,pairs
                    mu_d = dist.mean(axis=0, keepdims=True)
                    rec["sc_pairdist_rms_A"] = float(np.sqrt(((dist - mu_d) ** 2).mean())); rec["sc_pairdist_mean_A"] = float(dist.mean())
                else:
                    rec["sc_pairdist_rms_A"] = np.nan; rec["sc_pairdist_mean_A"] = np.nan
            rows.append(rec)
        qc[chain] = {"n_residues": L, "n_sidechain_heavy_atoms": int(len(sc_idx)), "n_gly_0": int(sum(len(x) == 0 for x in res_sc)), "n_residues_pairdist_ge2": int(sum(len(x) >= 2 for x in res_sc)), "frames_total": 300}
    met = pd.DataFrame(rows); met.to_csv(OUT / "sla_internal_shape_metrics.csv", index=False)
    # merge into existing canonical + env + ENS geometry table (already has C_shared,D_discord,logBW,SS,charged,exposed)
    base = pd.read_csv(OUT / "sla_env_geometry_with_canonical.csv")
    d = base.merge(met.drop(columns=["resname"]), on=["chain", "residue_index"], how="left", validate="one_to_one")
    assert len(d) == 393 and d.sc_local_rms_A.notna().all()
    d.to_csv(OUT / "sla_internal_shape_with_canonical.csv", index=False)
    summary = {"tier": "Tier 0 explanatory old-trajectory internal side-chain shape audit; in-sample three discovery proteins; no new MD/training/external data", "script": "05-analysis/scripts/audit_slae_internal_sidechain_shape.py", "definition": "Heavy side-chain atoms (not N,CA,C,O,OXT,H) in own orthonormal N/CA/C backbone frame (orig CA, Gram-Schmidt same as ENSEMBITS descriptor); across300 P100 frames RMS local coordinate displacement, normalized relative RMS, between/within replica RMS and ratio, and intra-residue side-chain heavy-atom pair-distance RMS for residues with >=2 sidechain heavy atoms. Approximate internal directional side-chain geometry, not SLAE learned embedding.", "qc": qc, "n_residues": int(len(d)), "correlations": {}, "by_SS": {}, "by_group": {}, "contexts": {}, "models": {}}
    mets = ["sc_local_rms_A", "sc_local_rel_rms", "sc_pairdist_rms_A", "sc_local_within_rms_A", "sc_local_between_rms_A", "sc_local_bw_ratio"]
    lines = ["# Internal/directional side-chain shape dispersion: does SLAE A track own-side-chain geometry? (goal round 18, Tier 0 explanatory)", "", "Date: 2027-01-02. Existing ATLAS P100 frames R1–R3 only; no new MD/training/external data. For every residue/frame, protein heavy side-chain atoms (excluding backbone N/CA/C/O/OXT/H) were expressed in that residue's orthonormal N/CA/C backbone frame (origin Cα; Gram–Schmidt axes identical to ENSEMBITS frames). We measured RMS local-coordinate displacement from the residue mean across300 frames (orientation+internal conformation relative to backbone), normalized relative RMS, replica within/between RMS and ratio, and RMS dispersion of intra-residue side-chain heavy-atom pair distances for residues with≥2 side-chain heavy atoms. Linked to corrected canonical A/E/C/D and raw covariates, extending the round-17 radial external-environment audit. Tier0 explanatory only.", ""]
    lines += ["## 1. Correlations of internal side-chain shape dispersion", "", "| Metric | n | SLAE A | ENS E | shared C | discordant D | raw sidechain RMSF | raw CA RMSF | RSA | χ1 circvar |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for m in mets:
        rec = {}
        z = d[[m, "slae_angular_resid_z", "resid_z", "C_shared", "D_discord", "sidechain_heavy_RMSF_A", "CA_RMSF_A", "rsa_median", "chi1_circvar"]].dropna(subset=[m])
        rec["n"] = int(len(z))
        for out in ["slae_angular_resid_z", "resid_z", "C_shared", "D_discord", "sidechain_heavy_RMSF_A", "CA_RMSF_A", "rsa_median", "chi1_circvar"]:
            zz = d[[m, out]].dropna(); rec[out] = float(spearmanr(zz[m], zz[out]).statistic)
        summary["correlations"][m] = rec; lines.append(f"| {m} | {rec['n']} | " + " | ".join(f"{rec[o]:+.3f}" for o in ["slae_angular_resid_z", "resid_z", "C_shared", "D_discord", "sidechain_heavy_RMSF_A", "CA_RMSF_A", "rsa_median", "chi1_circvar"]) + " |")
    # by SS and group
    lines += ["", "## 2. Internal shape dispersion by DSSP class and descriptive group", "", "| Metric | helix mean | strand mean | coil mean | Kruskal p | eta² |", "|---|---:|---:|---:|---:|---:|"]
    for m in ["slae_angular_resid_z", "sc_local_rms_A", "sc_local_rel_rms", "sc_pairdist_rms_A", "sc_local_bw_ratio"]:
        rec = {}; groups = []
        for ss in ["helix", "strand", "coil"]:
            v = d.loc[d.SS == ss, m].dropna().to_numpy(float); rec[ss] = float(v.mean()); groups.append(v)
        h, p = kruskal(*groups); allv = d[m].dropna(); grand = allv.mean(); eta2 = sum(len(v) * (v.mean() - grand) ** 2 for v in groups) / ((allv - grand) ** 2).sum(); summary["by_SS"][m] = {"means": rec, "kruskal_p": float(p), "eta2": float(eta2)}; lines.append(f"| {m} | {rec['helix']:.4g} | {rec['strand']:.4g} | {rec['coil']:.4g} | {p:.4g} | {eta2:.4f} |")
    lines += ["", "| Group | n | SLAE A mean | local RMS (Å) | relative RMS | pairdist RMS (Å) | local between/within ratio |", "|---|---:|---:|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        g = d[d.group == grp]; rec = {"n": int(len(g)), **{m: float(g[m].mean()) for m in ["slae_angular_resid_z", "sc_local_rms_A", "sc_local_rel_rms", "sc_pairdist_rms_A", "sc_local_bw_ratio"]}}; summary["by_group"][grp] = rec; lines.append(f"| {grp} | {len(g)} | {rec['slae_angular_resid_z']:+.3f} | {rec['sc_local_rms_A']:.4f} | {rec['sc_local_rel_rms']:.4f} | {rec['sc_pairdist_rms_A']:.4f} | {rec['sc_local_bw_ratio']:.4f} |")
    # contexts
    lines += ["", "### Within contexts: Spearman with SLAE A", "", "| Context | n | local RMS | relative RMS | pairdist RMS | local B/W ratio |", "|---|---:|---:|---:|---:|---:|"]
    subsets = {"coil": d[d.SS == "coil"], "coil_exposed_polar": d[(d.SS == "coil") & d.exposed & d.resname.isin(["ASP", "GLU", "LYS", "ARG", "ASN", "GLN", "SER", "THR", "HIS", "TYR", "TRP"])], "SLAE_only": d[d.group == "SLAE_only"], "SLAE_only_coil": d[(d.group == "SLAE_only") & (d.SS == "coil")], "charged_coil": d[(d.SS == "coil") & d.charged], "all": d}
    for name, g in subsets.items():
        rec = {"n": int(len(g))}; vals = []
        for m in ["sc_local_rms_A", "sc_local_rel_rms", "sc_pairdist_rms_A", "sc_local_bw_ratio"]:
            z = g[[m, "slae_angular_resid_z"]].dropna(); rho = float(spearmanr(z[m], z.slae_angular_resid_z).statistic) if len(z) >= 5 else np.nan; rec[m] = rho; vals.append(f"{rho:+.3f}")
        summary["contexts"][name] = rec; lines.append(f"| {name} | {len(g)} | " + " | ".join(vals) + " |")
    summary["per_protein_A_correlations"] = {}
    lines += ["", "Per-protein Spearman of SLAE A with local RMS / pair-distance RMS / local B/W ratio:", "", "| Protein | local RMS | pairdist RMS | local B/W ratio |", "|---|---:|---:|---:|"]
    for chain in PROTS:
        g = d[d.chain == chain]; rec = {}
        for m in ["sc_local_rms_A", "sc_pairdist_rms_A", "sc_local_bw_ratio"]:
            z = g[[m, "slae_angular_resid_z"]].dropna(); rec[m] = float(spearmanr(z[m], z.slae_angular_resid_z).statistic)
        summary["per_protein_A_correlations"][chain] = rec; lines.append(f"| {chain} | {rec['sc_local_rms_A']:+.3f} | {rec['sc_pairdist_rms_A']:+.3f} | {rec['sc_local_bw_ratio']:+.3f} |")
    # models incremental
    internal = ["sc_local_rms_A", "sc_local_rel_rms", "sc_local_between_rms_A", "sc_local_bw_ratio"]
    env_pred = ["sla_env_rel_total", "sla_env_rel_polar", "sla_env_rel_C", "sla_env_bw_ratio", "sla_env_neighbor_turnover"]
    ens_pred = ["ens_rot_rms", "ens_trans_rms_A", "ens_own_dih_rms", "ens_nb_dih_rms", "ens_knn_turnover"]
    basecols = ["CA_RMSF_A", "sidechain_heavy_RMSF_A", "rsa_median", "dssp_H_occ", "dssp_E_occ"]
    lines += ["", "## 3. Incremental models beyond conventional raw covariates, external radial env and explicit ENS geometry", "", "Protein FE, complete cases n=377, standardized OLS HC3 descriptive, LOPO leave-one-protein-out R². Baseline B=CA RMSF+raw sidechain RMSF+RSA+DSSP H/E. Blocks: S internal side-chain shape (local RMS, relative RMS, between RMS, B/W ratio); E external radial env block (round17); G explicit ENS input geometry block (round16).", "", "| Outcome | B R²/LOPO | B+S R²/LOPO | B+G R²/LOPO | B+G+S R²/LOPO | B+G+E+S R²/LOPO |", "|---|---:|---:|---:|---:|---:|"]
    for out in ["slae_angular_resid_z", "C_shared", "D_discord", "resid_z", "logBW"]:
        dd = d.dropna(subset=basecols + internal + env_pred + ens_pred + [out]).copy()
        for c in basecols + internal + env_pred + ens_pred: dd[c + "_s"] = (dd[c] - dd[c].mean()) / dd[c].std(ddof=1)
        def fit(cols):
            r = smf.ols(out + " ~ " + " + ".join([c + "_s" for c in cols]) + " + C(chain)", data=dd).fit(cov_type="HC3"); return float(r.rsquared), lopo_r2(dd, out, cols), r
        res = {}
        for nm, cols in [("B", basecols), ("BS", basecols + internal), ("BG", basecols + ens_pred), ("BGS", basecols + ens_pred + internal), ("BGES", basecols + ens_pred + env_pred + internal)]: res[nm] = fit(cols)
        summary["models"][out] = {"n": int(len(dd)), **{nm: {"R2": v[0], "LOPO": v[1]} for nm, v in res.items()}}
        lines.append(f"| {out} | {res['B'][0]:.3f}/{res['B'][1]:+.3f} | {res['BS'][0]:.3f}/{res['BS'][1]:+.3f} | {res['BG'][0]:.3f}/{res['BG'][1]:+.3f} | {res['BGS'][0]:.3f}/{res['BGS'][1]:+.3f} | {res['BGES'][0]:.3f}/{res['BGES'][1]:+.3f} |")
        if out == "slae_angular_resid_z":
            lines += ["", "### Standardized coefficients for SLAE A in B+G+S model (per SD; HC3 CI)", "", "| Predictor | beta [95% CI] | p |", "|---|---:|---:|"]
            r = res["BGS"][2]; summary["models"]["A_BGS_standardized_coeffs"] = {}
            for c in basecols + ens_pred + internal:
                k = c + "_s"; ci = r.conf_int().loc[k]; rec = {"beta": float(r.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p": float(r.pvalues[k])}; summary["models"]["A_BGS_standardized_coeffs"][c] = rec; lines.append(f"| {c} | {rec['beta']:+.3f} [{rec['ci95'][0]:+.3f},{rec['ci95'][1]:+.3f}] | {rec['p']:.4g} |")
    lines += ["", "## 4. What this batch means (Tier 0 explanatory, in-sample, approximate internal side-chain geometry)", "", "1. **Own-side-chain local displacement is dominated by conventional side-chain mobility, not a SLAE-specific angular signal.** `sc_local_rms_A` correlates +.840 with raw side-chain RMSF and +.625 with χ1 circular variance; normalized relative RMS correlates +.886 with raw side-chain RMSF and +.757 with χ1 circvar; with SLAE A the correlations are only +.175/+.196. Pure intra-residue side-chain pair-distance dispersion (which ignores overall orientation) is essentially unrelated to A (ρ=+.009, n=341). Thus SLAE angular-plasticity residual A is not primarily tracking simple internal side-chain shape expansion.", "", "2. **SLAE-only residues do have higher local side-chain dispersion than other residues, but it is not specific to them.** SLAE-only mean local RMS .834 Å vs other .636 Å; relative RMS .447 vs .378; pair-distance RMS .103 vs .076 Å. Both-high residues are at least as high or higher (local .862 Å, relative .528, pairdist .074). ENS-only is near other (.641/.380). So local side-chain flexibility is associated with the high-tail groups generally, not a unique SLAE-only chemical-environment phenotype; with A overall ρ only .175 because both-high dominates the high-A/high-shape overlap.", "", "3. **Within the small SLAE-only group, A tracks replica-persistent local side-chain geometry rather than total shape fluctuation.** A–local between/within ratio is +.591 in SLAE-only (n=19), +.503 in SLAE-only coil (n=11), +.275 in coil+exposed+polar (n=81), +.168 all coils, +.090 overall. Local RMS A correlations per protein are weak/inconsistent (DHFR+.191,RNase+.278,2pu9+.037); pairdist inconsistent (+.039,−.140,+.159). The SLAE-only subgroup association is hypothesis-compatible but underpowered/posthoc and does not survive as a specific exposed-polar/charged effect.", "", "4. **Incremental models: internal shape adds modest out-of-sample signal over raw conventional covariates but not over explicit ENS backbone-neighbor geometry.** For SLAE A: B R².050/LOPO−.004; B+S .139/+.047; B+G .325/+.249; B+G+S .339/+.239 (no gain over G alone); B+G+E+S .359/+.206. For shared C: B−.010 → B+S+.104 → B+G+.199 → B+G+S+.221 (small +.022 LOPO over G alone) → full+.166. D remains non-generalizable (all LOPO negative). E and raw logBW do show internal-shape block gains over B (E B+S LOPO+.089 vs−.016; logBW B+S+.322 vs B+.086), but with G+E+S full model E drops to−.043 and logBW+.491; internal side-chain flexibility looks like a generic motion-amplitude correlate of raw ENS divergence, not a stable independent predictor of residual E once all geometry/token covariates enter. In the A B+G+S model ENS own-dihedral (+.557,p2.7e-17) and relative translation (+.290,p.00014) remain dominant explicit geometry correlates; raw side-chain RMSF conditional β+.623 and local RMS β−.448 have opposite signs (collinear/suppression, not causal).", "", "5. **Overall conclusion of rounds17–18 SLAE-side tests and limits.** Neither approximate external radial chemical-environment dispersion nor internal/directional side-chain local-coordinate shape provides a specific, generalizable physical-input explanation of the SLAE-only coil/exposed-polar tail; both mostly overlap conventional mobility/exposure or generic replica-persistent motion, and neither improves on explicit ENS backbone-neighborhood geometry for SLAE A. This does not refute SLAE sensitivity to exact learned all-atom environment directions/energetics; our handcrafted proxies are coarse and same-trajectory in-sample. At this point further handcrafted in-sample feature stacking has diminishing returns; the decisive next evidence is either direct controlled perturbation of the archived SLAE/ENSEMBITS encoders (side-chain-only changes vs backbone shape changes) or independent-replica/force-field generalization once DHFR MD completes. Tier0 explanatory; no mechanism claim.", ""]
    (OUT / "sla_internal_shape_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "sla_internal_shape_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote sla_internal_shape_metrics.csv, with_canonical.csv, summary.md/json", f"elapsed={time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
