#!/usr/bin/env python3
"""Apply the frozen DHFR-time-envelopes-v1 protocol to NEW independent CUDA MD.

Refuses to evaluate unless every requested trajectory has done.json status ok.
This is validation code for completed trajectories; it never edits the freeze.
"""
from __future__ import annotations
import argparse, json, sys, time, itertools
from pathlib import Path
import numpy as np, pandas as pd, torch, mdtraj as md
from scipy.stats import spearmanr, pearsonr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
SIB = WS / "ARCHIVE/microenv-precursor-transitions"
if not SIB.exists(): SIB = WS / "microenv-precursor-transitions"
sys.path.insert(0, str(SIB / "tools/Ensembits_release"))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model
FREEZE = ROOT / "05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json"
OUT = HERE / "frozen_validation_results"
MAX_ASA = {"ALA":129.0,"ARG":274.0,"ASN":195.0,"ASP":193.0,"CYS":167.0,"GLN":225.0,"GLU":223.0,"GLY":104.0,"HIS":224.0,"ILE":197.0,"LEU":201.0,"LYS":236.0,"MET":224.0,"PHE":240.0,"PRO":159.0,"SER":155.0,"THR":172.0,"TRP":285.0,"TYR":263.0,"VAL":174.0}


def load_run(d):
    d = Path(d)
    done = json.loads((d / "done.json").read_text(encoding="utf-8"))
    if done.get("status") != "ok":
        raise RuntimeError(f"run not ok: {d}")
    pdb, dcd = str(d / "equilibrated.pdb"), str(d / "production.dcd")
    top = md.load_topology(pdb)
    residues = [r for r in top.residues if r.is_protein]
    assert len(residues) == 159, len(residues)
    prot_atoms = [a.index for a in top.atoms if a.residue.is_protein]
    bb_full = []
    for r in residues:
        names = {a.name: a.index for a in r.atoms}
        bb_full.extend([names["N"], names["CA"], names["C"]])
    pos = {a: i for i, a in enumerate(prot_atoms)}
    bb_sub = [pos[a] for a in bb_full]
    t = md.load(dcd, top=pdb, atom_indices=prot_atoms)
    if t.n_frames < 1000:
        raise RuntimeError(f"incomplete DCD frames {t.n_frames}<1000 in {d}; not evaluating partial trajectory")
    t = t[:1000]
    xyz_A = (t.xyz.astype(np.float32) * 10.0)
    bb = xyz_A[:, bb_sub, :].reshape(1000, 159, 3, 3)  # frames,L,N/CA/C,xyz Angstrom
    pidx = np.arange(9, 1000, 10)  # frames at trajectory times 1..100 ns (10th,20th,...1000th)
    coords = bb[pidx].copy()
    tp = t[pidx]
    # Implementation fix 2027-01-02 round33: raw new-MD DCD is not pre-fitted. Compute
    # CA RMSF after Kabsch-superposing each P100 frame to the first P100 frame, matching
    # the ATLAS _fit.xtc convention used to derive discovery CA_RMSF_A. ENSEMBITS
    # descriptors are SE(3)-invariant, but RMSF residualization is frame dependent.
    ca_raw = coords[:, :, 1, :].astype(float)
    ref_ca = ca_raw[0]; mu_ref = ref_ca.mean(axis=0)
    aligned_ca = np.empty_like(ca_raw); aligned_coords = np.empty_like(coords, dtype=np.float32)
    for fi in range(ca_raw.shape[0]):
        P = ca_raw[fi]; mu_p = P.mean(axis=0); H = (P - mu_p).T @ (ref_ca - mu_ref)
        U, S, Vt = np.linalg.svd(H); ds = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1.0, 1.0, ds]) @ U.T
        aligned_ca[fi] = (R @ (P - mu_p).T).T + mu_ref
        # Apply the same rigid transform to N/CA/C so cohort window RMSF computed from coords is not a raw global-frame artifact. ENS descriptors are SE(3)-invariant.
        aligned_coords[fi] = ((R @ (coords[fi].astype(float).reshape(-1, 3) - mu_p).T).T + mu_ref).reshape(coords.shape[1:])
    coords = aligned_coords; ca = aligned_ca
    rmsf = np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0))
    # chi1 circular variance on identical P100 frames
    ci, chi = md.compute_chi1(tp)
    cv = np.full(159, np.nan)
    # Implementation fix 2027-01-02 round33: ci is (n_chi,4) atom-index tuples and
    # chi is (n_frames,n_chi) angles. Aggregate each torsion across frames and map
    # its central CA atom to the 0-based protein residue index. Torsion-less residues stay NaN.
    _chi_atoms = list(tp.topology.atoms)
    _chi_res = np.array([_chi_atoms[int(row[1])].residue.index for row in ci], dtype=int)
    assert len(_chi_res) == chi.shape[1]
    for k, ri in enumerate(_chi_res):
        ang = chi[:, k]
        cv[ri] = 1.0 - np.abs(np.exp(1j * ang).mean())
    sasa = md.shrake_rupley(tp, mode="residue", n_sphere_points=960) * 100.0
    norm_names = {"HID":"HIS","HIE":"HIS","HIP":"HIS","CYX":"CYS"}
    names = [norm_names.get(r.name, r.name) for r in tp.topology.residues]
    maxasa = np.array([MAX_ASA[x] for x in names])
    rsa = np.median(sasa / maxasa[None, :], axis=0)
    assert len(rmsf) == len(cv) == len(rsa) == 159
    # Raw phi/psi across every available saved frame (100 ps spacing) for physical validation.
    phi_idx, phi = md.compute_phi(t); psi_idx, psi = md.compute_psi(t)
    # Implementation fix 2027-01-02: mdtraj returns atom indices. Map the central
    # residue atom of each torsion to its 0-based protein-residue index so the
    # per-residue divergence matrix can be populated. Frozen regions/contrasts unchanged.
    _atoms = list(t.topology.atoms)
    phi_res = np.array([_atoms[int(i)].residue.index for i in phi_idx[:, 1]], dtype=int)
    psi_res = np.array([_atoms[int(i)].residue.index for i in psi_idx[:, 0]], dtype=int)
    return {"coords": coords, "rmsf": rmsf, "chi1": cv, "rsa": rsa, "all_bb": bb,
            "phi_idx": phi_idx, "phi": phi, "psi_idx": psi_idx, "psi": psi,
            "phi_res": phi_res, "psi_res": psi_res, "done": done}


def torsion_divergence(runs, kind, frame_idx=None):
    arrs = []
    for run in runs:
        idx = run[f"{kind}_res"]; ang = run[kind] if frame_idx is None else run[kind][frame_idx]
        ms = np.sin(ang).mean(axis=0); mc = np.cos(ang).mean(axis=0)
        # idx is the 0-based residue-index array mapped from mdtraj atom indices in load_run.
        arrs.append((idx, ms, mc))
    assert all(np.array_equal(arrs[0][0], x[0]) for x in arrs)
    res = arrs[0][0]
    msin = np.mean([x[1] for x in arrs], axis=0); mcos = np.mean([x[2] for x in arrs], axis=0)
    div = 1.0 - np.sqrt(msin ** 2 + mcos ** 2)
    per_res = np.full((len(res), 159), np.nan)
    for j, ri in enumerate(res):
        per_res[j, int(ri)] = div[j]
    out = np.nanmean(per_res, axis=0)
    # First residue has no phi and last residue has no psi by construction; keep those undefined entries as NaN so regional means ignore them. All defined residues must be finite.
    assert np.isfinite(out[np.isfinite(out)]).all() and np.isfinite(out).sum() >= 157
    return out


def cohort_encode(seeds, dirs, model, ens, device, freeze):
    runs = [load_run(d) for d in dirs]
    chi = np.mean([x["chi1"] for x in runs], axis=0); rsa = np.mean([x["rsa"] for x in runs], axis=0)
    has = np.isfinite(chi).astype(int); chi0 = np.nan_to_num(chi, nan=0.0)
    rows = []
    times_ps = (np.arange(1000) + 1) * 100.0
    # Window-specific torsion divergence is computed inside the window loop on matching P100 DCD frames (fix round62).
    contact_dist = []  # 3,100 minimum CA distance 22-26 vs142-150
    for run in runs:
        ca = run["all_bb"][:, :, 1, :].astype(float)
        a = ca[:, 21:26, :]; b = ca[:, 141:150, :]
        dist = np.sqrt(((a[:, :, None, :] - b[:, None, :, :]) ** 2).sum(-1))
        contact_dist.append(dist.min(axis=(1, 2)))
    contact_dist = np.stack(contact_dist)
    for w, (start, end) in enumerate([(i * 5 + 1, i * 5 + 20) for i in range(17)]):
        idx = np.arange(w * 5, w * 5 + 20)
        tors_tables = {kind: torsion_divergence(runs, kind, pidx[idx]) for kind in ("phi", "psi")}
        Hs_all, rmsfs = [], []
        for ri, run in enumerate(runs):
            coords = run["coords"][idx]
            ca = coords[:, :, 1, :].astype(float)
            rmsfs.append(np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0)))
            with torch.no_grad():
                desc = _descriptor(torch.from_numpy(np.ascontiguousarray(coords)), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
                mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device); sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
                desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
                rng = np.random.default_rng(20270600 + 1000 * w + 100 * ri)
                zh = []
                for _ in range(20):
                    perm = rng.permutation(20)
                    z0 = model.encoder(desc[:, perm[:10], :].contiguous()).float().cpu().numpy()
                    z1 = model.encoder(desc[:, perm[10:], :].contiguous()).float().cpu().numpy()
                    zh.append(np.stack([z0, z1], axis=1))
                Hs_all.append(np.stack(zh, axis=0))
        H = np.stack(Hs_all)
        W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
        Hs = H.transpose(0, 1, 3, 2, 4).reshape(3, 40, 159, 128)
        B = np.zeros(159); pairs = {}
        for a, b in ((0, 1), (0, 2), (1, 2)):
            diff = Hs[a][:, None] - Hs[b][None, :]
            dab = np.linalg.norm(diff, axis=-1).mean(axis=(0, 1)); pairs[f"B_R{a+1}_R{b+1}"] = dab; B += dab
        B /= 3.0
        rmsf = np.mean(rmsfs, axis=0)
        X = np.column_stack([np.ones(159), np.log(rmsf), chi0, has, rsa])
        y = np.log(B / W); beta = np.linalg.lstsq(X, y, rcond=None)[0]; fit = X @ beta; resid = y - fit
        rz = (resid - resid.mean()) / resid.std(ddof=1)
        tmask = (times_ps >= start * 1000) & (times_ps <= end * 1000)
        # window-level raw observables
        dmeans = contact_dist[:, tmask].mean(axis=1); crange = float(dmeans.max() - dmeans.min())
        for i in range(159):
            rows.append({"cohort": "+".join(map(str, seeds)), "window": w + 1, "start_ns": start, "end_ns": end,
                         "residue_index": i, "resid": i + 1, "BW_z": float((B / W)[i]), "W_z": float(W[i]),
                         **{k: float(v[i]) for k, v in pairs.items()}, "window_CA_RMSF_A": float(rmsf[i]),
                         "window_resid_z": float(rz[i]), "contact_min_mean_A": dmeans[i], "contact_range_A": crange,
                         "phi_div": float(tors_tables["phi"][i]), "psi_div": float(tors_tables["psi"][i])})
        print("cohort", seeds, "window", w + 1, f"{start}-{end}ns", "done", flush=True)
    df = pd.DataFrame(rows)
    return df, runs


def signflip_one_sided(vals):
    vals = np.asarray(vals, float); n = len(vals); obs = vals.sum(); ge = 0
    for signs in itertools.product((-1.0, 1.0), repeat=n):
        if np.dot(signs, vals) >= obs - 1e-15: ge += 1
    return ge / (2 ** n)


def holm_adjust(pmap):
    keys = sorted(pmap, key=lambda k: pmap[k]); m = len(keys); adjusted = {}; running = 0.0
    for j, k in enumerate(keys):
        val = min(1.0, (m - j) * pmap[k]); running = max(running, val); adjusted[k] = running
    return adjusted


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True, help="completed run directories, in cohort triples")
    args = ap.parse_args()
    if len(args.runs) % 3:
        raise SystemExit("provide complete triples of replicas; refusing to analyze partial cohorts")
    for d in args.runs:
        if not (Path(d) / "done.json").exists():
            raise SystemExit(f"REFUSE: not complete: {d}")
    freeze = json.loads(FREEZE.read_text(encoding="utf-8")); OUT.mkdir(exist_ok=True)
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(SIB / "tools/Ensembits_release/ckpt/bioemu_cath_misato_lam10", device=device); model = ens.model; model.eval()
    cohort_records = []
    for c in range(len(args.runs) // 3):
        dirs = args.runs[3*c:3*c+3]; seeds = [int(Path(d).name.split("seed")[-1].split("_")[0]) for d in dirs]
        df, runs = cohort_encode(seeds, dirs, model, ens, device, freeze)
        df.to_csv(OUT / f"cohort_{c+1}_frozen_window_rows.csv", index=False)
        rec = {"cohort": c + 1, "seeds": seeds, "regions": {}, "primary_contrasts": {}, "template_correlations": {}, "physical_correlations": {}}
        for name, (a, b) in freeze["regions"].items():
            sub = df[(df.resid >= a) & (df.resid <= b)]
            series = sub.groupby("window").agg(mean_resid_z=("window_resid_z", "mean"), mean_BW_z=("BW_z", "mean"), mean_CA_RMSF_A=("window_CA_RMSF_A", "mean"), contact_range_A=("contact_range_A", "first"), phi_div=("phi_div", "mean"), psi_div=("psi_div", "mean")).sort_index()
            rec["regions"][name] = series.round(6).reset_index().to_dict("records")
            tmpl_col = {"Met20_end_22_26": "Met20_end", "FG_core_119_123": "FG_core", "Cterm_142_150": "Cterm"}[name]
            tmpl = [r[3 + list(freeze["discovery_template_region_mean_residual_z"]["columns"][3:]).index(tmpl_col)] for r in freeze["discovery_template_region_mean_residual_z"]["rows"]]
            rec["template_correlations"][name] = {"spearman": float(spearmanr(series.mean_resid_z, tmpl).statistic), "pearson": float(pearsonr(series.mean_resid_z, tmpl).statistic)}
            rec["physical_correlations"][name] = {}
            for col, label in [("contact_range_A", "contact_range"), ("phi_div", "raw_phi_replica_divergence"), ("psi_div", "raw_psi_replica_divergence")]:
                rec["physical_correlations"][name][label] = {"spearman": float(spearmanr(series.mean_resid_z, series[col]).statistic), "pearson": float(pearsonr(series.mean_resid_z, series[col]).statistic)}
            # frozen contrasts, indexed W1..W17
            z = series.mean_resid_z.to_numpy()
            val = float(np.mean(z[5:10]) - 0.5 * (np.mean(z[0:3]) + np.mean(z[13:17]))) if name.startswith("Met20") else (float(np.mean(z[8:17]) - np.mean(z[0:6])) if name.startswith("FG") else float(np.mean(z[4:17]) - np.mean(z[0:3])))
            rec["primary_contrasts"][name] = {"value": val, "direction_positive": bool(val > 0), "discovery_value": freeze["primary_contrasts"]["Met20_end" if name.startswith("Met20") else ("FG_core" if name.startswith("FG") else "Cterm")]["discovery_value"]}
        cohort_records.append(rec)
        print(json.dumps(rec, indent=2), flush=True)
    summary = {"frozen_id": freeze["frozen_prediction_id"], "n_cohorts": len(cohort_records), "n_trajectories": len(args.runs), "cohorts": cohort_records, "pooled_by_region": {}}
    for key in ["Met20_end_22_26", "FG_core_119_123", "Cterm_142_150"]:
        vals = [c["primary_contrasts"][key]["value"] for c in cohort_records]
        summary["pooled_by_region"][key] = {"values": vals, "mean": float(np.mean(vals)), "all_positive": bool(all(v > 0 for v in vals)), "one_sided_signflip_p": signflip_one_sided(vals), "note": "frozen primary rule uses independent cohorts and Holm across 3 regions; with <5 cohorts minimum one-sided p>0.05 even if all positive"}
    raw_p = {k: summary["pooled_by_region"][k]["one_sided_signflip_p"] for k in summary["pooled_by_region"]}
    adj_p = holm_adjust(raw_p)
    for k in raw_p:
        summary["pooled_by_region"][k]["holm_adjusted_p_across_three_regions"] = float(adj_p[k])
        summary["pooled_by_region"][k]["note"] = "frozen primary rule uses independent cohorts and Holm across 3 regions; at n_cohorts=6 with all contrasts positive minimum raw p=1/64=0.015625 and Holm-adjusted p=0.046875; fewer or mixed-sign cohorts cannot declare frozen-significant confirmation"
    (OUT / "frozen_validation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary["pooled_by_region"], indent=2))


if __name__ == "__main__":
    main()
