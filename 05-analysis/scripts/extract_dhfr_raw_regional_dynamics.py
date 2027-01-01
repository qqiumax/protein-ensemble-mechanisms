#!/usr/bin/env python3
"""Extract model-free raw regional dynamics targets for DHFR discovery trajectories (goal round 29 overnight quiet work).

No ENSEMBITS/SLAE features or residuals used. Existing ATLAS 3dau_A R1-R3 raw all-atom trajectories only, P100 frames (100 per replica).
Outputs per-frame CA loop-contact distances and per-window raw regional geometry/torsion summaries for frozen regions:
Met20_end residues22-26, FG_core119-123, Cterm142-150 (1-based canonical DHFR numbering as frozen validator).
Tier0 raw target table for later prespecified temporal-wave prediction; no association/modeling run here.
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted" / "3dau_A"
OUT = ROOT / "05-analysis" / "results" / "prediction_pilot"
OUT.mkdir(parents=True, exist_ok=True)
REGIONS = {"Met20_end": (22, 26), "FG_core": (119, 123), "Cterm": (142, 150)}
PAIRS = [("Met20_end", "Cterm"), ("Met20_end", "FG_core"), ("FG_core", "Cterm")]
WINDOWS = [(i * 5 + 1, i * 5 + 20) for i in range(17)]


def main():
    t0 = time.time(); contacts_rows = []; win_rows = []; per_res_rows = []; qc = {}
    for rep in (1, 2, 3):
        traj = md.load_xtc(str(RAW / f"3dau_A_prod_R{rep}_fit.xtc"), top=str(RAW / "3dau_A.pdb"))
        t = np.round(traj.time.astype(float), 6)
        # ATLAS frames at 10 ps spacing; nearest saved times 1..100 ns (P100)
        idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
        assert len(set(idx.tolist())) == 100
        sub = traj[idx]; del traj
        residues = list(sub.topology.residues); assert len(residues) == 159 and all(r.is_protein for r in residues)
        ca_idx = np.array([next(a.index for a in r.atoms if a.name == "CA") for r in residues])
        xyzA = sub.xyz.astype(np.float64) * 10.0
        ca = xyzA[:, ca_idx, :]  # 100,L,3 Å
        # contacts per frame: minimum CA distance between region residue sets
        for name, (a, b) in REGIONS.items():
            i = np.arange(a - 1, b); j = np.arange(REGIONS["Cterm"][0] - 1, REGIONS["Cterm"][1]) if False else None
        pair_dist = {}
        for ra, rb in PAIRS:
            ia = np.arange(REGIONS[ra][0] - 1, REGIONS[ra][1]); ib = np.arange(REGIONS[rb][0] - 1, REGIONS[rb][1])
            d = np.sqrt(((ca[:, ia, None, :] - ca[:, None, ib, :]) ** 2).sum(-1))  # 100,na,nb
            pair_dist[(ra, rb)] = d.min(axis=(1, 2))
            for f in range(100): contacts_rows.append({"replica": rep, "time_ns": f + 1, "pair": f"{ra}--{rb}", "min_CA_distance_A": float(pair_dist[(ra, rb)][f])})
        # raw backbone phi/psi on P100 frames
        phi_idx, phi = md.compute_phi(sub); psi_idx, psi = md.compute_psi(sub)
        # mdtraj returns atom indices; map to residue indices using topology
        top_atoms = list(sub.topology.atoms)
        phi_res = np.array([top_atoms[int(i)].residue.index for i in phi_idx[:, 1]], dtype=int)
        psi_res = np.array([top_atoms[int(i)].residue.index for i in psi_idx[:, 0]], dtype=int)
        assert len(phi_res) == 158 and len(psi_res) == 158
        # global drift metrics per frame: CA RMSD to frame0 and Rg
        ref = ca[0] - ca[0].mean(axis=0); rg = np.sqrt(((ca - ca.mean(axis=1, keepdims=True)) ** 2).sum(-1).mean(axis=1))
        # simple Kabsch RMSD to first-frame reference
        rmsd = []
        for f in range(100):
            X = ca[f] - ca[f].mean(axis=0); H = ref.T @ X; U, S, Vt = np.linalg.svd(H); dsign = np.sign(np.linalg.det(Vt.T @ U.T)); D = np.diag([1, 1, dsign]); R = Vt.T @ D @ U.T; Xr = (R @ X.T).T; rmsd.append(float(np.sqrt(((Xr - ref) ** 2).sum(-1).mean())))
        rmsd = np.array(rmsd)
        # helper to aggregate region torsion per frame window
        for w, (start, end) in enumerate(WINDOWS):
            # P100 frame indices time ns start..end inclusive => 0-based start-1 .. end-1 (20 frames)
            sl = slice(start - 1, end); frames = np.arange(start - 1, end); nf = len(frames); assert nf == 20
            for rname, (a, b) in REGIONS.items():
                ri = np.arange(a - 1, b)
                # CA RMSF within window about region-free per-residue mean over frames
                loc = ca[sl][:, ri, :]; rmsf_res = np.sqrt(((loc - loc.mean(axis=0, keepdims=True)) ** 2).sum(-1).mean(axis=0))
                rec = {"replica": rep, "window": w + 1, "start_ns": start, "end_ns": end, "region": rname, "n_residues": len(ri), "raw_region_CA_RMSF_A": float(rmsf_res.mean()), "global_CA_RMSD_to_first_A": float(rmsd[sl].mean()), "global_Rg_A": float(rg[sl].mean())}
                for kind, angles, resmap in [("phi", phi, phi_res), ("psi", psi, psi_res)]:
                    vals = []
                    for rr in ri:
                        col = np.where(resmap == rr)[0]
                        if len(col) == 0: continue
                        ang = angles[sl, col[0]]; cv = 1.0 - np.abs(np.exp(1j * ang).mean()); vals.append(cv)
                        per_res_rows.append({"replica": rep, "window": w + 1, "residue_index": int(rr), "resname": str(residues[rr].name), "region": rname, "kind": kind, "circular_variance": float(cv), "mean_sin": float(np.sin(ang).mean()), "mean_cos": float(np.cos(ang).mean())})
                    if vals: rec[f"raw_{kind}_circvar_mean"] = float(np.mean(vals))
                for ra, rb in PAIRS:
                    if rname == ra or rname == rb:
                        # assign pair-specific columns to both involved regions for convenience
                        rec[f"contact_{ra}--{rb}_mean_A"] = float(pair_dist[(ra, rb)][sl].mean())
                        rec[f"contact_{ra}--{rb}_min_A"] = float(pair_dist[(ra, rb)][sl].min())
                win_rows.append(rec)
        qc[f"R{rep}"] = {"n_frames": int(sub.n_frames), "n_residues": len(residues), "phi_count": int(len(phi_res)), "psi_count": int(len(psi_res)), "frames_times_first_last": [float(sub.time[0]), float(sub.time[-1])]}
        print("R", rep, "done", qc[f"R{rep}"], f"elapsed={time.time()-t0:.1f}s", flush=True)
    contacts = pd.DataFrame(contacts_rows); contacts.to_csv(OUT / "dhfr_raw_regional_contacts_per_frame.csv", index=False)
    win = pd.DataFrame(win_rows); perres = pd.DataFrame(per_res_rows); win.to_csv(OUT / "dhfr_raw_regional_dynamics_windows.csv", index=False); perres.to_csv(OUT / "dhfr_raw_residue_torsions_windows.csv", index=False)
    meta = {"tier": "Tier0 model-free raw target extraction only; no associations/model features computed", "script": "05-analysis/scripts/extract_dhfr_raw_regional_dynamics.py", "source": "ATLAS v2 3dau_A R1-R3 raw all-atom fit.xtc P100 frames", "regions_1based": REGIONS, "windows_overlapping_20ns_step5ns": WINDOWS, "n_window_rows": int(len(win)), "n_contact_rows": int(len(contacts)), "n_per_residue_torsion_rows": int(len(perres)), "qc": qc, "raw_metrics": ["region CA RMSF within window (no global alignment beyond ATLAS fit coordinates)", "CA circular variance of phi/psi within window per residue then mean over region", "minimum CA distance between region pairs per frame and window summaries", "global CA RMSD to first P100 frame via Kabsch and Rg for drift baselines"], "limitations": ["CA distance contacts only, not heavy-atom/H-bond/contacts with hydrogens", "raw phi/psi gaps absent? mdtraj returns bonded dihedrals; regions fully covered", "overlapping windows not independent", "target table only; no predictive claim"]}
    (OUT / "dhfr_raw_regional_dynamics_metadata.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print("wrote raw regional dynamics targets", len(win), len(contacts), len(perres), f"elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
