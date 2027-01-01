#!/usr/bin/env python3
"""Compute conventional flexibility covariates on identical P100 frames (four exploratory proteins).

Outputs per-protein-residue: C-alpha RMSF (P100), chi1 circular variance over
P100 frames, RSA median over P100 frames (Shrake-Rupley from sibling derived
tables), averaged across R1-R3.
"""
from __future__ import annotations
import json
from pathlib import Path
import mdtraj as md
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent
SIB = WS / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
RAW = SIB / "04-data" / "raw" / "atlas" / "extracted"
PHYS = SIB / "04-data" / "derived" / "physical"
OUT = ROOT / "05-analysis" / "results" / "conventional_covariates"
OUT.mkdir(parents=True, exist_ok=True)
BB = {
    "2qev_A": ROOT / "04-data/derived/pilot_backbone_full100",
    "3mx7_A": ROOT / "04-data/derived/pilot_backbone_full100",
    "1utg_A": ROOT / "04-data/derived/inherited_extra",
    "4xo1_A": ROOT / "04-data/derived/inherited_extra",
    "3dau_A": ROOT / "04-data/derived/panel_backbone",
    "7rsa_A": ROOT / "04-data/derived/panel_backbone",
    "2pu9_A": ROOT / "04-data/derived/panel_backbone",
}
MAX_ASA = {"ALA":129.0,"ARG":274.0,"ASN":195.0,"ASP":193.0,"CYS":167.0,"GLN":225.0,"GLU":223.0,"GLY":104.0,"HIS":224.0,"ILE":197.0,"LEU":201.0,"LYS":236.0,"MET":224.0,"PHE":240.0,"PRO":159.0,"SER":155.0,"THR":172.0,"TRP":285.0,"TYR":263.0,"VAL":174.0}


def main():
    for prot, bb in BB.items():
        per_rep = []
        for r in (1, 2, 3):
            coords = np.load(bb / f"{prot}_R{r}_100ns_p100_bb.npy")
            L = coords.shape[1]
            ca = coords[:, :, 1, :].astype(float)
            rmsf = np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0))
            rawdir = ROOT / "04-data" / "raw" / "atlas" / "extracted" if (ROOT / "04-data" / "raw" / "atlas" / "extracted" / prot).exists() else RAW
            traj = md.load_xtc(str(rawdir / prot / f"{prot}_prod_R{r}_fit.xtc"), top=str(rawdir / prot / f"{prot}.pdb"))
            t = np.round(traj.time.astype(float), 6)
            idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
            sub = traj[idx]
            chi1_idx, chi1 = md.compute_chi1(sub)
            cv = np.full(L, np.nan)
            # mdtraj returns indices (n_chi,4) and angles (n_frames,n_chi).
            # Compute the circular mean over TIME for each residue individually.
            assert chi1.shape == (len(idx), len(chi1_idx))
            for k, row in enumerate(chi1_idx):
                ri = traj.topology.atom(int(row[0])).residue.index
                cv[ri] = 1.0 - np.abs(np.exp(1j * chi1[:, k]).mean())
            if (PHYS / f"{prot}_R{r}.npz").exists():
                phys = np.load(PHYS / f"{prot}_R{r}.npz")
                rsa = np.nanmedian(phys["rsa"][idx], axis=0)
            else:
                # New S4 proteins are not in sibling's old physical tables:
                # compute Shrake-Rupley RSA on the same selected P100 frames.
                sasa_A2 = md.shrake_rupley(sub, mode="residue", n_sphere_points=960) * 100.0
                maxasa = np.array([MAX_ASA[rr.name] for rr in sub.topology.residues])
                rsa = np.median(sasa_A2 / maxasa[None, :], axis=0)
            assert len(rsa) == L
            per_rep.append(pd.DataFrame({"residue_index": np.arange(L), f"R{r}_rmsf": rmsf, f"R{r}_chi1": cv, f"R{r}_rsa": rsa}))
        df = per_rep[0]
        for x in per_rep[1:]:
            df = df.merge(x, on="residue_index")
        df["protein"] = prot
        df["CA_RMSF_A"] = df[[f"R{r}_rmsf" for r in (1, 2, 3)]].mean(axis=1)
        df["chi1_circvar"] = df[[f"R{r}_chi1" for r in (1, 2, 3)]].mean(axis=1)
        df["rsa_median"] = df[[f"R{r}_rsa" for r in (1, 2, 3)]].mean(axis=1)
        df["has_chi1"] = df.chi1_circvar.notna().astype(int)
        df["chi1_zero_filled"] = df.chi1_circvar.fillna(0.0)
        df.to_csv(OUT / f"{prot}_conventional_covariates.csv", index=False)
        print(prot, "L", len(df), "mean RMSF", round(df.CA_RMSF_A.mean(), 3), "mean chi1", round(df.chi1_circvar.mean(), 3), "mean RSA", round(df.rsa_median.mean(), 3), flush=True)


if __name__ == "__main__":
    main()
