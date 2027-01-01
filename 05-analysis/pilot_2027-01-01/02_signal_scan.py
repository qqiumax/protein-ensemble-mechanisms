#!/usr/bin/env python3
"""Exploratory sensor cross-check on six native ATLAS ensembles.

Inputs are already-computed SLAE residue embeddings (90 frames x L x 128) and
ENSEMBITS tokens computed from the same 90 N/CA/C frames. Outputs one row per
(protein, replica, residue) with two representation readouts and simple
physical comparators. This script describes signals; it tests no mechanism.
"""
from __future__ import annotations

import json
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE_ROOT = ROOT.parent / "microenv-precursor-transitions"
RAW = SOURCE_ROOT / "04-data" / "raw" / "atlas" / "extracted"
SLAE_DIR = SOURCE_ROOT / "05-analysis" / "results" / "embeddings"
PHYS = SOURCE_ROOT / "04-data" / "derived" / "physical"
TOK = HERE / "tokens"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

PAIRS = [("2qev_A", r) for r in (1, 2, 3)] + [("3mx7_A", r) for r in (1, 2, 3)]


def circular_var(angles: np.ndarray) -> np.ndarray:
    """1 - resultant length of unit vectors; angles (P, n_res)."""
    return (1.0 - np.abs(np.exp(1j * angles).mean(axis=0))).astype(float)


def scan_one(chain: str, rep: int) -> pd.DataFrame:
    embz = np.load(SLAE_DIR / f"{chain}_R{rep}__baseline__base.npz")
    E = embz["embeddings"].astype(np.float64)  # P,L,D
    frames = embz["frame_indices"].astype(int)
    resids = embz["resids"]
    resnames = embz["resnames"]
    P, L, D = E.shape

    coords = np.load(ROOT / "04-data" / "derived" / "pilot_backbone" / f"{chain}_R{rep}_baseline90_bb.npy")
    ca = coords[:, :, 1, :].astype(np.float64)
    ca_mean = ca.mean(axis=0)
    ca_rmsf = np.sqrt(((ca - ca_mean) ** 2).sum(axis=-1).mean(axis=0))

    # Side-chain chi1 and chi2 circular variance over the identical frames.
    pdb = RAW / chain / f"{chain}.pdb"
    xtc = RAW / chain / f"{chain}_prod_R{rep}_fit.xtc"
    traj = md.load_xtc(str(xtc), top=str(pdb))
    sub = traj[frames]
    chi1_idx, chi1 = md.compute_chi1(sub)
    cv1 = np.full(L, np.nan)
    for row, a in zip(chi1_idx, circular_var(chi1)):
        ri = traj.topology.atom(int(row[0])).residue.index
        cv1[ri] = a
    chi2_idx, chi2 = md.compute_chi2(sub)
    cv2 = np.full(L, np.nan)
    for row, a in zip(chi2_idx, circular_var(chi2)):
        ri = traj.topology.atom(int(row[0])).residue.index
        cv2[ri] = a

    # SLAE: ensemble dispersion, effective dimensionality of displacement,
    # and mean embedding radius (to check that dispersion is not just norm).
    mu = E.mean(axis=0)
    disp = np.sqrt(((E - mu) ** 2).mean(axis=(0, 2)))
    norms = np.linalg.norm(E, axis=-1)
    mean_norm = norms.mean(axis=0)
    # PCA on time-centred embeddings; top component energy fraction.
    Xc = E - mu
    pc1 = np.zeros(L)
    pr = np.zeros(L)
    for i in range(L):
        X = Xc[:, i, :]
        s = np.linalg.svd(X, compute_uv=False) ** 2
        keep = s > 1e-12
        s = s[keep]
        pc1[i] = s[0] / s.sum() if len(s) else np.nan
        pr[i] = (s.sum() ** 2) / (s ** 2).sum() if len(s) else np.nan

    # Conventional solvent exposure from the sibling project's derived table.
    phys = np.load(PHYS / f"{chain}_R{rep}.npz")
    bidx = phys["baseline_sub"].astype(int)
    if not np.array_equal(frames, bidx):
        raise RuntimeError(f"{chain} R{rep}: frame grid differs from physical baseline_sub")
    rsa = np.nanmedian(phys["rsa"][bidx], axis=0)

    tk = np.load(TOK / f"{chain}_R{rep}_ensembits.npz")
    assert len(tk["tokens_L0"]) == L

    return pd.DataFrame({
        "protein": chain, "replica": rep, "residue_index": np.arange(L),
        "resid": resids, "resname": resnames,
        "ca_rmsf_A": ca_rmsf, "chi1_circvar": cv1, "chi2_circvar": cv2,
        "rsa_median": rsa, "slae_disp": disp, "slae_mean_norm": mean_norm,
        "slae_pc1_frac": pc1, "slae_participation_ratio": pr,
        "ens_L0": tk["tokens_L0"], "ens_L1": tk["tokens_rvq"][:, 1], "ens_L2": tk["tokens_rvq"][:, 2],
    })


def main() -> None:
    df = pd.concat([scan_one(c, r) for c, r in PAIRS], ignore_index=True)
    df.to_csv(OUT / "pilot_residue_sensors.csv", index=False)
    summary = {"n_rows": int(len(df)), "proteins": {}}
    for chain, g in df.groupby("protein"):
        sg = {"n_residues": int(g.groupby("replica").size().iloc[0]), "n_replicas": int(g.replica.nunique())}
        # token reproducibility at each RVQ level, per residue position
        piv = g.pivot(index="residue_index", columns="replica", values="ens_L0")
        same_all = (piv.nunique(axis=1) == 1)
        sg["L0_same_all3"] = int(same_all.sum())
        sg["L0_pairwise_agreement"] = float(
            np.mean([(piv[a] == piv[b]).mean() for a, b in [(1, 2), (1, 3), (2, 3)]])
        )
        for lev in (1, 2):
            pv = g.pivot(index="residue_index", columns="replica", values=f"ens_L{lev}")
            sg[f"L{lev}_pairwise_agreement"] = float(
                np.mean([(pv[a] == pv[b]).mean() for a, b in [(1, 2), (1, 3), (2, 3)]])
            )
        # Sensors averaged over replicas (descriptive): correlations across residues
        avg = g.groupby("residue_index")[["ca_rmsf_A", "chi1_circvar", "chi2_circvar", "rsa_median", "slae_disp", "slae_mean_norm"]].mean()
        corr = {}
        for x, y in [("slae_disp", "ca_rmsf_A"), ("slae_disp", "chi1_circvar"), ("slae_disp", "chi2_circvar"),
                     ("slae_disp", "slae_mean_norm"), ("ca_rmsf_A", "chi1_circvar")]:
            h = avg[[x, y]].dropna()
            rho, p = spearmanr(h[x], h[y])
            corr[f"{x}__vs__{y}"] = {"spearman_rho": float(rho), "p_uncorrected": float(p), "n_residues": int(len(h))}
        sg["spearman_across_residue_means"] = corr
        # Cross-replica reproducibility of per-residue signals.
        repro = {}
        for val in ("ca_rmsf_A", "chi1_circvar", "slae_disp"):
            pv = g.pivot(index="residue_index", columns="replica", values=val)
            rhos = []
            for a, b in [(1, 2), (1, 3), (2, 3)]:
                h = pv[[a, b]].dropna()
                rhos.append(float(spearmanr(h[a], h[b]).statistic))
            repro[val] = {"pairwise_spearman": rhos, "mean": float(np.mean(rhos))}
        sg["cross_replica_reproducibility"] = repro
        summary["proteins"][chain] = sg
    (OUT / "pilot_signal_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
