#!/usr/bin/env python3
"""Scan ENSEMBITS token stability/divergence at all RVQ levels for P100 ensembles.

Inputs: tokens directory containing <chain>_R{1,2,3}_ensembits_full100.npz
(keys full (L,3), halves (K,2,L,3)), and metadata dir containing
<chain>_R1_resids.npy / resnames.npy. Outputs per-residue CSV and summary JSON.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd

THRESHOLDS = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chains", nargs="+", required=True)
    ap.add_argument("--tokens-dir", required=True)
    ap.add_argument("--meta-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    tokdir, metadir, outdir = Path(args.tokens_dir), Path(args.meta_dir), Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for chain in args.chains:
        resids = np.load(metadir / f"{chain}_R1_resids.npy")
        resnames = np.load(metadir / f"{chain}_R1_resnames.npy")
        L = len(resids)
        data = {}
        for lev in (0, 1, 2):
            zs = [np.load(tokdir / f"{chain}_R{r}_ensembits_full100.npz") for r in (1, 2, 3)]
            full = np.stack([z["full"][:, lev] for z in zs], axis=1)  # L,3
            fr, fm = [], []
            for r, z in enumerate(zs):
                h = z["halves"][:, :, :, lev]  # K,2,L
                fr.append((h[:, 0] == h[:, 1]).mean(axis=0))
                fm.append((h == full[None, None, :, r]).mean(axis=(0, 1)))
            frac = np.stack(fr, axis=1)  # L,3
            fmatch = np.stack(fm, axis=1)
            divergent = np.array([len(set(row)) > 1 for row in full])
            data[lev] = {"full": full, "frac": frac, "fmatch": fmatch, "divergent": divergent}
        df = pd.DataFrame({"chain": chain, "residue_index": np.arange(L), "resid": resids, "resname": resnames})
        rec = {"n_residues": int(L), "n_full_divergent_by_level": {}, "mean_within_half_agreement": {}, "strict_rdet": {}, "threshold_counts": {}, "rdet_resids": {}}
        flags = {}
        for lev in (0, 1, 2):
            d = data[lev]
            for r in range(3):
                df[f"L{lev}_R{r+1}_full_token"] = d["full"][:, r]
                df[f"L{lev}_R{r+1}_half_agreement"] = d["frac"][:, r]
                df[f"L{lev}_R{r+1}_fullmatch_fraction"] = d["fmatch"][:, r]
            minfrac = d["frac"].min(axis=1)
            minfm = d["fmatch"].min(axis=1)
            df[f"L{lev}_min_half_agreement"] = minfrac
            df[f"L{lev}_min_fullmatch_fraction"] = minfm
            df[f"L{lev}_full_divergent"] = d["divergent"]
            rec["n_full_divergent_by_level"][f"L{lev}"] = int(d["divergent"].sum())
            rec["mean_within_half_agreement"][f"L{lev}"] = float(d["frac"].mean())
            tc = {}
            for th in THRESHOLDS:
                flag = (minfrac >= th) & (minfm >= th) & d["divergent"]
                flags[(lev, th)] = flag
                df[f"L{lev}_rdet_ge{int(round(th*100))}"] = flag
                tc[f"ge{int(round(th*100))}"] = int(flag.sum())
            rec["threshold_counts"][f"L{lev}"] = tc
            strict = flags[(lev, 1.0)]
            rec["strict_rdet"][f"L{lev}"] = int(strict.sum())
            rec["rdet_resids"][f"L{lev}_strict"] = [{"resid": int(resids[i]), "resname": str(resnames[i])} for i in np.where(strict)[0]]
        # Cross-level convergent flags at each threshold.
        rec["convergent_ge2_levels"] = {}
        for th in THRESHOLDS:
            rows = []
            for i in range(L):
                hit = [lev for lev in (0, 1, 2) if flags[(lev, th)][i]]
                if len(hit) >= 2:
                    rows.append({"resid": int(resids[i]), "resname": str(resnames[i]), "levels": [f"L{x}" for x in hit]})
            rec["convergent_ge2_levels"][f"ge{int(round(th*100))}"] = rows
        summary[chain] = rec
        df.to_csv(outdir / f"{chain}_token_stability.csv", index=False)
        print(chain, "L", L, "strict rdet", {k: v for k, v in rec["strict_rdet"].items()}, "agreement", {k: round(v, 3) for k, v in rec["mean_within_half_agreement"].items()}, "convergent>=90", rec["convergent_ge2_levels"]["ge90"], flush=True)
    (outdir / "token_stability_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
