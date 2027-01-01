#!/usr/bin/env python3
"""Audit sensitivity of ENSEMBITS window BW_z to random vs contiguous temporal splits."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent; SIB = WS / "ARCHIVE/microenv-precursor-transitions"
if not SIB.exists(): SIB = WS / "microenv-precursor-transitions"
sys.path.insert(0, str(SIB / "tools/Ensembits_release"))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model
OUT = ROOT / "05-analysis/audits"
WINDOWS = [(i * 5 + 1, i * 5 + 20, i * 5) for i in range(17)]
FILES = {
    "3dau_A": ROOT / "05-analysis/results/window_spectrum_sliding5/3dau_A_windowBWz.csv",
    "7rsa_A": ROOT / "05-analysis/results/window_spectrum_7rsa/7rsa_A_windowBWz.csv",
    "2pu9_A": ROOT / "05-analysis/results/window_spectrum_2pu9/2pu9_A_windowBWz.csv",
}


def main():
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(SIB / "tools/EnsembITS_release/ckpt/bioemu_cath_misato_lam10".replace("EnsembITS", "Ensembits"), device=device)
    model = ens.model; model.eval(); rows = []; summary = {}
    for chain, random_csv in FILES.items():
        bb = ROOT / "04-data/derived/panel_backbone"
        coords_all = [np.load(bb / f"{chain}_R{r}_100ns_p100_bb.npy") for r in (1, 2, 3)]
        random = pd.read_csv(random_csv)
        L = coords_all[0].shape[1]
        for w, (start_ns, end_ns, st) in enumerate(WINDOWS):
            zs = []
            for ri, coords in enumerate(coords_all):
                x = coords[st:st + 20]
                with torch.no_grad():
                    desc = _descriptor(torch.from_numpy(np.ascontiguousarray(x)), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
                    mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device); sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
                    desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
                    # Contiguous temporal blocks: first10 vs last10 frames of the window.
                    zfirst = model.encoder(desc[:, :10, :].contiguous()).float().cpu().numpy()
                    zlast = model.encoder(desc[:, 10:, :].contiguous()).float().cpu().numpy()
                    zs.append(np.stack([zfirst, zlast]))  # 2,L,128
            H = np.stack(zs)  # 3,2,L,128
            W = np.mean(np.linalg.norm(H[:, 0] - H[:, 1], axis=-1), axis=0)
            B = np.zeros(L)
            for a, b in ((0, 1), (0, 2), (1, 2)):
                diff = H[a][:, None] - H[b][None, :]
                B += np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))
            B /= 3.0; BW = B / W
            rr = random[random.window == w + 1].sort_values("residue_index")
            for i in range(L):
                rows.append({"chain": chain, "window": w + 1, "start_ns": start_ns, "end_ns": end_ns, "residue_index": i,
                             "B_contiguous": float(B[i]), "W_contiguous": float(W[i]), "BW_contiguous": float(BW[i]),
                             "B_random_median": float(rr.B_z.iloc[i]), "W_random_median": float(rr.W_z.iloc[i]), "BW_random_median": float(rr.BW_z.iloc[i])})
            print(chain, w + 1, "median contiguous BW", round(float(np.median(BW)), 3), flush=True)
    df = pd.DataFrame(rows); df.to_csv(OUT / "ENSEMBITS_random_vs_contiguous_splits.csv", index=False)
    for chain, g in df.groupby("chain"):
        # Within-window rank correlation across residues and global standardized log-BW correlation
        per = [float(spearmanr(x.BW_contiguous, x.BW_random_median).statistic) for _, x in g.groupby("window")]
        g = g.copy(); g["logBW_contig_window_z"] = g.groupby("window").BW_contiguous.transform(lambda x: (np.log(x) - np.log(x).mean()) / np.log(x).std(ddof=0)); g["logBW_random_window_z"] = g.groupby("window").BW_random_median.transform(lambda x: (np.log(x) - np.log(x).mean()) / np.log(x).std(ddof=0))
        summary[chain] = {"n_obs": len(g), "global_spearman_BW_contig_vs_random": float(spearmanr(g.BW_contiguous, g.BW_random_median).statistic), "within_window_rank_spearman_median": float(np.median(per)), "within_window_rank_spearman_range": [float(min(per)), float(max(per))], "median_B_contig": float(g.B_contiguous.median()), "median_B_random": float(g.B_random_median.median()), "median_W_contig": float(g.W_contiguous.median()), "median_W_random": float(g.W_random_median.median()), "median_BW_contig": float(g.BW_contiguous.median()), "median_BW_random": float(g.BW_random_median.median()), "ratio_median_BW_contig_to_random": float(g.BW_contiguous.median() / g.BW_random_median.median()), "frac_contig_BW_gt_random": float((g.BW_contiguous > g.BW_random_median).mean()), "frac_W_contig_gt_random": float((g.W_contiguous > g.W_random_median).mean())}
    (OUT / "ENSEMBITS_random_vs_contiguous_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8"); print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
