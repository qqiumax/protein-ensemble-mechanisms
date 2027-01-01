#!/usr/bin/env python3
"""Time-window spectrum of continuous ENSEMBITS latent divergence BW_z(r; tau).

Divides the 100 uniformly spaced frames (1..100 ns) into non-overlapping equal
windows and, within each window and replica, encodes K random balanced halves
with the pre-quantization set encoder. B = cross-replica half-latent distance;
W = within-replica paired-half distance; BW_z=B/W. Also stores local CA RMSF
per window. This is exploratory Tier-0 implementation of the H1' state-readout.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent
SIB = WS / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
REPO = SIB / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--bb-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--window-frames", type=int, default=20)
    ap.add_argument("--stride", type=int, default=0, help="frame stride between window starts; 0 = non-overlapping")
    ap.add_argument("--splits", type=int, default=20)
    ap.add_argument("--seed-base", type=int, default=20270600)
    args = ap.parse_args()
    bbdir, outdir = Path(args.bb_dir), Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    model = ens.model
    model.eval()
    coords_all = [np.load(bbdir / f"{args.chain}_R{r}_100ns_p100_bb.npy") for r in (1, 2, 3)]
    L = coords_all[0].shape[1]
    resids = np.load(bbdir / f"{args.chain}_R1_resids.npy") if (bbdir / f"{args.chain}_R1_resids.npy").exists() else np.arange(1, L + 1)
    resnames = np.load(bbdir / f"{args.chain}_R1_resnames.npy") if (bbdir / f"{args.chain}_R1_resnames.npy").exists() else np.array(["UNK"] * L)
    P = args.window_frames
    if P % 2:
        raise SystemExit("window-frames must be even")
    stride = args.stride or P
    starts = list(range(0, 100 - P + 1, stride))
    nwin = len(starts)
    rows = []
    wmeta = []
    t0 = time.time()
    for w, start in enumerate(starts):
        idx = np.arange(start, start + P)
        Hs_all = []
        rmsfs = []
        for ri in range(3):
            coords = coords_all[ri][idx]
            ca = coords[:, :, 1, :].astype(float)
            rmsfs.append(np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0)))
            with torch.no_grad():
                desc = _descriptor(torch.from_numpy(np.ascontiguousarray(coords)), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
                mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
                sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
                desc = ((desc - mu) / sd).transpose(0, 1).contiguous()  # L,P,256
                rng = np.random.default_rng(args.seed_base + 1000 * w + 100 * ri)
                zh = []
                for s in range(args.splits):
                    perm = rng.permutation(P)
                    z0 = model.encoder(desc[:, perm[: P // 2], :].contiguous()).float().cpu().numpy()
                    z1 = model.encoder(desc[:, perm[P // 2 :], :].contiguous()).float().cpu().numpy()
                    zh.append(np.stack([z0, z1], axis=1))  # L,2,128
                Hs_all.append(np.stack(zh, axis=0))  # K,L,2,128
        H = np.stack(Hs_all)  # 3,K,L,2,128
        W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
        Hs = H.transpose(0, 1, 3, 2, 4).reshape(3, 2 * args.splits, L, 128)
        B = np.zeros(L)
        pair_dist = {}
        for a, b in ((0, 1), (0, 2), (1, 2)):
            diff = Hs[a][:, None, :, :] - Hs[b][None, :, :, :]
            d_ab = np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))
            pair_dist[f"B_R{a+1}_R{b+1}"] = d_ab
            B += d_ab
        B /= 3.0
        rmsf = np.mean(rmsfs, axis=0)
        start_ns, end_ns = start + 1, start + P
        for i in range(L):
            rows.append({"chain": args.chain, "window": w + 1, "start_ns": start_ns, "end_ns": end_ns, "window_ns": P,
                         "residue_index": i, "resid": int(resids[i]), "resname": str(resnames[i]),
                         "B_z": B[i], "B_R1_R2": pair_dist["B_R1_R2"][i], "B_R1_R3": pair_dist["B_R1_R3"][i], "B_R2_R3": pair_dist["B_R2_R3"][i],
                         "W_z": W[i], "BW_z": B[i] / W[i] if W[i] > 0 else np.nan, "CA_RMSF_A": rmsf[i]})
        wmeta.append({"window": w + 1, "start_ns": start_ns, "end_ns": end_ns, "median_BW_z": float(np.median(B / W)), "median_RMSF_A": float(np.median(rmsf))})
        print(args.chain, "window", w + 1, f"{start_ns}-{end_ns} ns", "median BW", round(float(np.median(B / W)), 3), "elapsed", round(time.time() - t0, 1), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(outdir / f"{args.chain}_windowBWz.csv", index=False)
    # Window-to-window persistence of residue ranking.
    piv = df.pivot(index="residue_index", columns="window", values="BW_z")
    corr = piv.corr(method="spearman")
    rec = {"chain": args.chain, "window_frames": P, "n_windows": nwin, "windows": wmeta, "window_spearman_matrix": corr.round(4).to_dict()}
    (outdir / f"{args.chain}_windowBWz_summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
