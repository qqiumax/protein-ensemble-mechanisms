#!/usr/bin/env python3
"""Secondary homolog-generalization analysis of mdCATH T4 DHFR (1juvA00, 320 K).

This is NOT the frozen E. coli DHFR confirmation. It asks whether continuous
ENSEMBITS latent replica divergence exists in an independently simulated DHFR
homolog under a different force field, and where its largest values lie.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import h5py
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "microenv-precursor-transitions"
REPO = SIB / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model

H5 = ROOT / "04-data/external/mdCATH/mdcath_dataset_1juvA00.h5"
OUT = HERE / "t4_homolog_320K"
OUT.mkdir(exist_ok=True)
ECOLI = "MISLIAALAVDRVIGMENAMPWNLPADLAWFKRNTLNKPVIMGRHTWESIGRPLPGRKNIILSSQPGTDDRVTWVKSVDEAIAACGDVPEIMVIGGGRVYEQFLPKAQKLYLTHIDAEVEGDTHFPDYEPDDWESVFSEFHDADAQNSHSYCFEILERR"


def main():
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    model = ens.model; model.eval()
    with h5py.File(H5, "r") as f:
        g = f["1juvA00"]; temp = g["320"]
        lines = g["pdb"][()].decode().splitlines()
        names = [l[12:16].strip() for l in lines if l.startswith("ATOM")][:3074]
        assert len(names) == 3074
        idxN = np.array([i for i, n in enumerate(names) if n == "N"])
        idxCA = np.array([i for i, n in enumerate(names) if n == "CA"])
        idxC = np.array([i for i, n in enumerate(names) if n == "C"])
        print("atom indices", len(idxN), len(idxCA), len(idxC), flush=True)
        coordsets = []
        frame_counts = []
        for rep in range(5):
            xyz = temp[str(rep)]["coords"][()]  # F,3074,3
            frames = len(xyz); frame_counts.append(frames)
            take = np.linspace(0, frames - 1, 100).round().astype(int)
            coords = np.stack([xyz[take][:, idxN], xyz[take][:, idxCA], xyz[take][:, idxC]], axis=2).astype(np.float32)
            coordsets.append(coords)
        resnames = [x.decode() if isinstance(x, bytes) else str(x) for x in g["resname"][()][idxCA]]
    L = len(resnames)
    m1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HSD":"H","HSE":"H","HSP":"H","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
    t4seq = "".join(m1[x] for x in resnames)
    print("T4 seq length", len(t4seq), "frames", frame_counts, "first", t4seq[:60], flush=True)
    K = 20
    Hs = []
    rmsfs = []
    for rep, coords in enumerate(coordsets):
        ca = coords[:, :, 1, :].astype(float)
        rmsfs.append(np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0)))
        with torch.no_grad():
            desc = _descriptor(torch.from_numpy(np.ascontiguousarray(coords)), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
            mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device); sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
            desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
            rng = np.random.default_rng(20271000 + 17 * rep)
            zh = []
            for s in range(K):
                perm = rng.permutation(100)
                z0 = model.encoder(desc[:, perm[:50], :].contiguous()).float().cpu().numpy()
                z1 = model.encoder(desc[:, perm[50:], :].contiguous()).float().cpu().numpy()
                zh.append(np.stack([z0, z1], axis=1))
            Hs.append(np.stack(zh, axis=0))  # K,L,2,128
        print("rep", rep, "encoded", flush=True)
    H = np.stack(Hs)  # 5,K,L,2,128
    W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
    # pool 2K=40 half-latents per replica; all pairwise cross-replica distances
    S = H.transpose(0, 1, 3, 2, 4).reshape(5, 40, L, 128)
    B = np.zeros(L); npair = 0
    for a in range(5):
        for b in range(a + 1, 5):
            diff = S[a][:, None, :, :] - S[b][None, :, :, :]
            B += np.linalg.norm(diff, axis=-1).mean(axis=(0, 1)); npair += 1
    B /= npair
    BW = B / W
    rmsf = np.mean(rmsfs, axis=0)
    df = pd.DataFrame({"t4_resid": np.arange(1, L + 1), "resname": resnames, "BW_z": BW, "W_z": W, "CA_RMSF_A": rmsf})
    # exploratory local conventional adjustment: log BW_z ~ log RMSF
    X = np.column_stack([np.ones(L), np.log(rmsf)]); y = np.log(BW); beta = np.linalg.lstsq(X, y, rcond=None)[0]; fit = X @ beta; res = y - fit
    df["log_BW_resid_z"] = (res - res.mean()) / res.std(ddof=1); df["windowless_R2"] = 1 - ((y - fit) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    df.to_csv(OUT / "t4_1juvA00_320K_latent_metrics.csv", index=False)
    # Align E. coli DHFR to T4 DHFR and map frozen regions to aligned T4 positions.
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner(); al.mode = "global"; al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1
    A = al.align(ECOLI, t4seq)[0]; idx = A.indices
    emap = {}
    for ei, ti in zip(idx[0], idx[1]):
        if ei >= 0 and ti >= 0: emap[int(ei) + 1] = int(ti) + 1
    regions = {"Met20_end_22_26": (22, 26), "FG_core_119_123": (119, 123), "Cterm_142_150": (142, 150)}
    mask = (idx[0] >= 0) & (idx[1] >= 0)
    ident = 100.0 * np.mean([ECOLI[int(a)] == t4seq[int(b)] for a, b in zip(idx[0][mask], idx[1][mask])])
    rec = {"note": "Secondary homolog analysis only; not confirmation of frozen E. coli DHFR prediction.", "t4_frames_per_replica": frame_counts, "n_residues": L, "BW_z_median": float(np.median(BW)), "W_z_median": float(np.median(W)), "rho_BWz_CA_RMSF": float(spearmanr(BW, rmsf).statistic), "log_BW_on_logRMSF_R2": float(df.windowless_R2.iloc[0]), "top15_BWz": df.nlargest(15, "BW_z")[["t4_resid", "resname", "BW_z", "CA_RMSF_A"]].to_dict("records"), "Ecoli_to_T4_identity_pct": float(ident), "mapped_regions": {}}
    for name, (a, b) in regions.items():
        pos = [emap.get(p) for p in range(a, b + 1)]; valid = [p for p in pos if p is not None]
        sub = df[df.t4_resid.isin(valid)]
        rec["mapped_regions"][name] = {"ecoli_positions": list(range(a, b + 1)), "t4_positions": pos, "mean_BW_z": float(sub.BW_z.mean()) if len(sub) else None, "mean_log_BW_resid_z": float(sub.log_BW_resid_z.mean()) if len(sub) else None, "t4_resnames": list(sub.resname)}
    (OUT / "t4_summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
