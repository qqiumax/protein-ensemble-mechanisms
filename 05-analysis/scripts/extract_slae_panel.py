#!/usr/bin/env python3
"""Extract SLAE base-checkpoint residue embeddings on the P100 grid for one chain/replica.

Run with archived sibling's SLAE venv:
  ARCHIVE/microenv-precursor-transitions/tools/venv_slae/Scripts/python.exe extract_slae_panel.py --chain 3dau_A --replica 1

Adapted from the sibling project's verified 03_extract_slae.py encoder wrapper,
with paths pointing to this project's local ATLAS extraction and P100 frames.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import torch
import MDAnalysis as mda
from torch_geometric.data import Data, Batch

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent
SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "microenv-precursor-transitions"
sys.path.insert(0, str(SIB / "tools" / "SLAE"))
from SLAE.inference import load_autoencoder, encode
from SLAE.features.graph_featurizer import ProteinGraphFeaturizer
from SLAE.util.constants import PROTEIN_ATOMS_INDEX, RES_TYPE_MAP, FILL

OUT = ROOT / "05-analysis" / "results" / "slae_panel"
OUT.mkdir(parents=True, exist_ok=True)


class Encoder:
    def __init__(self, chain: str, rep: int, frames: list[int], checkpoint: str):
        base = ROOT / "04-data" / "raw" / "atlas" / "extracted" / chain
        self.pdb, self.xtc = base / f"{chain}.pdb", base / f"{chain}_prod_R{rep}_fit.xtc"
        self.u = mda.Universe(str(self.pdb), str(self.xtc))
        self.resids = np.array([int(r.resid) for r in self.u.residues], dtype=int)
        self.resnames = np.array([str(r.resname).strip() for r in self.u.residues])
        self.kidx = {(r.segid, int(r.resid)): i for i, r in enumerate(self.u.residues)}
        self.rtype = np.array([RES_TYPE_MAP.get(str(r.resname).upper(), -1) for r in self.u.residues], dtype=np.int64)
        assert (self.rtype >= 0).all()
        self.rids = self.resids.copy()
        self.chains = np.array([r.segid for r in self.u.residues], dtype=object)
        self.res_atoms = [[] for _ in self.resids]
        for r in self.u.residues:
            i = self.kidx[(r.segid, int(r.resid))]
            for a in r.atoms:
                nm = str(a.name).strip().upper()
                nm = {"OT1": "O", "OT2": "OXT"}.get(nm, nm)
                if nm in PROTEIN_ATOMS_INDEX:
                    self.res_atoms[i].append((PROTEIN_ATOMS_INDEX[nm], a.index))
        self.frames = frames
        self.dev = "cuda" if torch.cuda.is_available() else "cpu"
        ckpt = SIB / "tools" / "SLAE" / "checkpoints_raw" / checkpoint
        self.enc, _ = load_autoencoder(str(ckpt), device=self.dev)
        self.feat = ProteinGraphFeaturizer(radius=8.0, use_atom37=True).to(self.dev)
        self.enc.eval()

    @torch.no_grad()
    def run(self):
        embs, times, secs, peaks = [], [], [], []
        for k, fi in enumerate(self.frames):
            self.u.trajectory[int(fi)]
            pos = self.u.atoms.positions
            coords = np.full((len(self.resids), 37, 3), FILL, dtype=np.float32)
            for i, al in enumerate(self.res_atoms):
                for slot, ai in al:
                    coords[i, slot] = pos[ai]
            d = Data(coords=torch.from_numpy(coords), residue_type=torch.from_numpy(self.rtype),
                     chains=self.chains, residue_id=torch.from_numpy(self.rids))
            d.x = torch.zeros(len(self.resids))
            batch = Batch.from_data_list([d]).to(self.dev)
            batch = self.feat(batch)
            if self.dev == "cuda":
                torch.cuda.synchronize(); torch.cuda.reset_peak_memory_stats()
            t = time.time()
            out = encode(self.enc, batch)
            if self.dev == "cuda":
                torch.cuda.synchronize()
            dt = time.time() - t
            e = out["residue_embedding"].detach().cpu().numpy().astype(np.float32)
            assert e.shape == (len(self.resids), 128) and np.isfinite(e).all()
            embs.append(e); times.append(float(self.u.trajectory.time)); secs.append(dt)
            peaks.append(float(torch.cuda.max_memory_allocated() / 1e9) if self.dev == "cuda" else 0.0)
            if (k + 1) % 10 == 0 or k + 1 == len(self.frames):
                print(f"{k+1}/{len(self.frames)} frames; {dt:.3f}s/frame; peak {peaks[-1]:.2f}GB", flush=True)
        return np.stack(embs), times, secs, peaks


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--replica", type=int, required=True, choices=[1, 2, 3])
    ap.add_argument("--checkpoint", default="autoencoder.ckpt")
    ap.add_argument("--every-ns", type=int, default=1)
    args = ap.parse_args()
    out = OUT / f"{args.chain}_R{args.replica}__P100__{Path(args.checkpoint).stem}.npz"
    if out.exists():
        print("exists, skipping", out); return 0
    # ATLAS XTC has 10001 frames at 10 ps spacing; 1,2,...,100 ns -> frame indices 100,200,...,10000.
    frames = [100 * i for i in range(1, 101)] if args.every_ns == 1 else [int(i * 1000 / 10 * args.every_ns) for i in range(1, 100 // args.every_ns + 1)]
    t0 = time.time()
    enc = Encoder(args.chain, args.replica, frames, args.checkpoint)
    E, times, secs, peaks = enc.run()
    np.savez_compressed(out, embeddings=E, frame_indices=np.array(frames, dtype=np.int32), times_ps=np.array(times),
                        resids=enc.resids, resnames=enc.resnames, encode_seconds=np.array(secs), peak_allocated_GB=np.array(peaks))
    prov = {"chain": args.chain, "replica": args.replica, "checkpoint": args.checkpoint, "frames": len(frames), "shape": list(E.shape),
            "device": enc.dev, "gpu": torch.cuda.get_device_name(0) if enc.dev == "cuda" else None, "torch": torch.__version__,
            "median_encode_s": float(np.median(secs)), "max_peak_allocated_GB": float(np.max(peaks)), "elapsed_s": time.time() - t0, "npz": str(out)}
    out.with_suffix(".provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(json.dumps(prov), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
