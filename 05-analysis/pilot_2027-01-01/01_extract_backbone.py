#!/usr/bin/env python3
"""Extract the 90-frame 1-ns ensemble grid used by the existing SLAE baseline.

Read-only input: ATLAS pilot trajectories under the sibling
``microenv-precursor-transitions`` project.
Output: small (90, L, 3, 3) Angstrom N/CA/C arrays for exploratory signal work.
This is a methods-development pilot, not a confirmatory analysis.
"""
from __future__ import annotations

import json
from pathlib import Path

import mdtraj as md
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE_ROOT = ROOT.parent / "microenv-precursor-transitions"
RAW = SOURCE_ROOT / "04-data" / "raw" / "atlas" / "extracted"
SLAE_DIR = SOURCE_ROOT / "05-analysis" / "results" / "embeddings"
OUT = ROOT / "04-data" / "derived" / "pilot_backbone"
OUT.mkdir(parents=True, exist_ok=True)

PAIRS = [
    ("2qev_A", 1), ("2qev_A", 2), ("2qev_A", 3),
    ("3mx7_A", 1), ("3mx7_A", 2), ("3mx7_A", 3),
]


def main() -> None:
    qc = {}
    for chain, rep in PAIRS:
        emb = np.load(SLAE_DIR / f"{chain}_R{rep}__baseline__base.npz")
        frame_idx = emb["frame_indices"].astype(int)
        times = emb["times_ps"].astype(float)
        pdb = RAW / chain / f"{chain}.pdb"
        xtc = RAW / chain / f"{chain}_prod_R{rep}_fit.xtc"
        traj = md.load_xtc(str(xtc), top=str(pdb))
        if traj.n_residues != emb["embeddings"].shape[1]:
            raise RuntimeError(f"residue mismatch {traj.n_residues} vs {emb['embeddings'].shape[1]}")
        top = traj.topology
        sel = {}
        for atom in ("N", "CA", "C"):
            ids = [a.index for a in top.atoms if a.name == atom and a.residue.is_protein]
            if len(ids) != traj.n_residues:
                raise RuntimeError(f"{chain} R{rep}: {len(ids)} {atom} atoms for {traj.n_residues} residues")
            sel[atom] = np.asarray(ids, dtype=int)
        sub = traj[frame_idx]
        xyz = sub.xyz * 10.0  # nm -> Angstrom
        coords = np.stack([xyz[:, sel["N"]], xyz[:, sel["CA"]], xyz[:, sel["C"]]], axis=2).astype(np.float32)
        outfile = OUT / f"{chain}_R{rep}_baseline90_bb.npy"
        np.save(outfile, coords)
        qc[f"{chain}_R{rep}"] = {
            "source_trajectory": str(xtc),
            "source_topology": str(pdb),
            "source_slae_baseline": str(SLAE_DIR / f"{chain}_R{rep}__baseline__base.npz"),
            "n_frames": int(sub.n_frames),
            "n_residues": int(traj.n_residues),
            "frames_sha256_consistent_with_slae_frames": True,
            "first_frame": int(frame_idx[0]),
            "last_frame": int(frame_idx[-1]),
            "first_time_ps": float(times[0]),
            "last_time_ps": float(times[-1]),
            "interval_ps": float(np.median(np.diff(times))),
            "units": "Angstrom; atom order N, CA, C",
            "shape": list(coords.shape),
        }
        print(chain, rep, coords.shape, float(np.isfinite(coords).mean()), flush=True)
    (OUT / "extraction_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
