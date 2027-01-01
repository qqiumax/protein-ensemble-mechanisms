#!/usr/bin/env python3
"""Extract a 100-frame, 1-ns-spaced N/CA/C backbone ensemble from ATLAS R1-R3.

Usage:
  python extract_atlas_backbone.py --chain 3dau_A --extracted <dir> --out <dir>

Reads only raw ATLAS files; writes per-replica float32 (100,L,3,3) Angstrom
arrays and a QC/provenance JSON. t=0 is excluded; frames t=1..100 ns are used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import mdtraj as md
import numpy as np

TIMES_PS = np.arange(1000.0, 100001.0, 1000.0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--extracted", required=True, help="directory containing <chain>/<chain>.pdb and R*_fit.xtc")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    chain = args.chain
    raw = Path(args.extracted) / chain
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pdb = raw / f"{chain}.pdb"
    qc = {"chain": chain, "pdb": str(pdb), "times_ps": [float(x) for x in TIMES_PS], "replicas": {}}
    for rep in (1, 2, 3):
        xtc = raw / f"{chain}_prod_R{rep}_fit.xtc"
        traj = md.load_xtc(str(xtc), top=str(pdb))
        times = np.round(traj.time.astype(float), 6)
        idx = np.array([int(np.argmin(np.abs(times - t))) for t in TIMES_PS])
        if not np.allclose(times[idx], TIMES_PS):
            raise RuntimeError(f"{chain} R{rep}: requested 1-ns frames missing; got {times[idx][:5]} ...")
        sub = traj[idx]
        ids = {}
        for name in ("N", "CA", "C"):
            ids[name] = np.asarray([a.index for a in sub.topology.atoms if a.name == name and a.residue.is_protein], dtype=int)
            if len(ids[name]) != sub.n_residues:
                raise RuntimeError(f"{chain} R{rep}: incomplete {name} atoms ({len(ids[name])}/{sub.n_residues})")
        xyz = sub.xyz * 10.0
        coords = np.stack([xyz[:, ids["N"]], xyz[:, ids["CA"]], xyz[:, ids["C"]]], axis=2).astype(np.float32)
        if coords.shape != (100, sub.n_residues, 3, 3) or not np.isfinite(coords).all():
            raise RuntimeError(f"{chain} R{rep}: bad coords shape/finite {coords.shape}")
        outfile = out / f"{chain}_R{rep}_100ns_p100_bb.npy"
        np.save(outfile, coords)
        resnames = np.array([r.name for r in sub.topology.residues])
        resids = np.array([int(r.resSeq) for r in sub.topology.residues], dtype=int)
        np.save(out / f"{chain}_R{rep}_resnames.npy", resnames)
        np.save(out / f"{chain}_R{rep}_resids.npy", resids)
        np.save(out / f"{chain}_R{rep}_times_ps.npy", times[idx])
        h = hashlib.sha256(coords.tobytes()).hexdigest()
        qc["replicas"][f"R{rep}"] = {
            "xtc": str(xtc), "xtc_bytes": xtc.stat().st_size, "n_frames_raw": int(traj.n_frames),
            "n_residues": int(sub.n_residues), "n_atoms_per_frame": int(sub.n_atoms),
            "selected_raw_indices": [int(x) for x in idx], "coords_shape": list(coords.shape),
            "coords_sha256": h, "resnames_first_last": [str(resnames[0]), str(resnames[-1])],
        }
        print(chain, f"R{rep}", coords.shape, "sha256", h[:16], flush=True)
    (out / f"{chain}_extraction_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
