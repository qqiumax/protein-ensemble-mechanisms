#!/usr/bin/env python3
"""Systematic raw geometric H-bond / polar-contact / packing-contact profiles for all residues.

Tier 0 exploratory raw-coordinate audit on identical P100 frames (1..100 ns, nearest saved
frame) of ATLAS v2 raw trajectories R1-R3 for 3dau_A (DHFR), 7rsa_A (RNase A), 2pu9_A.
All metrics are geometric proxies from heavy atoms only: no hydrogens, no angle-dependent
hydrogen-bond criterion, no protonation assignment. They can include non-H-bond polar
proximity. Values are per-residue means over the three replicas.

Definitions
-----------
BB (backbone N-H...O=C proxy), all protein residues:
  donor atoms = backbone N of non-PRO residues; acceptor atoms = backbone O.
  proxy contact if distance(N_i, O_j) <= 0.35 nm and sequence separation |i-j| >= 2.
  bb_donor_degree_mean   mean number of acceptors j contacted by residue i's N
  bb_acceptor_degree_mean mean number of donor N j contacting residue i's O
  bb_degree_total_mean   sum of the two (each proxy bond counted at both residues)
  bb_donor_occ_any / bb_acceptor_occ_any = fraction of frames with >=1 such contact
SCPOL (side-chain polar proximity proxy), residues carrying side-chain N/O atoms:
  query atoms = side-chain N/O atoms (name not N, O, OXT); partner atoms = any protein
  N/O atom (backbone or side chain) of a different residue; contact <=0.35 nm.
  sc_polar_partner_count_mean = mean number of distinct partner residues per frame
  sc_polar_any_occ = fraction frames with >=1 partner
  sc_polar_partner_max_occ = maximum per-partner contact occupancy over frames
  sc_polar_persistent_partners_ge50 = number of distinct partners with occupancy >=0.5
  (direction/angle/protonation ignored; an upper-bound-like polar-contact proxy)
PACK (side-chain heavy-atom packing), residues carrying side-chain heavy atoms:
  md.compute_contacts(contacts='all', scheme='sidechain-heavy', periodic=False);
  residue pairs with |i-j|>=3 (mdtraj 'all' default); contact distance <=0.45 nm.
  sc_pack_partner_count_mean, sc_pack_any_occ, sc_pack_partner_max_occ,
  sc_pack_persistent_partners_ge50 analogous.
Gly has no side-chain heavy atoms -> PACK/SCPOL metrics NaN.

Outputs (canonical):
  05-analysis/results/slae_panel/hbond_contact_group_profiles.csv
  05-analysis/results/slae_panel/hbond_contact_group_profiles.provenance.json
"""
from __future__ import annotations
import json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "04-data" / "raw" / "atlas" / "extracted"
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]
REPS = (1, 2, 3)
BB_CUT = 0.35   # nm
POL_CUT = 0.35  # nm
PACK_CUT = 0.45 # nm
QC_LABELS = {"ILE14:N->THR123:O": (14, "N", 123, "O"), "ARG158:N->GLN108:O": (158, "N", 108, "O"), "GLY121:N->VAL119:O": (121, "N", 119, "O")}


def process_rep(prot, r):
    pdb = RAW / prot / f"{prot}.pdb"
    xtc = RAW / prot / f"{prot}_prod_R{r}_fit.xtc"
    traj = md.load_xtc(str(xtc), top=str(pdb))
    t = np.round(traj.time.astype(float), 6)
    idx = np.array([int(np.argmin(np.abs(t - tt))) for tt in np.arange(1000.0, 100001.0, 1000.0)])
    if len(set(idx.tolist())) != 100:
        raise RuntimeError("P100 frames not unique")
    sub = traj[idx]
    del traj
    F = sub.n_frames
    residues = list(sub.topology.residues)
    L = len(residues)
    assert L == sub.n_residues
    resnames = np.array([res.name for res in residues])

    # atom metadata
    atoms = list(sub.topology.atoms)
    elem = np.array([a.element.symbol for a in atoms])
    names = np.array([a.name for a in atoms])
    resid = np.array([a.residue.index for a in atoms])
    is_protein = np.array([a.residue.is_protein for a in atoms])

    # ---------- backbone N -> O proxy ----------
    N_idx = [a.index for a in atoms if a.residue.is_protein and a.name == "N" and a.residue.name != "PRO"]
    N_res = np.array([atoms[i].residue.index for i in N_idx])
    O_idx = [a.index for a in atoms if a.residue.is_protein and a.name == "O"]
    O_res = np.array([atoms[i].residue.index for i in O_idx])
    ncoords = sub.xyz[:, N_idx, :].astype(np.float64)
    ocoords = sub.xyz[:, O_idx, :].astype(np.float64)
    # distances F x nN x nO
    D = np.linalg.norm(ncoords[:, :, None, :] - ocoords[:, None, :, :], axis=3)
    valid = np.abs(N_res[:, None] - O_res[None, :]) >= 2
    contact = (D <= BB_CUT) & valid[None, :, :]
    donor_deg_frames = np.zeros((F, L), float)
    for k, ri in enumerate(N_res):
        donor_deg_frames[:, ri] = contact[:, k, :].sum(axis=1)
    acceptor_deg_frames = contact.sum(axis=1).astype(float)  # F x L (O_res order == residue index)
    assert list(O_res) == list(range(L))
    pair_occ_bb = contact.mean(axis=0)  # nN x L
    # QC selected pairs
    qc = {}
    for label, (rd, nd, ra, oa) in QC_LABELS.items():
        kd = [k for k, i in enumerate(N_idx) if atoms[i].residue.resSeq == rd and atoms[i].name == nd]
        ka = [k for k, i in enumerate(O_idx) if atoms[i].residue.resSeq == ra and atoms[i].name == oa]
        qc[label] = float(pair_occ_bb[kd[0], O_res[ka[0]]]) if kd and ka else None

    # ---------- side-chain polar proximity ----------
    sc_polar_idx = [a.index for a in atoms if a.residue.is_protein and a.element.symbol in ("N", "O") and a.name not in ("N", "O", "OXT")]
    sc_polar_res = np.array([atoms[i].residue.index for i in sc_polar_idx])
    scpolar_res_set = sorted(set(sc_polar_res.tolist()))
    partner_idx = [a.index for a in atoms if a.residue.is_protein and a.element.symbol in ("N", "O")]
    partner_res = np.array([atoms[i].residue.index for i in partner_idx])
    partner_xyz = sub.xyz[:, partner_idx, :].astype(np.float64)  # F x nPartner x 3
    sc_query_xyz = sub.xyz[:, sc_polar_idx, :].astype(np.float64)  # F x nSc x 3
    sc_polar_counts = np.zeros((F, L), float)
    sc_polar_occ_pair = np.zeros((L, L), float)
    for ri in scpolar_res_set:
        qmask = sc_polar_res == ri
        q = sc_query_xyz[:, qmask, :]  # F x nq x 3
        dall = np.linalg.norm(q[:, :, None, :] - partner_xyz[:, None, :, :], axis=3)  # F x nq x nP
        b = (dall <= POL_CUT).any(axis=1)  # F x nP
        for f in range(F):
            pr = np.unique(partner_res[b[f]])
            pr = pr[pr != ri]
            if len(pr):
                sc_polar_counts[f, ri] = len(pr)
                sc_polar_occ_pair[ri, pr] += 1.0
    sc_polar_occ_pair /= F

    # ---------- side-chain heavy-atom packing contacts ----------
    # mdtraj returns (distances [nframes, npairs], contact_pairs [npairs, 2])
    dist, pairs = md.compute_contacts(sub, contacts="all", scheme="sidechain-heavy", ignore_nonprotein=True, periodic=False)
    dist = np.asarray(dist)
    assert dist.shape[0] == F and dist.shape[1] == pairs.shape[0]
    cmask = dist <= PACK_CUT  # F x npairs
    n_pairs = pairs.shape[0]
    pack_counts = np.zeros((F, L), float)
    np.add.at(pack_counts.T, pairs[:, 0], cmask.T.astype(float))
    np.add.at(pack_counts.T, pairs[:, 1], cmask.T.astype(float))
    pair_occ_pack = cmask.mean(axis=0)
    pack_max_occ = np.zeros(L, float)
    pack_persistent = np.zeros(L, float)
    for k in range(n_pairs):
        i, j = pairs[k]
        o = pair_occ_pack[k]
        if o > pack_max_occ[i]: pack_max_occ[i] = o
        if o > pack_max_occ[j]: pack_max_occ[j] = o
        if o >= 0.5:
            pack_persistent[i] += 1; pack_persistent[j] += 1
    # side-chain heavy atom availability
    sc_heavy_res = set(a.residue.index for a in atoms if a.residue.is_protein and a.element.symbol != "H" and a.name not in ("N", "CA", "C", "O", "OXT"))
    print(f"{prot} R{r}: frames{F} L{L} Ndonors{len(N_idx)} O{len(O_idx)} scpolar_res{len(scpolar_res_set)} scpolar_atoms{len(sc_polar_idx)} pairs{n_pairs} ({time.time():.0f})", flush=True)
    df = pd.DataFrame({"chain": prot, "residue_index": np.arange(L), "resid": np.array([res.resSeq for res in residues]), "resname": resnames,
        "bb_donor_degree_mean": donor_deg_frames.mean(0), "bb_acceptor_degree_mean": acceptor_deg_frames.mean(0), "bb_degree_total_mean": donor_deg_frames.mean(0) + acceptor_deg_frames.mean(0), "bb_donor_occ_any": (donor_deg_frames > 0).mean(0), "bb_acceptor_occ_any": (acceptor_deg_frames > 0).mean(0),
        "sc_polar_partner_count_mean": sc_polar_counts.mean(0), "sc_polar_any_occ": (sc_polar_counts > 0).mean(0), "sc_polar_partner_max_occ": sc_polar_occ_pair.max(axis=1), "sc_polar_persistent_partners_ge50": (sc_polar_occ_pair >= 0.5).sum(axis=1).astype(float),
        "sc_pack_partner_count_mean": pack_counts.mean(0), "sc_pack_any_occ": (pack_counts > 0).mean(0), "sc_pack_partner_max_occ": pack_max_occ, "sc_pack_persistent_partners_ge50": pack_persistent})
    # mask unavailable metrics
    has_pol = np.array([i in scpolar_res_set for i in range(L)])
    has_heavy = np.array([i in sc_heavy_res for i in range(L)])
    polcols = ["sc_polar_partner_count_mean", "sc_polar_any_occ", "sc_polar_partner_max_occ", "sc_polar_persistent_partners_ge50"]
    packcols = ["sc_pack_partner_count_mean", "sc_pack_any_occ", "sc_pack_partner_max_occ", "sc_pack_persistent_partners_ge50"]
    for c in polcols: df.loc[~has_pol, c] = np.nan
    for c in packcols: df.loc[~has_heavy, c] = np.nan
    return df, qc


def main():
    t0 = time.time()
    all_dfs = []; qc_all = {}
    for prot in PROTS:
        reps = []; qcs = []
        for r in REPS:
            df, qc = process_rep(prot, r); reps.append(df); qcs.append(qc)
        base = reps[0][["chain", "residue_index", "resid", "resname"]].copy()
        valcols = [c for c in reps[0].columns if c not in ("chain", "residue_index", "resid", "resname")]
        for c in valcols:
            arr = np.stack([d[c].to_numpy(float) for d in reps], axis=0)
            base[c] = np.nanmean(arr, axis=0)
        all_dfs.append(base)
        qc_all[prot] = {}
        if prot == "3dau_A":  # labels are DHFR-specific
            for label in QC_LABELS:
                vals = [q[label] for q in qcs if q[label] is not None]
                if vals:
                    qc_all[prot][label] = float(np.mean(vals))
    raw = pd.concat(all_dfs, ignore_index=True)
    raw.to_csv(OUT / "hbond_contact_group_profiles.csv", index=False)
    prov = {"script": "05-analysis/scripts/audit_hbond_contact_profiles.py", "ran_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "mdtraj_version": md.__version__, "numpy_version": np.__version__, "frames": "P100 per replica at nearest saved times 1..100 ns", "cutoffs_nm": {"backbone_N_O": BB_CUT, "sidechain_polar_N_O_proximity": POL_CUT, "sidechain_heavy_packing": PACK_CUT}, "definitions": "see module docstring; heavy-atom geometric proxies only, angle/protonation/direction not modelled", "qc_backbone_pair_occupancy_P100_mean_R1_R3": qc_all, "reference_all_saved_frame_distance_proxy_occupancy_from_dhfr_top_hbond_distance_lifetimes_all_reps_csv": {"ILE14:N->THR123:O": 0.9677, "ARG158:N->GLN108:O": 0.9414, "GLY121:N->VAL119:O": 0.3924}, "n_rows": int(len(raw)), "wall_seconds": round(time.time() - t0, 1)}
    (OUT / "hbond_contact_group_profiles.provenance.json").write_text(json.dumps(prov, indent=1), encoding="utf-8")
    print("wrote", len(raw), "rows wall", round(time.time() - t0, 1))
    print(json.dumps(qc_all, indent=1))


if __name__ == "__main__":
    main()
