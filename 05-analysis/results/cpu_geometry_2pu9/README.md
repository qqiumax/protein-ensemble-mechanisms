# CPU-only raw-geometry audit of the 2pu9_A active-site latent cluster

Date: 2027-01-01. CPU/mdtraj only on original full ATLAS `2pu9_A` R1–R3 (10,001 frames each); no GPU/model calls and no new simulation. Script: `05-analysis/scripts/cpu_2pu9_active_site_geometry.py`.

## 1. Raw backbone dihedral variance does not explain the latent residual

Across 110 residues (complete cases; terminal φ/ψ missing):

- raw φ circular variance vs latent `resid_z`: Spearman −0.208; vs `BW_z`: −0.043.
- raw ψ circular variance vs latent `resid_z`: −0.281; vs `BW_z`: −0.260.
- raw φ+ψ circular-variance sum vs latent `resid_z`: **−0.309**; vs `BW_z`: **−0.210**. Both are negative, not positive redundancy.
- Raw dihedral variance vs raw Cα RMSF: only ≈+0.233.

The latent-top residues are generally not raw mainchain-dihedral-variance top residues: Thr3 (latent residual z≈+2.75) is at only ≈2.8th raw φψ percentile; Glu77 (latent z≈+3.78) ≈68.5th; Cys78 ≈65.7th; His79 ≈44.4th; Cys80 ≈15.7th; Ser108 ≈46.3rd. Glu77–Met81 raw dihedral variance is ordinary. Thus the continuous latent cluster is **not a restatement of local raw φ/ψ flexibility**. That makes the signal less trivial, but does not establish what higher-order geometry it captures or that it is biologically functional.

## 2. The ATLAS protein-only 2pu9_A trajectories do not contain an oxidized Cys50–Cys80 disulfide

UniProt Q55389 annotates Cys50–Cys80 as the redox-active disulfide after the 8-residue N-terminal numbering offset. In the actual ATLAS trajectories, however, all cysteines are free CYS (no CYX), no Fe–S cofactor is present in the protein-only archive, and Sγ–Sγ distances show:

| Pair | R1 median (range) Å | R2 median (range) Å | R3 median (range) Å | fraction <3.0 Å |
|---|---|---|---|---:|
| Cys50–Cys80 (annotated redox disulfide) | 4.23 (3.23–8.89) | 4.96 (3.22–8.45) | 4.14 (3.18–6.65) | 0.0 in all replicas |
| Cys48–Cys78 | 7.66 | 9.00 | 4.49 | 0 |
| Cys67–Cys78 | 9.25 | 11.04 | 5.63 | 0 |
| Cys69–Cys78 | 7.71 | 8.61 | 3.97 | 0 |
| Cys78–Cys80 | 6.88 | 7.18 | 3.88 | 0 |

Sγ–Sγ <2.5 Å is zero for every tested pair in every replica. Hence these trajectories sample **reduced/free-thiol, cofactor-free geometries**, not the oxidized disulfide or holo-[4Fe–4S] enzyme. The high latent residual at Cys78/His79/Cys80/Glu77 cannot be called “redox-active disulfide dynamics” in this dataset.

Cys78 and neighboring Cys80 geometry is also strongly replica-specific: in R3 they lie close to Cys48/Cys67/Cys69/Cys80 (medians 3.9–5.6 Å), whereas in R1/R2 Cys78 is much farther from Cys67/Cys78–Cys80 (Cys67–Cys78 ≈9.3/11.0 Å; Cys78–Cys80 ≈6.9/7.2 Å). This is consistent with collapse/rearrangement of the cluster around the missing Fe–S cofactor in at least R3. It provides a concrete **cofactor-free simulation artifact** alternative for the 2pu9 active-site latent hotspot. The UniProt annotation convergence remains an interesting hypothesis, but the raw-geometry audit substantially weakens any native redox-mechanism wording.

## Evidence consequence

- Supports only: continuous latent residual is not explained by raw local φ/ψ variance (descriptive, single protein).
- Does not support: native disulfide switching, holoenzyme Fe–S dynamics, catalytic mechanism.
- `2pu9_A` functional clue is downgraded to **Tier 0 post-hoc annotation overlap with a likely cofactor-free/relaxed cluster artifact alternative**. Holo/oxidized-state simulations or experiments would be required.
