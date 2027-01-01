# First independent DHFR trajectory completed; frozen validator readiness and implementation fixes

Date: 2027-01-02 ~03:23 +08:00 overnight → morning handoff. This note records completion and readiness only; it is **not a confirmation of the frozen DHFR temporal-envelope prediction**.

## 1. Completed run

- Run directory: `05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns`.
- `done.json`: `status="ok"`, seed **20271101**, OpenMM `8.6.1.dev-b399af4`, platform CUDA mixed, temperature 300 K, force field `amber14-all.xml` + `amber14/tip3pfb.xml`, n_atoms23995, n_residues7359, production requested **100000 ps =100 ns**, production wall **43592.7 s (~12.11 h)**, rate **198.2 ns/day**, final potential energy −390069 kJ/mol.
- `production.dcd`: 288,020,276 bytes; verified load **1000 frames**, 23,995 atoms, 7,359 residues (159 protein residues, 2,491 protein atoms); mdtraj time labels read 0–999 due DCD convention, but frame count/path matches producer and frozen validator uses frame indices.
- `state.csv` final production rows reach ~100,000 ps; `final.chk`, `equilibrated.pdb`, `production.dcd`, `done.json` present.
- Queue: next independent seed **20271102** directory created and started (`state.csv` first production row at ~60 ps; done absent). Remaining queued seeds will start sequentially; each ~12 h at observed rate.

## 2. Formal validation status — NOT YET ELIGIBLE

Frozen validator `run_frozen_dhfr_validation.py` refuses partial cohorts and requires completed runs in independent triples; frozen requirements specify new DHFR trajectories, independent velocity seeds and starting structures/conditions, at least two force fields/conditions, ≥6–10 independent replicas per condition grouped into independent 3-replica cohorts for formal sign-flip/Holm. Only one trajectory is complete now. **No BW_z/model residual wave was computed on this single seed, no frozen primary contrast was evaluated, and nothing is claimed as replication or confirmation.** A single trajectory cannot supply the between-replica/within-replica B/W contrast as frozen; pseudo-replica splitting would not be valid confirmation. The earlier note about a separately labeled descriptive single-seed physical check does not replace formal validation.

## 3. Validator implementation audit/fixes (frozen prediction/rules unchanged)

Ahead of completion, `run_frozen_dhfr_validation.py` was audited and three implementation bugs were fixed; none changes frozen regions, windows, covariates, thresholds, contrasts or statistics:

1. **Torsion atom→residue mapping:** `md.compute_phi/psi` return atom-index tuples, not residue indices. `load_run` now maps central atoms to 0-based protein residue index (`phi_res`,`psi_res`) for `torsion_divergence`. Previously per-residue divergence matrix indexing would fail/misassign.
2. **Undefined terminal torsions:** first residue lacks φ and last lacks ψ by construction; divergence keeps those entries NaN so regional means ignore them; assertion now checks all defined entries finite and ≥157 defined. Unit test on discovery raw P100 R1–R3: phi/psi each finite158 with expected terminal NaN; region means finite.
3. **χ1 aggregation:** `md.compute_chi1` returns indices `(n_chi,4)` and angles `(n_frames,n_chi)`. Old loop incorrectly zipped index rows to frame vectors. Now maps each torsion's central CA atom to residue index and computes circular variance across time per residue; torsion-less residues stay NaN. On completed seed: **136** finite χ1 residues, range .005–.887, consistent with GLY/ALA/PRO etc lacking χ1.
4. **RMSF global-frame drift:** raw new-MD DCD is not pre-fitted. `load_run` now Kabsch-superposes each P100 frame Cα to the first P100 frame before computing CA RMSF, matching ATLAS `_fit.xtc` convention used for discovery `CA_RMSF_A`. Without alignment new-seed RMSF mean was ~13.5 Å (global translation/rotation artifact); after alignment mean **0.803 Å** (min .362, max2.505), matching discovery range (~0.7 Å mean). ENSEMBITS descriptors are SE(3)-invariant; only frame-dependent RMSF residualization needed this fix.
5. Unit tests for `signflip_one_sided` and `holm_adjust`: [1]*4 →.0625; [1]*6 →.015625; [1,1,1,1,1,−1]→.109375; equal3 p1/64 Holm→.046875. Done.json fields from producer `status=ok` compatible.

## 4. Verified load of completed trajectory

After fixes, `load_run(seed20271101_dir)` succeeded in ~4.7 s:
- coords `(100,159,3,3)` Å P100 backbones;
- RMSF length159 mean .803 Å (aligned); χ1 finite136; RSA length159 median .249;
- full backbone `(1000,159,3,3)`; raw φ `(1000,158)`, ψ `(1000,158)`; `done status ok, seed20271101, production_ps100000`.
This is a readiness/QC check only; no model encoding or frozen score yet.

## 5. Next

- Let sequential queue complete remaining independent seeds. Formal frozen validation remains pending until eligible completed triples/conditions exist; do not substitute one seed.
- When eligible, run `run_frozen_dhfr_validation.py --runs <completed triples...>` once per frozen contract; record outputs under `frozen_validation_results`.
- Maintain separate raw/physical descriptive tracking if useful, clearly not confirmation.
