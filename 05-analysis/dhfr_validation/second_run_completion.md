# Second independent DHFR trajectory completed and verified

Date: 2027-01-02 14:55:58 +08:00. Run: `new_md/ecoli_3dau_amber14_seed20271102_100ns`.

## Completion record

- `done.json`: **status="ok"**, seed **20271102**, OpenMM `8.6.1.dev-b399af4`, CUDA mixed, 300 K, LangevinMiddleIntegrator dt0.002 ps, force field `amber14-all.xml` + `amber14/tip3pfb.xml`, padding0.9 nm, ionic0.15 M.
- System: **23,857 atoms**, **7,313 residues**; production requested **100,000 ps =100 ns**; n_atoms smaller than seed1's23,995 by138 due independent solvent build, expected.
- Wall time: production **41,547.5 s =11.54 h**, rate **207.95 ns/day**; final potential energy −388,364.3 kJ/mol.
- `production.dcd` 286,364,276 bytes; verified by mdtraj load: **1000 frames**, 23,857 atoms, 7,313 residues, **159 protein residues / 2,491 protein atoms**.
- `state.csv`: 9,999 production rows, steps20,000→50,010,000, time40→100,020 ps; no NaN cells.

## Thermodynamic/quality check over full production

| Quantity | Mean ± SD | Min–max | Drift proxy (last10% mean − first10% mean) |
|---|---:|---:|---:|
| Temperature (target300K) | **300.337 ± 1.932 K** | 293.060–307.150 K | +0.083 K |
| Potential energy | −388,048.6 ± 595.6 kJ/mol | −390,226.7 to −385,894.9 | −89.23 kJ/mol |
| Kinetic energy | 61,213.7 ± 393.7 kJ/mol | 59,730.4–62,602.3 | +16.83 kJ/mol |
| Density | **1.039009 ± .002747 g/mL** | 1.02881–1.04934 | +0.00037 g/mL |

One consecutive |ΔT| slightly above10 K (10.31 K), within normal Langevin-noise expectation; no sustained drift or density instability. Health check is thermodynamic QC only, not structural/mechanistic validation.

## Queue and formal status

- Third independent seed **20271103** started at14:55:36 in `new_md/ecoli_3dau_amber14_seed20271103_100ns`; a correct new worker process launched (PID visible) after seed2 completion.
- **Two completed trajectories only; no eligible triple yet.** No model BW_z/residual wave or frozen contrast has been scored on seeds1–2. Wait for seed20271103 complete; a single complete triple is first eligible cohort-level calculation, formal frozen sign-flip/Holm confirmation still requires more independent cohorts/conditions per frozen protocol.
- Uncommitted/ignored raw run outputs live inside `new_md/...`; this tracked note records verified facts. Machine-readable health check saved by session in run directory `completion_verification.json` (not required for reproducibility, values above are reflected here).
