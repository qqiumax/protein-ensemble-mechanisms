# Independent-validation data search for frozen DHFR prediction

Date: 2027-01-01. Purpose: find genuinely independent DHFR trajectories to test `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json` without touching the discovery ATLAS R1–R3 data.

## mdCATH screen

- mdCATH domain list (5,398 domains) was retrieved through the HF mirror:
  `https://hf-mirror.com/datasets/compsciencelab/mdCATH/resolve/main/mdCATH_domains.txt`.
- Local file `mdCATH_domains.txt`, 43,184 bytes, SHA-256 `295C6DA1C9F8846A1EA3993ECA12A3232D16A2B3A4B0D8791C7C45392186709B`.
- Direct `huggingface.co` timed out from this machine; `hf-mirror.com` worked.
- The mdCATH domain list contains no exact `3dauA00` / E. coli DHFR 3DAU domain.
- A known DHFR-like entry identified from the list is `1juvA00`. RCSB FASTA identifies `1JUV` as bacteriophage T4 dihydrofolate reductase (a structural/sequence homolog, not E. coli DHFR). mdCATH trajectories use a different force field/temperature grid and are valuable external homolog data, but **they cannot confirm the residue-number-specific frozen E. coli DHFR prediction directly**. Testing them is a separate, explicitly labelled homolog-generalization hypothesis (sequence/structure mapping required; T4 DHFR is longer and has different loops).
- Other PDB IDs initially screened as possible DHFR entries (`1DH3`, `3DH3`, `4DH2`, `4DHI`, `4DHK`, `1RXL`, `2AN7`) were checked by RCSB FASTA and are not DHFR.
- **Secondary homolog dataset acquired:** `04-data/external/mdCATH/mdcath_dataset_1juvA00.h5` downloaded from the HF mirror (local only, gitignored): 908,927,984 bytes, SHA-256 `d6b2ad9313e982f78e8fba2060483117e17004da562bc120ebb9463239965420`. HDF5 inspection confirms domain `1juvA00`, 193 residues, 3074 atoms, temperatures 320/348/379/413/450 K and five replicas per temperature; replica frames range ~430–450. For a physiological-ish homolog test only the 320 K five-replica block is relevant; higher temperatures are stress conditions. No ENSEMBITS/SLAE analysis has yet been run on it. It is secondary homolog generalization, not the frozen E. coli DHFR confirmation.

## Consequence for the frozen test

The primary confirmatory test still requires genuinely new **E. coli DHFR** trajectories independent of ATLAS `3dau_A` R1–R3—either newly generated unbiased explicit-solvent MD under at least two conditions/force fields with independent seeds/starting structures, or an external E. coli DHFR trajectory dataset with sufficient length and sampling. mdCATH `1juvA00` is only a secondary homolog-generalization test and must not be substituted for the frozen-protein validation.

## Other background

- At the time of the initial data search, no new E. coli DHFR validation trajectories had been generated or acquired; see the CUDA update below for newly started trajectories.
- The fourth ATLAS panel archive (`1huf_A`) remains a background data acquisition only; it is not used to validate the DHFR timing prediction.

## Update: genuinely new E. coli DHFR CUDA trajectories started 2027-01-01

OpenMM 8.6.1 enumerates CUDA (PyTorch CUDA also available; RTX 3060 Laptop 6 GB). `run_e_coli_dhfr_cuda.py` rebuilds explicit solvent around the protein-only `3dau_A` coordinates: strip original hydrogens/non-protein atoms, `amber14-all.xml` + `amber14/tip3pfb.xml`, add hydrogens at pH 7, TIP3P with 0.9 nm padding and 0.15 M ionic strength, PME, HBonds constraints, 1 bar/300 K Monte Carlo barostat, LangevinMiddleIntegrator dt=2 fs, independent velocity seed. Each run starts from a fresh minimization, random solvent configuration and fresh 20 ps equilibration.

**CUDA engineering benchmark (not a validation result):** seed 20271101, 23,860 atoms / 7,314 residues, 20 ps equilibration + 100 ps production completed in 57.8 s wall total; production 38.4 s = 224.9 ns/day with CUDA mixed precision. Output under ignored `new_md/ecoli_3dau_seed20271101_bench100ps`.

**Running production:** six independent seeds `20271101`–`20271106`, each 100 ns production, same force-field condition (amber14/TIP3P, 300 K, 1 bar), fresh solvent/velocities but same starting coordinates. Output directories `new_md/ecoli_3dau_amber14_seed2027110N_100ns/` (local, gitignored): `equilibrated.pdb`, `production.dcd` (DCD every 100 ps starting at global step 50,000), `state.csv` every 10 ps, final `done.json` only upon completion. These are new independent integration trajectories, not ATLAS data; they will be analyzed by the frozen protocol only after completion. Even six completed replicas are one condition/cohort and cannot alone satisfy the pre-frozen requirement for independent starting structures and at least two force fields/conditions. Monitor actual progress in `state.csv`; do not count startup/partial runs as completed validation.
