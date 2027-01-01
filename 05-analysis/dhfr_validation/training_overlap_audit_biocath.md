# Partial training-overlap audit: BioEmu-CATH directory membership

Date: 2027-01-01. CPU/network only; ran while the independent DHFR CUDA trajectory was integrating. No GPU/model calls and no scientific claim about new MD.

## What was audited

BioEmu-CATH is one of the two corpora used to train ENSEMBITS (paper Appendix B.2). The Zenodo record 15629740 distributes it as two ZIP archives:

- `MSR_cath2.zip`: 27,675,718,561 bytes;
- `ONE_cath1.zip`: 2,075,500,655 bytes.

Only the ZIP central-directory metadata were fetched with HTTP range requests; the trajectory payloads were not downloaded. The end-of-central-directory/ZIP64 records were parsed and all central entries enumerated:

- MSR_cath2: 45,154 file entries, **1,043 domain directories** `MSR_cath2/cath2_<PDB><chain><domain>/`.
- ONE_cath1: 1,449 file entries, **50 domain directories** `ONE_cath1/cath1_<PDB><chain><domain>/`.

## Exact target PDB/chain search

For each analyzed target PDB ID (`2qev`, `3mx7`, `1utg`, `4xo1`, `3dau`, `7rsa`, `2pu9`, `1huf`) no domain-directory name contains that PDB ID in either archive deposit. Known alternative E. coli DHFR crystal structures checked locally (`1rx2`, `1rx3`–`1rx9`, `1ra2`) are also absent. Thus none of the eight project target PDB/chain entries appears under its exact ID in the BioEmu-CATH archives.

Full parsed domain lists and exact hit results are in `biocath_directory_overlap_audit.json`.

## What remains unresolved

- Absence of exact PDB IDs is **not** absence of homologous folds. BioEmu-CATH contains ~1,093 CATH domains; our targets could be represented by homologous CATH domains with different PDB IDs. CATH H-superfamily mapping is still required.
- BioEmu-CATH is only one ENSEMBITS training corpus. **MISATO** (PDBbind-derived MD, 16,972 complexes) was audited for exact PDB IDs below; no target ID appears, but homologous complexes under other IDs are not excluded.
- **SLAE** training used a sequence-augmented CATH set (~337,936 ESMFold/ProteinMPNN structures), not audited.
- This audit does not remove homology/fold-familiarity risk and does not validate any candidate signal. It does establish that direct exact-ID overlap of the eight project targets with the BioEmu-CATH archive is absent.

## MISATO split-list ID audit

The public MISATO Zenodo record 7711953 distributes `train_MD.txt`, `val_MD.txt`, `test_MD.txt` (small PDB-ID lists; trajectory payloads were not downloaded). The downloaded lists contain:

| Split | Entries | Unique PDB IDs |
|---|---:|---:|
| train | 13,765 | 13,765 |
| val | 1,595 | 1,595 |
| test | 1,612 | 1,612 |
| union | 16,972 | 16,972 |

Searching all 16,972 IDs found **zero hits** for any project target (`2QEV, 3MX7, 1UTG, 4XO1, 3DAU, 7RSA, 2PU9, 1HUF`) or alternative E. coli DHFR crystal IDs checked (`1RX2, 1RX7, 1RX9`). Thus direct same-PDB-ID overlap with both ENSEMBITS training corpora is not present for these targets. This is a cleaner exact-ID result, but still **not** a homology/fold audit: the models were trained on many other structures, and SLAE's 337,936-structure augmented CATH training set remains unaudited. Exact trajectory/token split provenance is recorded in `misato_audit/misato_id_overlap_audit.json`; source lists and SHA-256 prefixes are in the same folder.
