# Independent-validation data search for frozen DHFR prediction

Date: 2027-01-01. Purpose: find genuinely independent DHFR trajectories to test `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json` without touching the discovery ATLAS R1–R3 data.

## mdCATH screen

- mdCATH domain list (5,398 domains) was retrieved through the HF mirror:
  `https://hf-mirror.com/datasets/compsciencelab/mdCATH/resolve/main/mdCATH_domains.txt`.
- Local file `mdCATH_domains.txt`, 43,184 bytes, SHA-256 `295C6DA1C9F8846A1EA3993ECA12A3232D16A2B3A4B0D8791C7C45392186709B`.
- Direct `huggingface.co` timed out from this machine; `hf-mirror.com` worked.
- The mdCATH domain list contains no exact `3dauA00` / E. coli DHFR 3DAU domain.
- A known DHFR-like entry identified from the list is `1juvA00`. RCSB FASTA identifies `1JUV` as bacteriophage T4 dihydrofolate reductase (a structural/sequence homolog, not E. coli DHFR). Its mdCATH file `data/mdcath_dataset_1juvA00.h5` reports size 908,927,984 bytes on the mirror. mdCATH trajectories use a different force field/temperature grid and would be valuable external homolog data, but **they cannot confirm the residue-number-specific frozen E. coli DHFR prediction directly**. Testing them would be a separate, explicitly labelled homolog-generalization hypothesis (sequence/structure mapping required; T4 DHFR is longer and has different loops).
- Other PDB IDs initially screened as possible DHFR entries (`1DH3`, `3DH3`, `4DH2`, `4DHI`, `4DHK`, `1RXL`, `2AN7`) were checked by RCSB FASTA and are not DHFR.
- No mdCATH trajectory file has been downloaded or analyzed yet.

## Consequence for the frozen test

The primary confirmatory test still requires genuinely new **E. coli DHFR** trajectories independent of ATLAS `3dau_A` R1–R3—either newly generated unbiased explicit-solvent MD under at least two conditions/force fields with independent seeds/starting structures, or an external E. coli DHFR trajectory dataset with sufficient length and sampling. mdCATH `1juvA00` is only a secondary homolog-generalization test and must not be substituted for the frozen-protein validation.

## Other background

- No new E. coli DHFR validation trajectories have been generated or acquired at the time of this note.
- The fourth ATLAS panel archive (`1huf_A`) remains a background data acquisition only; it is not used to validate the DHFR timing prediction.
