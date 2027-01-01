#!/usr/bin/env python3
"""Freeze the metadata-only S4 exploration panel (24 ATLAS chains).

Selection used only the distributed ATLAS metadata (name, length, fold,
ligand-contact flags). Pilot chains 2qev_A and 3mx7_A are excluded. The list
was fixed before any ENSEMBITS/SLAE output for these chains was inspected.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[0]
SIB = ROOT.parent / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = ROOT.parent / "ARCHIVE" / "microenv-precursor-transitions"
ATLAS_INFO = SIB / "04-data" / "raw" / "atlas" / "metadata" / "2024_11_18_ATLAS_info.tsv"

# Curated for annotation-rich, functionally diverse small proteins/enzymes.
# IDs only; no model output was consulted for this list.
SELECTED = [
    "3dau_A",  # E. coli DHFR, 159 aa, classic catalysis/allostery
    "7rsa_A",  # bovine pancreatic RNase A, 124 aa, disulfides/catalysis
    "2pu9_A",  # ferredoxin-thioredoxin reductase, 110 aa
    "1huf_A",  # Yersinia protein-tyrosine phosphatase, 140 aa
    "2x8w_A",  # methylglyoxal synthase, 132 aa
    "1t9i_B",  # DNA endonuclease I-CreI, 163 aa
    "1btk_A",  # human BTK kinase domain, 169 aa
    "2au7_A",  # E. coli inorganic pyrophosphatase, 175 aa
    "3hvv_A",  # E. coli thiol peroxidase, 167 aa
    "1o4k_A",  # human Src kinase construct, 108 aa
    "3kz7_A",  # mouse FKBP3 PPIase, 119 aa
    "1gqv_A",  # human non-secretory ribonuclease, 135 aa
    "2end_A",  # T4 endonuclease V, 138 aa
    "1rlk_A",  # peptidyl-tRNA hydrolase, 117 aa
    "2jdd_A",  # probable acetyltransferase, 146 aa
    "1o1x_A",  # sugar-phosphate isomerase, 155 aa
    "2z0x_A",  # YbaK/aminoacyl-tRNA synthetase-associated domain, 158 aa
    "2j6a_A",  # yeast TRM112 methyltransferase subunit, 141 aa
    "5opz_A",  # Serratia hydrolase, 137 aa
    "1v30_A",  # putative gamma-glutamylcyclotransferase, 124 aa
    "2w9y_A",  # C. elegans fatty-acid/retinol binding protein, 140 aa
    "2xrh_A",  # H. pylori zinc ABC transporter substrate-binding protein, 100 aa
    "1rss_A",  # T. thermophilus 30S ribosomal protein S7, 151 aa
    "2y44_A",  # T. congolense alanine-rich surface protein, 184 aa
]


def main() -> None:
    df = pd.read_csv(ATLAS_INFO, sep="\t")
    df = df.set_index("PDB")
    missing = [x for x in SELECTED if x not in df.index]
    if missing:
        raise SystemExit(f"selected IDs absent from metadata: {missing}")
    if len(SELECTED) != len(set(SELECTED)) or len(SELECTED) != 24:
        raise SystemExit("panel must contain 24 unique IDs")
    cols = ["length", "UniProt", "UniProt_entry", "protein_name", "organism", "contact_ligand", "contact_ion", "avg_RMSF", "alpha%", "beta%", "coil%", "CATH_class", "CATH_architecture", "ECOD_architecture", "sequence"]
    out = df.loc[SELECTED, cols].copy()
    out.insert(0, "PDB", SELECTED)
    out.insert(0, "panel_rank", range(1, len(out) + 1))
    out["excluded_pilot"] = ~out.PDB.isin(["2qev_A", "3mx7_A"])
    out["selection_basis"] = "ATLAS metadata only; annotation-rich named enzymes/binding proteins; fixed before model outputs"
    out.to_csv(HERE / "selected_panel.csv", index=False)
    print(out[["panel_rank", "PDB", "length", "protein_name", "organism", "contact_ligand", "CATH_architecture"]].to_string(index=False))
    print("length sum", int(out.length.sum()), "mean", float(out.length.mean()))
    print("selection script sha256", hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
