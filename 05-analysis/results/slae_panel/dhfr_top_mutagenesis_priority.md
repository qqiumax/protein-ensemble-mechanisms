# DHFR corrected consensus top residues: perturbation / mutagenesis priority (Tier 0 hypothesis-generating)

Date: 2027-01-01. Inputs: corrected χ1 latent/SLAE consensus scores, raw sidechain heavy RMSF and χ1/χ2/χ3 circular variance, raw heavy-atom contacts (<4.5 Å occupancy≥5%) and persistent Baker–Hubbard hydrogen bonds (≥5%). All are discovery-set ATLAS structural associations; no mutational effect has been measured. A high priority means a well-defined testable structural perturbation, not predicted damaging effect.

| Priority | Residue | Raw / token-adjusted consensus | Raw sidechain evidence | Raw network partners | Perturbation hypothesis |
|---:|---|---|---|---|---|
| 1 | **Gly121** | raw1.98 / token1.93 | no sidechain/rotamer; all-heavy RMSF1.42 Å; contacts6/6/6; HB1/1/1 | Accepts donor bond Gly121 N→Val119 O; packs Val119 (occ≈1),Thr123(≈0.9–1),Val13/Val16/Thr15 | Backbone/FG packing node; test G121V/L or Val119/Val13/Val16 packing changes and backbone φψ, not rotamer chemistry |
| 1 | **Ala143** | raw1.70 / token1.99 | no χ1 sidechain; sidechain heavy RMSF1.33 Å; contacts7/7/7; HB~3/rep | N→Asp142 OD1/OD2, N→His149 O, N→Ser150 OG; contacts Leu141,Ala147–Ser151 | C-terminal backbone hydrogen-network node; mutate to helix/β-breaking residues (e.g. Gly/Val) or perturb Asp142/Ser150/His149 partners |
| 1 | **Asp122** | raw1.50; token rank lower | χ1CV0.390, χ2CV0.877; sidechain RMSF3.14 Å; contacts6–7; HB variable1/6/5 | Accepts Thr123 OG1 H-bond; Gly15 backbone contact; packs Glu120/His124/Thr16 | Dual backbone contact + highly plastic carboxyl side chain; Asp→Asn/Ala charge-neutral control; test Thr123 OG1–Asp122 hydrogen bond lifetime |
| 2 | **Arg158** | token consensus1.34 (raw top rank lower) | χ1/χ2/χ3 CV0.256/0.410/0.478; sidechain RMSF1.42 Å; contacts9/9/10; HB13/rep | Multi-donor H bonds/salt bridges to Glu129, Asp132, Gln108, Ala107, Pro105, Leu104; terminal Arg159 | Strong sidechain chemical hub; charge-reversal/neutralization R158A/E/Q or partner E129/D132 neutralization; measure salt-bridge/H-bond lifetimes |
| 2 | **Thr123** | raw1.38 / token1.51 | χ1CV0.250; sidechain RMSF1.49 Å; contacts9/8/10; HB4/rep | Accepts backbone N–H from Ile14/Gly15; OG1 donates to Asp122; connects Thr12–Thr16,Gly121,His124,His125,Thr97 | Inter-region N-terminus↔FG/C-terminal bridge; T123A/V and T123S control; test Thr123–Asp122 H-bond |
| 2 | **Glu120** | raw1.47; token rank lower | χ1CV0.124, χ2CV0.141, χ3CV0.973; sidechain RMSF2.40 Å; contacts5/5/5 | No persistent H bond ≥5%; packs Thr16,Val118,Asp122 | Transient rotamer/long-side-chain plastic site and SLAE-early→ENS-late handoff candidate; E120Q/D/A perturb; analyze χ3 state switching and transient H-bond lifetimes before mutation |
| 3 | **His149** | raw1.38 / token maybe below top | χ1CV0.117, χ2CV0.417; sidechain RMSF1.97 Å; contacts9–12; HB2/2/1 | H bonds to Ser148 OG and Ala143 N; packs Thr22/Asn24,Ser115/Thr116/Thr117,Ala143/Ala147/Ser151 | C-terminal↔Met20-end/β-sheet packing interface; H149A/N control and test interactions with Thr22/Asn24/Ser115–117 |
| 3 | **Tyr111** | raw1.31 / token1.31 | χ1CV0.008, χ2CV0.626; sidechain RMSF0.86 Å; contacts/HB not separately tabulated | detailed contacts/HB partners pending extraction | Aromatic side chain with flexible χ2 but quiet overall packing; lower priority until partners/lifetime tabulated |

## Design cautions

- Gly121 has no side chain; classic glycine→Val/Leu tests mix steric/backbone effects. Include backbone geometry and packing controls.
- Asp122 persistent HB list contained intra-residue backbone-N→own side-chain carboxyl contacts; these are conformational intramolecular contacts, not intermolecular hydrogen bonds, and should be excluded when counting network bridges.
- Glu120 persistent-HB count zero at ≥5% threshold does not rule out transient H bonds; its value as a candidate depends on χ3 transitions/handoff replication.
- Contact/H-bond counts are from100 P100 snapshots per replica and are not lifetimes. Next analysis should compute continuous occupancy runs, on/off rates and state lifetimes from full trajectories, and compare against matched control residues of same residue type/exposure/flexibility.
- Validate predicted structural effects in independent trajectories; experimental mutational effects are unknown. Do not call these allosteric driver sites.
