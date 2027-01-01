# Controlled side-chain rotamer perturbation probe on the archived SLAE base checkpoint (goal round 19, Tier 0 explanatory synthetic sensitivity)

Date: 2027-01-02. Same archived SLAE base checkpoint (`autoencoder.ckpt`) previously used to extract the project's P100 SLAE embeddings; no new MD, no retraining, no external data. On each static ATLAS PDB structure, every rotatable residue's heavy side-chain atoms beyond CB were rotated +120° around the CA→CB axis (GLY/ALA/PRO excluded; backbone N/CA/C/O and CB fixed). Original structure was encoded twice to quantify repeat noise and once with all eligible side chains rotated. Outcome per residue = L2 displacement of its 128-D SLAE embedding, normalized relative displacement and cosine. This is a synthetic encoder-sensitivity probe, not a physical rotamer free-energy/pathway or functional result. ENSEMBITS uses only N/CA/C backbone coordinates by definition, so the backbone arrays/descriptor inputs are unchanged by construction under this side-chain-only perturbation; the ENSEMBITS latent change is exactly zero without needing to encode a modified backbone. Table reports actual SLAE response.

## 1. QC / repeatability

| Protein | residues | rotatable | rotated heavy atoms | med repeat noise L2 | max repeat noise L2 | encode sec (orig/repeat/rot) |
|---|---:|---:|---:|---:|---:|---|
| 3dau_A | 159 | 126 | 464 | 3.65e-06 | 8.42e-06 | 9.2/8.9/8.2 |
| 7rsa_A | 124 | 105 | 327 | 3.92e-06 | 6.84e-06 | 0.8/1.2/1.2 |
| 2pu9_A | 110 | 90 | 311 | 3.83e-06 | 7.08e-06 | 0.5/0.4/0.9 |

## 2. SLAE responds strongly to side-chain-only rotation; non-rotated residues carry smaller neighbor response

| Group | n | delta L2 mean | delta L2 median | relative delta median | cosine median | delta / repeat noise median |
|---|---:|---:|---:|---:|---:|---:|
| rotatable residues (own side chain rotated) | 321 | 5.281 | 4.16 | 0.2887 | 0.9619 | 1.176e+06 |
| non-rotatable GLY/ALA/PRO (only neighbor effects) | 72 | 4.067 | 3.256 | 0.1746 | 0.9882 | 6.41e+05 |

## 3. Among rotatable residues: sensitivity by DSSP class, descriptive group and exposure/charge

| DSSP class | n | delta L2 mean | delta L2 median | relative delta median | rotated atoms median |
|---|---:|---:|---:|---:|---:|
| helix | 94 | 6.132 | 4.638 | 0.3355 | 4 |
| strand | 88 | 5.923 | 4.519 | 0.2816 | 3 |
| coil | 139 | 4.299 | 3.562 | 0.2623 | 3 |

Kruskal–Wallis delta L2 across rotatable helix/strand/coil: p=2.162e-06.

| Descriptive group | n rotatable | delta L2 mean | delta L2 median | relative delta median |
|---|---:|---:|---:|---:|
| ENS_only | 14 | 6.97 | 4.733 | 0.2861 |
| SLAE_only | 16 | 3.85 | 3.806 | 0.2873 |
| both_high | 17 | 6.663 | 4.627 | 0.3436 |
| other | 274 | 5.193 | 4.191 | 0.2886 |

| Context (rotatable only) | n | delta L2 median | relative delta median |
|---|---:|---:|---:|
| exposed | 161 | 3.463 | 0.2673 |
| buried | 160 | 5.133 | 0.3057 |
| charged_DEKR | 96 | 3.782 | 0.2897 |
| polar_DEKRHQNSTY | 206 | 3.897 | 0.288 |
| coil_exposed | 90 | 3.123 | 0.2513 |
| helix_buried | 48 | 5.732 | 0.3519 |
| SLAE_only | 16 | 3.806 | 0.2873 |

## 4. Does natural SLAE angular residual A predict stronger encoder response to synthetic side-chain rotation?

| Variable | Spearman with probe delta L2 (rotatable n=321) | Spearman with relative delta |
|---|---:|---:|
| slae_angular_resid_z | +0.014 | +0.146 |
| resid_z | +0.163 | +0.152 |
| C_shared | +0.106 | +0.171 |
| D_discord | +0.101 | -0.003 |
| sla_probe_rotated_atom_count | +0.207 | +0.489 |
| rsa_median | -0.482 | -0.113 |
| CA_RMSF_A | -0.396 | -0.169 |
| sidechain_heavy_RMSF_A | -0.405 | -0.085 |
| sc_local_rms_A | -0.236 | +0.092 |
| sla_env_rel_total | -0.445 | -0.164 |
| chi1_circvar | -0.430 | -0.277 |

### OLS probe delta L2 among rotatable residues, protein FE + rotated atom count (descriptive HC3)

| Predictor | beta [95% CI] | p |
|---|---:|---:|
| rot_atoms_c | +0.1688 [-0.06025,+0.3978] | 0.1486 |
| is_coil | -1.292 [-2.35,-0.2343] | 0.01667 |
| is_strand | -0.8923 [-2.347,+0.5621] | 0.2292 |
| rsa_c | -2.361 [-5.391,+0.6684] | 0.1266 |
| exposed_c | -1.622 [-3.149,-0.09443] | 0.03742 |

## 5. Reading guardrails and interpretation

- This is the first direct causal/interventional sensitivity evidence on the actual archived SLAE encoder, complementing rounds17–18 handcrafted proxies. A large positive delta for rotated residues versus negligible repeat noise proves SLAE response is not merely conventional mobility: it directly senses side-chain chemical geometry while backbone N/CA/C/O and CB are held fixed. The exactly zero ENSEMBITS input change follows from its documented backbone-only descriptor definition; no synthetic ENS latent value is fabricated here.
- Class differences (helix/coil, exposed/buried, charged/polar, canonical tail groups) must be read from the tables after controlling rotated atom count, since larger side chains expose more moved atoms and can yield larger embedding shifts. Significant OLS class coefficients after atom-count adjustment would indicate genuine environmental/structural modulation of SLAE sensitivity; null differences mean sensitivity is generic to side-chain motion magnitude.
- Large-angle +120° simultaneous rotations are nonphysical steric changes and may perturb neighbors; they test encoder sensitivity, not free energy, stable rotamers, natural dynamics or mechanism. Same checkpoint as project extraction; no retraining/alternative checkpoint. Tier0 explanatory synthetic probe.
