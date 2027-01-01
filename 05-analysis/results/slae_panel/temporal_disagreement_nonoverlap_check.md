# Non-overlapping-window sensitivity check for corrected ENSEMBITS–SLAE temporal disagreement

Date: 2027-01-01. Using corrected joint window residuals, restrict to the five mutually non-overlapping 20 ns windows W1(1–20), W5(21–40), W9(41–60), W13(61–80), W17(81–100). This removes overlap-induced pseudo-replication among reported time points but still uses the same three discovery trajectories; not independent validation.

| Protein | Non-overlap mean |D_t| | ENS-dominant fraction | fraction |D_t|>1 |
|---|---:|---:|---:|
| DHFR |0.991 |0.482 |0.409 |
| RNase A |0.943 |0.513 |0.400 |
| 2pu9_A |0.927 |0.502 |0.375 |

These are close to full17-window values (DHFR0.979/0.487/0.403; RNase0.954/0.512/0.413; 2pu90.945/0.506/0.401), so pervasive disagreement is not created by overlapping windows.

DHFR non-overlap D_t sequences (W1,W5,W9,W13,W17):

- Gly121: −2.40,−3.41,−1.18,+2.33,−0.49 — early SLAE dominance and mid reversal persist at non-overlap points.
- Thr123: −2.51,−2.15,−0.25,+0.52,−0.59 — early SLAE dominance fades toward mid.
- Glu120: −2.71,−2.11,+1.08,+2.60,+1.11 — early SLAE→later ENS handoff persists without overlapping windows.
- Asn23: −1.21,+1.06,−0.59,−2.80,−1.11 — late SLAE dominance persists, early sign mixed.
- Leu24: −0.52,+2.10,+2.27,−0.36,−0.77 — mid ENS dominance then reversal.
- Asn37: +4.23,+1.25,+1.56,−1.14,−0.91 — strong early ENS then fades.
- His124: −2.46,−1.98,−0.26,+0.20,+0.84 — early SLAE→later ENS persists.

Conclusion: coarse non-overlap sensitivity supports qualitative persistence of pervasive disagreement and several DHFR handoff patterns; it does not establish lag direction/significance or independent reproducibility. Formal lead–lag cross-correlation and independent trajectories remain needed before precedence claims.
