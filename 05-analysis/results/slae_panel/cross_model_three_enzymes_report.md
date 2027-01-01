# Cross-model convergence of continuous ENSEMBITS residuals with SLAE plasticity (corrected χ1 canonical report)

Date: 2027-01-01. This file overwrites the pre-correction version. Both representations are independently pretrained but read the same trajectories; this is measurement-level convergence, not mechanism or independent experiment.

## Full-trajectory residuals

| Protein | n | SLAE angular residual-z vs ENS residual-z Spearman (residue-bootstrap95%CI) | vs BW_z | Token-adjusted partial ρ (95%CI; nominal p) |
|---|---:|---:|---:|---:|
| DHFR |159| +0.274 (0.126–0.407) | +0.237 (0.081–0.374) | +0.274 (0.135–0.416; 4.8e−4) |
| RNase A |124| +0.390 (0.233–0.531) | +0.393 (0.227–0.539) | +0.220 (0.048–0.379; 0.0141) |
| 2pu9_A |110| +0.374 (0.185–0.532) | +0.358 (0.169–0.525) | +0.248 (0.067–0.409; 0.0091) |

Token adjustment regresses rank residual-z on nine L0/L1/L2 rarity/modal-frequency/entropy metrics. All partial CIs above zero. Token metrics partly shared with residual: L0 rarity vs ENS residual +0.030 DHFR, +0.541 RNase, +0.373 2pu9; L0 half-modal frequency vs ENS residual −0.116/−0.558/−0.288. This qualifies purity but not eliminate convergence.

## Window residuals

After corrected χ1 covariates, overall SLAE×ENSEMBITS window residual Spearman: DHFR +0.195 (17/17 positive, range +0.034–+0.350), RNase +0.286 (17/17,+0.197–+0.473), 2pu9 +0.234 (17/17,+0.108–+0.417). Window rows are correlated (overlapping windows, residues) descriptive only.

## Interpretation and Tier 1 package

Continuous latent residual is reproducible and positively coupled to independently pretrained SLAE plasticity across three non-homologous enzymes, survives token controls, exceeds raw φψ variance/other low-order redundancy, and remains positive across all51 windows. It is **Tier 1 candidate signal at measurement level only**, not Tier2/mechanism. Effects moderate. rDET→BW same-encoder relation is not used as orthogonal confirmation. Shared trajectories and unresolved SLAE training/fold familiarity limit interpretation. Full corrected status: `REPORT.md`, `CONCISE_REPORT.md`, `STATUS_REPORT.md`; canonical data in this folder; old pre-correction numbers superseded.
