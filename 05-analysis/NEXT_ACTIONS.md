# NEXT ACTIONS — automatic continuation entry point

## Protocol

Read this file before acting on every goal round. Order: unfinished promises -> ready_now -> blocked_on. MD running is not a reason to skip ready CPU analyses. Before waiting, reconcile the previous round. Never cite superseded values as current.

**Batch rule:** finish a coherent batch (analysis + overwrite canonical output path + verify + update state/report + commit/push) before ending the round. Rebuilt outputs overwrite the canonical filename; do not leave `_corrected`, `_v2`, or pilot duplicates beside stale canonical files.

## Ready now (no new MD needed)

- [x] `REPORT.md` overwritten with corrected `STATUS_REPORT.md` canonical content (pre-correction long version only in git history).
- [x] `CONCISE_REPORT.md` overwritten with corrected English report; old pre-correction body only in git history.
- [x] Rebuilt corrected token nuisance per-metric detailed JSON: `ensembits_token_nuisance_check.json`; corrected partials in `cross_model_partial_token_controls.json`.
- [x] Mutagenesis priority table `dhfr_top_mutagenesis_priority.md` from raw χ/mobility/H-bond partners.
- [x] All-replica full-trajectory donor–acceptor distance occupancy/lifetime/on-off proxy completed: `dhfr_top_hbond_distance_lifetimes_all_reps.csv` (not angle-resolved H-bond lifetime).
- [x] Downstream/novelty/agree-disagree/cross-model reports overwritten with corrected values and dynamics results.

## Blocked

- [ ] DHFR independent MD seed20271101: check `05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns/state.csv` / `done.json`; only completed all100 ns enters frozen validation. At last check ~61 ns, ~200 ns/day.
- [ ] Second condition 1RX7+CHARMM36 prepared/built, not launched; adequate frozen Holm power requires >=6 cohorts (18 trajectories) per condition all positive.
- [ ] NMR/HDX coverage check.

## Reliable corrected core

- Full residual SLAE×ENSEMBITS Spearman: DHFR +0.274, RNase +0.390, 2pu9 +0.374.
- Token-adjusted partial: +0.274/+0.220/+0.248; bootstrap CIs exclude zero.
- Window overall: +0.195/+0.286/+0.234; 51/51 windows positive.
- Corrected DHFR consensus top: Gly121, Ala143, Asp122, Glu120, Thr123, His149, Tyr111, Asp142; token-adjusted top Ala143/Gly121/Thr123/Arg158/Pro25/Tyr111.
- Raw H-bond/contact partners for top residues are saved and logged; Tier1 applies only to continuous residual candidate, not mechanism/DHFR timing/2pu9 function.
