# NEXT ACTIONS — automatic continuation entry point

Updated: 2027-01-01 (new session takeover; corrected-χ1 canonical refresh complete).

## Protocol

Read this file and `.dsh/continuation_state.json` before acting on every goal round. Order: unfinished promises -> ready_now -> blocked_on. MD running is not a reason to skip ready CPU analyses. Before waiting, reconcile the previous round. Never cite superseded values as current.

**Batch rule:** finish a coherent batch (analysis + overwrite canonical output path + verify + update state/report + commit/push) before ending the round. Rebuilt outputs overwrite the canonical filename; do not leave `_corrected`, `_v2`, or pilot duplicates beside stale canonical files.

**Write scope:** analysis/verification scripts may write project outputs as the Lead; validation subagents are read-only and never call `sci_viz_*`.

## Done in takeover round (2027-01-01)

- [x] Refreshed `05-analysis/research_directions_shortlist.md`: per-priority/per-question status overlay (✅ continue / ⚠️ narrowed / ❌ rejected / ⏸ deferred), corrected numbers, removed stale side-chain values.
- [x] Overwrote `05-analysis/results/slae_panel/cross_model_disagreement_report.md` with corrected χ1 canonical text (groups, residual ρ/ρ², pooled group means, sidechain mobility, corrected temporal table/examples, non-overlap sensitivity and exploratory lag caveats).
- [x] Corrected `05-analysis/research_directions_agree_disagree.md`: corrected χ1 circular-variance group means; withdrew unsupported "SLAE-only higher χ1/χ2/χ3 width" claim; marked pre-fix raw χ2/χ3 values as pending re-audit; added non-overlap/lag status.
- [x] Updated `REPORT.md` and identical `05-analysis/STATUS_REPORT.md`: replaced outdated R2/R3 H-bond invalid note with corrected all-replica distance-proxy file; refreshed open items and next steps.
- [x] Updated `CONCISE_REPORT.md` rejected/next items; appended correction/takeover record to append-only `05-analysis/discovery_log.md`.
- [x] Re-registered updated manifest-tracked documents after edits (`rcp manifest add`), ran `rcp check`.

## Ready now (CPU/existing data; pick first uncompleted)

- [ ] **P2 corrected side-chain torsional amplitude/occupancy re-audit.** `05-analysis/results/slae_panel/raw_sidechain_rotamer_chi123.csv` (mtime 21:32:55) and the `_mean` χ columns appended in `cross_model_disagreement_with_chi123.csv` predate the χ1 axis-bug fix and must not be cited as corrected. Recompute per-residue time-series circular variance/occupancy for χ1, χ2, χ3 from raw ATLAS R1–R3 with verified mdtraj dihedral indices/time-axis aggregation (same convention as fixed `compute_flexibility_covariates.py` for χ1 as positive control); overwrite canonical outputs (retire misleading `_mean` columns), update `research_directions_agree_disagree.md`/shortlist/report. χ1 corrected covariate already gives group means ENS-only 0.169, SLAE-only 0.179, both-high 0.257, other 0.195.
- [ ] **P2 matched-control reanalysis of ENS-only/SLAE-only groups.** Using corrected per-residue table (`cross_model_disagreement_with_sidechain_mobility.csv`, n=393, groups 20/18/19/336), test whether group signatures (raw sidechain RMSF, RSA, residue type, Cα RMSF, terminal proximity) survive matched controls (residue type/RSA/RMSF) or permutation; report effect sizes with uncertainty. Tier 0 hypothesis-generating only.
- [ ] **P2 systematic DHFR H-bond/contact proxy analysis beyond top residues / group comparison.** Current `dhfr_top_hbond_distance_lifetimes_all_reps.csv` covers 36 DHFR top-residue donor–acceptor pairs with corrected R1–R3 distinct columns (distance ≤3.5 Å proxy, not angle-resolved). Define controlled comparison for SLAE-only/ENS-only groups (occupancy, transient runs, contact rewiring), or extend to RNase/2pu9 only if raw topology cached; keep geometric-proxy caveat.
- [ ] **P2 higher-order backbone geometry for ENS-selective residues + representation-sensitivity/artefact checks.** Test raw collective backbone coordinates (correlated displacements/local strain/higher-order dihedral distributions; not another χ1 mean) against corrected ENS residual for ENS-only examples (DHFR Ile5/Val78/Ile94; 2pu9 Met72/Pro71; plus exposed outliers Arg75/Glu74, RNase Ser32/Ala52). Parallel artefact/sensitivity check where feasible (alternative checkpoint/shuffled encoder if available).
- [ ] **P1/P6 external coverage/benchmark scouting (read-only/network permitted).** Check availability/coverage of NMR S²/relaxation, HDX protection (e.g. Start2Fold) or curated functional/allosteric labels for held-out panel proteins; record accession coverage, construct/tag mismatches and timescale caveats before any claim. Do not download huge data without need.
- [ ] **P1 protocol freeze before expansion.** Versioned definitions for C=(E+A)/2, D=E−A, four descriptive states, lag sign convention, physical tests and metrics; keep G2 lock discipline and open exploration log.
- [ ] **P1 consensus utility (in-sample only).** Compare consensus vs ENS-only/SLAE-only vs raw RMSF/RSA on any available external labels or simulation-QC case (apo/holo/cofactor missing) without claiming predictive validity; three tracks consensus/ENS-selective/SLAE-selective.

## Running / blocked (do not claim results before completion)

- [ ] **DHFR independent MD seed 20271101.** Outdir `05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns`. At 2027-01-01 23:10:20 +08:00 state.csv last row step 33,090,000 / time 66,180 ps = 66.18 ns of 100 ns (65.25 ns at 23:03:40; ≈201 ns/day => roughly 0.93 ns per 400 s); PID 26268 worker + PID 15596 queue running; `done.json` absent; DCD still buffered. Check `state.csv` last row/time and `done.json` status ok. Extrapolated at ≈200 ns/day ETA early morning 2027-01-02 (~03:00–04:00 +08:00), estimate only. Only a complete run with done.json enters frozen validation; never peek at partial trajectory for frozen test.
- [ ] **Frozen DHFR validation trigger.** When complete runs exist, `run_frozen_dhfr_validation.py --runs ...` requires completed run directories in cohort triples of independent seeds and DCD frames >=1000; a single seed is not a cohort. Six queued seeds give at most two cohorts; frozen sign-flip/Holm primary rule needs >=6 independent cohorts all positive (minimum raw p 1/64, Holm .046875 at n=6) or more conditions; fewer/mixed cannot declare frozen-significant confirmation. Report primary three region contrasts (Met20-end windows6–10 minus early/late; FG-core late minus early; Cterm sustained minus early) with effect sizes/CIs; template correlations secondary.
- [ ] **Second condition 1RX7+CHARMM36** prepared/built, not launched; decide later, do not start other new big MD until frozen validation analysis conditions addressed.
- [ ] **Independent-trajectory capture/QC** after seeds complete: verify `done.json` status ok, `production.dcd` nonempty/flushed and frame count compatible with the runner's DCD save interval and the validator's P100 selection; compute raw physical observables per frozen protocol (region φψ replica divergence, contact distance range) only on completed trajectories.

## Reliable corrected core (never cite pre-correction values as current)

- Full residual SLAE×ENSEMBITS Spearman: DHFR +0.274, RNase A +0.390, 2pu9 +0.374; token-adjusted partial +0.274/+0.220/+0.248 (bootstrap 95% CIs exclude 0); window overall +0.195/+0.286/+0.234, 51/51 positive.
- DHFR discovery temporal envelopes (Tier 0 lead only; not independently validated): corrected region residual-z Met20-end22–26 rises≈+2.65 early/mid then declines; FG-core119–123 peaks≈+2.52 late and stays high; C-term142–150 elevated≈+1.7–1.9. Frozen prediction `frozen_predictions/dhfr_time_envelopes_v1.json` unchanged, frozen before validation data (discovery base edcac8c).
- Corrected disagreement groups both-high20/ENS-only18/SLAE-only19/other336; residual ρ +0.274/+0.390/+0.374 (ρ²≈7.5/15.2/14.0%); raw sidechain RMSF ENS-only1.284<other1.402<both-high1.605<SLAE-only1.643 Å pooled, 2pu9 reverses slightly; residual–sidechain ρ SLAE+0.172 vs ENS+0.017.
- Corrected χ1 circular variance: ENS-only0.169, SLAE-only0.179, both-high0.257, other0.195 (not elevated in SLAE-only). Raw rotamer transition rate/DSSP switching not supported as broad explanations.
- Temporal corrected mean|D_t| 0.979/0.954/0.945; persistent counts as `cross_model_temporal_disagreement_summary.json`; non-overlap sensitivity qualitative only; exploratory DHFR lag descriptive ENS→SLAE in Met20-end/C-term, FG no clear lead, post-hoc per-residue candidates selection-biased; no universal SLAE-first priming.
- All-rep Hbond distance proxies: Ile14 N→Thr123 O occupancy≈96.8% mean run≈0.53 ns max22.92 ns; Arg158 N→Gln108 O≈94.1% mean≈0.25 ns; Gly121 N→Val119 O≈39.2% mean≈0.032 ns rapid flicker. Geometric proxies only, DHFR top residues only.
