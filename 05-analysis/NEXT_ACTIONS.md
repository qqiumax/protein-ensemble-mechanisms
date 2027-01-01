# NEXT ACTIONS — automatic continuation entry point

Updated: 2027-01-01T23:24+08:00 (after goal round 2 matched-control reanalysis; push every batch to origin/main).

## Protocol

Read this file and `.dsh/continuation_state.json` before acting on every goal round. Order: unfinished promises -> ready_now -> blocked_on. MD running is not a reason to skip ready CPU analyses. Before waiting, reconcile the previous round. Never cite superseded values as current.

**Batch rule:** finish a coherent batch (analysis + overwrite canonical output path + verify + update state/report + commit/push) before ending the round. Rebuilt outputs overwrite the canonical filename; do not leave `_corrected`, `_v2`, or pilot duplicates beside stale canonical files. **Push to remote every batch.**

**Write scope:** analysis/verification scripts may write project outputs as the Lead; validation subagents are read-only and never call `sci_viz_*`.

## Done

### Round 2027-01-01 takeover (earlier)
- [x] Refreshed `05-analysis/research_directions_shortlist.md` status overlay; overwrote `cross_model_disagreement_report.md`; corrected `research_directions_agree_disagree.md`; synced `REPORT.md`/`STATUS_REPORT.md`/`CONCISE_REPORT.md`; appended `discovery_log.md`; re-registered manifest; commit `49f5c2c`.

### Goal round 1 — corrected side-chain torsional amplitude/occupancy re-audit (2027-01-01)
- [x] Wrote `05-analysis/scripts/audit_sidechain_torsions.py`: raw ATLAS v2 `*_prod_R{1,2,3}_fit.xtc` for `3dau_A`,`7rsa_A`,`2pu9_A`, identical P100 frames (1..100 ns nearest saved), mdtraj 1.11.2 `compute_chi1/2/3`, per-replica per-residue circular variance `1-|mean_t exp(iθ_t)|` averaged over R1–R3; rotamer wells g+[0,120)/trans[120,240)/g−[240,360), dominant occupancy, normalized entropy.
- [x] Positive control: recomputed χ1 per-replica CV matches corrected `conventional_covariates` R1–R3 max abs diff 4.77e-7 (float32 precision); merged mean vs corrected `chi1_circvar` max abs diff 1.79e-7.
- [x] Overwrote canonical `raw_sidechain_rotamer_chi123.csv` and the appended χ columns of `cross_model_disagreement_with_chi123.csv` with corrected values; wrote `raw_sidechain_rotamer_chi123.provenance.json`, clean `raw_sidechain_rotamer_chi123.audit.log`.
- [x] Wrote `05-analysis/scripts/summarize_sidechain_torsions.py`; produced `sidechain_torsion_audit_summary.json` and `sidechain_torsion_audit.md` (group means, medians, bootstrap CIs B=20000 seed20271101, Spearman correlations, per-protein means).
- [x] Updated `research_directions_agree_disagree.md`, `research_directions_shortlist.md`, `cross_model_disagreement_report.md`, `REPORT.md`/`STATUS_REPORT.md`, `CONCISE_REPORT.md`, `discovery_log.md`; manifest re-registered; commit/push.

### Goal round 2 — matched-control / permutation / covariate-adjusted reanalysis (2027-01-01, completed)
- [x] Wrote `05-analysis/scripts/matched_control_reanalysis.py` and ran deterministic B=20000 seed20271101 analysis on corrected canonical `cross_model_disagreement_with_chi123.csv` (n393). Outputs `matched_control_reanalysis.md` (140 lines), `matched_control_reanalysis.json`, `matched_control_reanalysis.log`.
- [x] Raw signatures: unadjusted vs other + within-protein permutation p; OLS HC3 adjusted for protein/residue-type fixed effects + other raw covariates; nearest-neighbour matched controls (same protein exact residue type, other covariates) + all same-type controls. Charged composition Fisher/permutation; terminal count.
- [x] Key results: ENS-only raw quiet-sidechain/RSA/CA signature not robust (matched sidechain RMSF +0.028 [−0.093,+0.160]; adjusted −0.068 [−0.161,+0.026] p=.156). SLAE-only sidechain RMSF estimator-dependent (matched +0.311 [+0.068,+0.602]; all same-type +0.204 [−0.074,+0.557]; adjusted +0.122 [−0.026,+0.270] p=.105); RSA excess collapses adjusted; nominal charged enrichment 9/19 vs77/336 OR3.03 p=.0249 perm p=.0262 uncorrected. All 6 termini other; selective all non-terminal.
- [x] Torsions: SLAE-only χ2 amplitude sequential OLS +0.120→+0.102(type)→+0.092(+RSA,CA)→+0.043 [−0.035,+0.121] p=.280 (+raw sidechain RMSF)→+0.051(+chi1); χ2 entropy +0.122→+0.094→+0.086→+0.033 [−0.060,+0.126]; χ3 null after residue-type adjustment. Nearest matched SLAE-only χ2 amplitude/entropy higher (+0.162 [+0.051,+0.278]; +0.169 [+0.053,+0.292]) but controls remain ≈0.23 Å less mobile, incomplete balance. Verdict: weak longer-torsion signal NOT established beyond conventional covariates; ENS-only no positive torsion excess.
- [x] Updated agree_disagree, shortlist, disagreement report section8, REPORT/STATUS_REPORT, CONCISE_REPORT, discovery_log, manifest; commit/push.

## Ready now (CPU/existing data; pick first uncompleted)

- [ ] **P2 systematic DHFR H-bond/contact proxy analysis beyond top residues / group comparison.** Current `dhfr_top_hbond_distance_lifetimes_all_reps.csv` covers 36 DHFR top-residue donor–acceptor pairs with corrected R1–R3 distinct columns (distance ≤3.5 Å proxy, not angle-resolved). Define controlled comparison for SLAE-only/ENS-only groups (occupancy, transient runs, contact rewiring), or extend to RNase/2pu9 only if raw topology cached; keep geometric-proxy caveat.
- [ ] **P2 higher-order backbone geometry for ENS-selective residues + representation-sensitivity/artefact checks.** Test raw collective backbone coordinates (correlated displacements/local strain/higher-order dihedral distributions; not another χ1 mean) against corrected ENS residual for ENS-only examples (DHFR Ile5/Val78/Ile94; 2pu9 Met72/Pro71; plus exposed outliers Arg75/Glu74, RNase Ser32/Ala52). Parallel artefact/sensitivity check where feasible (alternative checkpoint/shuffled encoder if available).
- [ ] **P1/P6 external coverage/benchmark scouting (read-only/network permitted).** Check availability/coverage of NMR S²/relaxation, HDX protection (e.g. Start2Fold) or curated functional/allosteric labels for held-out panel proteins; record accession coverage, construct/tag mismatches and timescale caveats before any claim. Do not download huge data without need.
- [ ] **P1 protocol freeze before expansion.** Versioned definitions for C=(E+A)/2, D=E−A, four descriptive states, lag sign convention, physical tests and metrics; keep G2 lock discipline and open exploration log.
- [ ] **P1 consensus utility (in-sample only).** Compare consensus vs ENS-only/SLAE-only vs raw RMSF/RSA on any available external labels or simulation-QC case (apo/holo/cofactor missing) without claiming predictive validity; three tracks consensus/ENS-selective/SLAE-selective.

## Running / blocked (do not claim results before completion)

- [ ] **DHFR independent MD seed 20271101.** Outdir `05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns`. Check `state.csv` last row/time and `done.json` status ok. At 2027-01-01 23:23:24 +08:00 state.csv last row step 33,945,000 / time 67,890 ps = 67.89 ns of 100 ns; PID 26268 worker + PID 15596 queue running; `done.json` absent; DCD buffered. ≈201 ns/day, extrapolated ETA early morning 2027-01-02 (~03:10–03:15 +08:00) estimate only. Only a complete run with done.json enters frozen validation; never evaluate partial trajectory.
- [ ] **Frozen DHFR validation trigger.** `run_frozen_dhfr_validation.py --runs ...` requires completed run directories in cohort triples of independent seeds and DCD frames >=1000; a single seed is not a cohort. Six queued seeds give at most two cohorts; frozen sign-flip/Holm primary rule needs >=6 independent cohorts all positive (minimum raw p 1/64, Holm .046875 at n=6) or more conditions; fewer/mixed cannot declare frozen-significant confirmation. Three region contrasts: Met20_end (mean windows6–10 minus .5*(w1–3 + w14–17)), FG_core (mean w9–17 minus w1–6), Cterm (mean w5–17 minus w1–3); discovery values 1.677/2.272/1.383; template correlations secondary.
- [ ] **Second condition 1RX7+CHARMM36** prepared/built, not launched; decide later, do not start other new big MD until frozen validation analysis conditions addressed.
- [ ] **Independent-trajectory capture/QC** after seeds complete: verify `done.json` status ok, `production.dcd` nonempty/flushed and frame count compatible with runner save interval and validator P100 selection; compute raw physical observables per frozen protocol only on completed trajectories.

## Reliable corrected core (never cite pre-correction values as current)

- Full residual SLAE×ENSEMBITS Spearman: DHFR +0.274, RNase A +0.390, 2pu9 +0.374; token-adjusted partial +0.274/+0.220/+0.248 (bootstrap 95% CIs exclude 0); window overall +0.195/+0.286/+0.234, 51/51 positive.
- DHFR discovery temporal envelopes (Tier 0 lead only; not independently validated): corrected region residual-z Met20-end22–26 rises≈+2.65 early/mid then declines; FG-core119–123 peaks≈+2.52 late and stays high; C-term142–150 elevated≈+1.7–1.9. Frozen prediction `frozen_predictions/dhfr_time_envelopes_v1.json` unchanged (frozen 14:55 before validation data; discovery base edcac8c). MD running is for this frozen DHFR time-envelope hypothesis only.
- Corrected disagreement groups both-high20/ENS-only18/SLAE-only19/other336; residual ρ +0.274/+0.390/+0.374 (ρ²≈7.5/15.2/14.0%); raw sidechain RMSF ENS-only1.284<other1.402<both-high1.605<SLAE-only1.643 Å pooled, 2pu9 reverses slightly; residual–sidechain ρ SLAE+0.172 vs ENS+0.017.
- Corrected χ1 circular variance: ENS-only0.169, SLAE-only0.179, both-high0.257, other0.195 (not elevated in SLAE-only). Raw rotamer transition rate/DSSP switching not supported as broad explanations.
- **Corrected χ2/χ3 amplitude/occupancy (new, Tier0 descriptive only):** χ2 circvar ENS-only0.311(n13)/SLAE-only0.440(n15)/both-high0.444(n12)/other0.317(n207); χ3 0.470(n4)/0.722(n9)/0.590(n5)/0.585(n80). Entropy χ2 0.464/0.610/0.637/0.485; χ3 0.586/0.859/0.792/0.749. Weak pooled SLAE-only wider/more even longer torsions; CIs for amplitude diffs include zero, both-high equally high χ2, DHFR reverses χ2, RNase drives pooled elevation, χ3 n tiny, residual correlations weak (χ2 ENS−0.021/SLAE+0.141; χ3−0.176/+0.063), raw torsions track sidechain RMSF/RSA. Round2 matched-control/covariate-adjusted reanalysis largely explains this by residue type/protein/exposure/raw sidechain mobility (sequential OLS SLAE-only χ2 amplitude drops to +0.043 [−0.035,+0.121] p=.28 after sidechain RMSF; matched χ2 positive but controls still ≈0.23 Å less mobile); NOT established beyond conventional covariates, Tier0 only.
- Temporal corrected mean|D_t| 0.979/0.954/0.945; non-overlap sensitivity qualitative only; exploratory DHFR lag descriptive ENS→SLAE in Met20-end/C-term, FG no clear lead, post-hoc per-residue candidates selection-biased; no universal SLAE-first priming.
- All-rep Hbond distance proxies: Ile14 N→Thr123 O occupancy≈96.8% mean run≈0.53 ns max22.92 ns; Arg158 N→Gln108 O≈94.1% mean≈0.25 ns; Gly121 N→Val119 O≈39.2% mean≈0.032 ns rapid flicker. Geometric proxies only, DHFR top residues only.
