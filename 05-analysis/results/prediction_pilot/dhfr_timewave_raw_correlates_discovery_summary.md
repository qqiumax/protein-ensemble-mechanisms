# DHFR model-derived temporal waves: exploratory concurrent raw regional correlates in discovery data only (goal round 30 overnight)

Date: 2027-01-02. Uses existing corrected discovery data only; 17 overlapping 20 ns windows per region averaged over three replicas for raw metrics; overlapping windows autocorrelated and discovery trajectory already used to define frozen regions. **Tier0 exploratory physical interpretation, not independent validation, not mechanism/causation.** No new MD/model run. Raw contacts are CA minimum/mean distances between frozen regions; phi/psi are raw circular variances within windows.

| Region | Wave | Raw CA RMSF | phi circvar | psi circvar | global RMSD | Rg | contact Met20–Cterm mean | contact Met20–FG mean | contact FG–Cterm mean |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Met20_end | E | -0.471 | -0.120 | -0.034 | -0.490 | -0.637 | -0.490 | -0.569 | NA |
| Met20_end | A | +0.586 | +0.598 | +0.701 | +0.051 | +0.199 | +0.051 | +0.176 | NA |
| Met20_end | C | -0.245 | +0.118 | +0.208 | -0.417 | -0.520 | -0.417 | -0.480 | NA |
| Met20_end | D | -0.652 | -0.297 | -0.233 | -0.544 | -0.713 | -0.544 | -0.615 | NA |
| FG_core | E | +0.419 | +0.471 | +0.439 | +0.728 | +0.789 | NA | +0.767 | -0.507 |
| FG_core | A | -0.221 | +0.235 | +0.201 | -0.137 | -0.194 | NA | -0.270 | +0.113 |
| FG_core | C | +0.365 | +0.534 | +0.478 | +0.767 | +0.809 | NA | +0.760 | -0.507 |
| FG_core | D | +0.478 | +0.466 | +0.431 | +0.713 | +0.806 | NA | +0.767 | -0.534 |
| Cterm | E | +0.456 | +0.353 | +0.262 | +0.608 | +0.480 | +0.608 | NA | -0.292 |
| Cterm | A | +0.931 | +0.723 | +0.860 | +0.890 | +0.939 | +0.890 | NA | -0.667 |
| Cterm | C | +0.826 | +0.581 | +0.716 | +0.902 | +0.828 | +0.902 | NA | -0.600 |
| Cterm | D | -0.105 | -0.012 | -0.228 | +0.044 | -0.172 | +0.044 | NA | +0.348 |

## Reading notes (exploratory only; signs/values must replicate in independent MD)

- **Met20_end:** ENS residual E wave is negatively associated with raw local CA RMSF (−.47), global CA RMSD (−.49), Rg (−.64), Met20-end–Cterm contact distance (−.49) and Met20-end–FG-core distance (−.57); its mid-window elevation occurs while raw global geometry still relatively compact/contacts closer, before the largest late drift. SLAE A in contrast is positively associated with raw local CA RMSF (+.59), phi/psi circular variance (+.60/+.70) and near-zero with global RMSD. C/D carry mixtures. This suggests ENS E residual is not raw mobility amplitude; it captures backbone geometric differences relative to conventional flexibility, whereas SLAE A wave more closely follows local conformational flexibility.
- **FG_core:** later ENS E/C/D elevation is strongly concurrent with global CA RMSD (+.73), Rg (+.79), Met20-end–FG-core separation (+.77) and negatively with FG-core–Cterm contact mean (−.51); raw local flexibility/phi−psi also positive (+.42/+.47/+.44 for E). Could reflect genuine late loop remodeling, but raw global drift is a strong inseparable concurrent correlate in discovery; cannot attribute to mechanism.
- **Cterm:** SLAE A wave correlates very strongly with raw Cterm CA RMSF (+.93), phi/psi circvar (+.72/+.86), global RMSD (+.89), Rg (+.94) and Met20–Cterm separation (+.89). ENS E only moderately (+.46/+.61), so Cterm A wave is largely a representation-specific smooth correlate of raw local flexibility/global drift; C blends both.
- **Implications:** temporal waves have interpretable physical correlates but are not one phenomenon: ENS residual waves (especially Met20) are not reducible to raw flexibility and may be representation-sensitive local backbone geometry; SLAE A waves track conventional local mobility/global drift more closely. These discovery signs provide hypotheses for the frozen independent validator physical correlations; only independent MD can test whether patterns replicate and are not shared drift artifacts. Do not call mechanism or predictor from this table.
