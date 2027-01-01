# Frozen predictions

`dhfr_time_envelopes_v1.json` fixes the DHFR temporal-wave prediction discovered on ATLAS `3dau_A` R1–R3. It was written before any independent validation trajectories were generated or acquired for this test. The discovery trajectories remain discovery-only and are never counted as validation.

The freeze includes: primary continuous-latent readout, window and residualization definitions, three regions, three quantitative temporal contrasts, discovery template values, independent-cohort design requirements, sign-flip/Holm primary criterion, raw physical correlates, negative controls and downgrade rules.

The rDET ↔ `BW_z` association is explicitly excluded from confirmatory evidence because both are derived from the same encoder. More same-data random seeds, window lengths or a different protein's different temporal pattern do not validate this DHFR prediction.

Validation data are not yet available. Until they are, this file is a timestamped hypothesis specification, not evidence that the prediction is true.
