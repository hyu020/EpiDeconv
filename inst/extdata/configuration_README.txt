Platform-stratified configuration priors
======================================

configuration_model_v0.5.rds is loaded with:
  load_frozen_recommender("configuration")

The model is derived from configuration_development_metrics.tsv using
calibrate_configuration_recommender(). Rows summarize macro-RMSE for reference
and solver combinations in five public development cohorts: GSE167998,
GSE182379, GSE77797, GSE127824 and GSE180970. Broad and fine-resolution views
from one cohort are not independent cohorts. Each context averages the available
finite configuration errors across its contributing development rows.

The summary contains no sample-level measurements or clinical records. External
evaluation cohorts GSE110554, GSE112618, GSE180683 and HCV59 do not contribute to
these priors. EPICv2 requests may use the explicitly labelled EPICv1 proxy;
unmatched known platforms use diagnostics without an unmatched error prior.
References and optional upstream algorithms must be supplied separately. A prior
does not certify accuracy in a new tissue, preprocessing pipeline or population.

Source: EpiDeconvHub development benchmarks, version 0.5.0 (2026-11-20).
The original method-only model remains the default of load_frozen_recommender().
