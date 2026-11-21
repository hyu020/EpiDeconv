Platform-stratified development recommendation priors
====================================================

frozen_recommender_model.rds is loaded with:
  load_frozen_recommender()

The bundled model is rebuilt deterministically from
configuration_development_metrics.tsv via calibrate_configuration_recommender().
Rows summarize macro-RMSE across reference and solver combinations in five
public development cohorts: GSE167998, GSE182379, GSE77797, GSE127824, and
GSE180970 (180 configuration-context rows in total). Broad and fine-resolution
views from one cohort are treated as distinct analytical resolutions rather than
independent cohorts.

The summary contains no sample-level measurements or clinical records. Locked
external evaluation cohorts (GSE110554, GSE112618, GSE180683, and HCV59) do not
contribute to any ranking or ensemble weight. EPICv2 requests may use the
explicitly labelled EPICv1 proxy; unmatched known platforms rely on
outcome-blind diagnostics rather than borrowing an unmatched platform prior.
References and optional upstream packages are supplied separately under their
providers' licences.

Source: EpiDeconvHub development benchmarks, version 0.6.0.
