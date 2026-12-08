#!/usr/bin/env Rscript
# CTCF post-analysis: diagnostics and patient-cluster uncertainty.
# This reads completed output; it DOES NOT process genome-wide SNVs again.
suppressPackageStartupMessages(library(data.table))

OUT_DIR <- "CTCF_trinuc_OE_72samples_ALL_SNV_results"
INPUT <- file.path(OUT_DIR, "CTCF_sample_level_OE.csv")
stopifnot(file.exists(INPUT))
dt <- fread(INPUT)
needed <- c("Sample", "n_snv", "observed", "expected", "oe_ratio")
stopifnot(all(needed %in% names(dt)), !anyDuplicated(dt$Sample))

# Validate ID pattern before inferring a patient ID.
if (!all(grepl("^CSCC_[0-9]+-[A-Za-z0-9]+$", dt$Sample))) {
  stop("Unexpected sample ID pattern: obtain explicit patient identifiers from metadata")
}
dt[, Patient := sub("-.*$", "", Sample)]
stopifnot(nrow(dt) == 72L,
          uniqueN(dt$Patient) == 59L,
          sum(dt[, .N, by = Patient]$N == 2L) == 13L,
          all(is.finite(dt$expected) & dt$expected > 0),
          all(is.finite(dt$observed) & dt$observed >= 0),
          all(is.finite(dt$n_snv) & dt$n_snv > 0))

full_obs <- sum(dt$observed)
full_exp <- sum(dt$expected)
pooled_oe <- full_obs / full_exp
sample_stats <- dt[, .(n_samples = .N, n_enriched = sum(oe_ratio > 1),
                        n_zero_hits = sum(observed == 0),
                        median_oe = median(oe_ratio), mean_oe = mean(oe_ratio))]

# This test is exploratory: the default test does not account for matched patients,
# and expected counts already include SNV burden.
spearman_sample_nominal <- suppressWarnings(cor.test(
  dt$n_snv, dt$oe_ratio, method = "spearman", exact = FALSE))

patient <- dt[, .(n_tumours = .N, observed = sum(observed),
                  expected = sum(expected), n_snv = sum(n_snv)), by = Patient]
patient[, oe_ratio := observed / expected]
patient[, loo_pooled_oe := (full_obs - observed) / (full_exp - expected)]
setorder(patient, Patient)

# Descriptive robustness: leave one entire patient (all associated tumours) out.
loo_range <- range(patient$loo_pooled_oe)

# Patient-cluster bootstrap: resample patients with replacement and keep
# matched samples together. This estimates patient-sampling variability,
# conditional on the observed mutation calls and background model.
set.seed(42)
B <- 2000L
n_patients <- nrow(patient)
bootstrap_oe <- replicate(B, {
  idx <- sample.int(n_patients, n_patients, replace = TRUE)
  sum(patient$observed[idx]) / sum(patient$expected[idx])
})
cluster_ci <- unname(quantile(bootstrap_oe, c(0.025, 0.975)))

# Patient-level correlation is also descriptive; different patients contribute
# different numbers of tumours. It is not a confounder-adjusted model.
spearman_patient_exploratory <- suppressWarnings(cor.test(
  patient$n_snv, patient$oe_ratio, method = "spearman", exact = FALSE))

summary_out <- data.table(
  n_tumours = nrow(dt), n_patients = n_patients,
  n_matched_patients = sum(patient$n_tumours > 1),
  observed_total = full_obs, expected_total = full_exp, pooled_oe = pooled_oe,
  n_samples_enriched = sample_stats$n_enriched,
  sample_median_oe = sample_stats$median_oe,
  sample_spearman_rho = unname(spearman_sample_nominal$estimate),
  sample_spearman_nominal_p = spearman_sample_nominal$p.value,
  patient_spearman_rho = unname(spearman_patient_exploratory$estimate),
  patient_spearman_exploratory_p = spearman_patient_exploratory$p.value,
  patient_loo_min = loo_range[1], patient_loo_max = loo_range[2],
  cluster_bootstrap_percentile_lo = cluster_ci[1],
  cluster_bootstrap_percentile_hi = cluster_ci[2],
  bootstrap_replicates = B
)

fwrite(patient, file.path(OUT_DIR, "CTCF_patient_level_OE_and_LOO.csv"))
fwrite(summary_out, file.path(OUT_DIR, "CTCF_patient_validation_summary.csv"))
#saveRDS(list(summary = summary_out, sample_data = dt, patient_data = patient,
#             sample_spearman = spearman_sample_nominal,
#             patient_spearman = spearman_patient_exploratory,
#             bootstrap_oe = bootstrap_oe),
#        file.path(OUT_DIR, "CTCF_patient_validation_audit.rds"))
print(summary_out)
cat("\nNOTE: Spearman p-values do not demonstrate the absence of TMB confounding.\n")
cat("Cluster bootstrap is a descriptive patient-resampling interval, not a\n")
cat("formal null-model significance test of CTCF mutational enrichment.\n")
