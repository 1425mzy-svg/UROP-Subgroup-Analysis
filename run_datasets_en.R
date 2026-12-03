# Run this file with Source in RStudio or with Rscript run_datasets_en.R.
# Add one section per dataset below. Shared analysis functions live in pipeline_en.R.

# source() provides the path in ofile. Rscript passes the script path through --file.
script_path <- if (sys.nframe() > 0L) sys.frame(1L)$ofile else NULL
if (is.null(script_path)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) script_path <- sub("^--file=", "", file_arg[1L])
}
script_dir <- if (is.null(script_path)) getwd() else dirname(normalizePath(script_path))
source(file.path(script_dir, "pipeline_en.R"))

# Usage: reference <- tutorial_pte_with_w(jobs_analysis).
# The Tutorial Section 4.4 parametric model for multiple W columns provides Delta(w) and Delta_S(w).
# Average both effects over the empirical control-arm W distribution before forming the ratio.
# Both cohetsurr parametric effects are linear in W, so evaluating them at the control-arm mean W
# gives the same result as evaluating them for each control participant and averaging.
tutorial_pte_with_w <- function(analysis_data) {
  w <- w_columns(analysis_data)
  if (length(w) < 2L) stop("This Tutorial comparison requires at least two W columns.", call. = FALSE)
  control_w <- analysis_data[analysis_data$Z == 0, w, drop = FALSE]
  w_grid <- matrix(colMeans(control_w), nrow = 1L, dimnames = list(NULL, w))
  reference <- heterogeneity_analysis(
    analysis_data, exploratory = TRUE, type = "model",
    W.grid = w_grid, variance = FALSE, test = FALSE
  )
  # return.grid has one row. Extract scalars for the overall PTE comparison.
  as.list(vapply(reference$fit$return.grid[c("delta", "delta.s", "R.s")],
                 as.numeric, numeric(1L)))
}

# Usage: compare_pte_with_w(jobs_pte, jobs_reference).
# The Pipeline uses the observed difference in arm means for Delta. The Tutorial uses model estimates
# standardized to control-arm W. Both Delta_S estimates target the same control-arm W distribution.
compare_pte_with_w <- function(pte, reference) {
  result <- data.frame(
    quantity = pte$estimates$quantity,
    pipeline_observed_delta = pte$estimates$estimate,
    tutorial_control_W = unlist(reference[c("delta", "delta.s", "R.s")], use.names = FALSE)
  )
  result$difference <- result$pipeline_observed_delta - result$tutorial_control_W
  result
}

# Usage: jobs_heterogeneity <- run_dataset_heterogeneity(jobs_analysis, jobs_checks).
# Reuse the C1–C4 checks. If screening criteria are unmet, run an exploratory analysis and report why.
# Both models report estimates at combinations of the 20th, 50th, and 80th percentiles of W.
run_dataset_heterogeneity <- function(analysis_data, checks) {
  gate <- heterogeneity_gate(checks)
  result <- heterogeneity_analysis(
    analysis_data, checks = checks, exploratory = !gate$eligible,
    type = "both", variance = TRUE, test = TRUE
  )
  cat(result$status, "\n")
  if (!gate$eligible) {
    cat("Formal analysis screening results\n")
    writeLines(paste("-", gate$reasons))
  }

  # Print effects, PTE, and its intervals. The full grid and variances remain in result$fit.
  columns <- c(w_columns(analysis_data), "delta", "delta.s", "R.s", "R.s.lower", "R.s.upper",
               "delta.two.step", "delta.s.two.step", "R.s.two.step",
               "R.s.lower.two.step", "R.s.upper.two.step")
  print(result$fit$return.grid[columns], digits = 5L, row.names = FALSE)
  cat("Omnibus heterogeneity tests\n")
  tests <- data.frame(method = c("Parametric F-test", "Two-stage omnibus test"),
                      p_value = as.numeric(result$fit$pval))
  print(tests, row.names = FALSE)
  invisible(result)
}

# Dataset 1: Rsurrogate::d_example ---------------------------------------------
# Use the Tutorial's first surrogate, s0.a/s1.a. Z is 0 for control and 1 for treatment.
data("d_example", package = "Rsurrogate")
d_example_raw <- with(d_example, data.frame(
  Y = c(y0, y1),
  Z = rep(0:1, times = c(length(y0), length(y1))),
  S = c(s0.a, s1.a)
))

# Pass the packaged data frame directly to read_analysis_data() for cleaning and validation.
# This example has no baseline covariates, so use w = character() and run C1–C4 in one pooled stratum.
d_example_analysis <- read_analysis_data(
  d_example_raw, y = "Y", z = "Z", s = "S", w = character(),
  y_direction = "higher", s_direction = "higher"
)

cat("\n[d_example] Data overview\n")
# Plot in interactive sessions. Print Spearman statistics in command-line sessions.
d_example_quicklook <- quicklook(d_example_analysis, statistic = TRUE, draw = interactive())

cat("\n[d_example] Overall PTE\n")
set.seed(1)
d_example_pte <- PTE_estimate(d_example_analysis, alpha = 0.05, B = 999L)
print(d_example_pte$estimates, row.names = FALSE)

# Compare all three point estimates with the Tutorial's linear model and retain the differences.
d_example_reference <- with(d_example, Rsurrogate::R.s.estimate(
  sone = s1.a, szero = s0.a, yone = y1, yzero = y0, type = "model"
))
d_example_comparison <- data.frame(
  quantity = d_example_pte$estimates$quantity,
  pipeline = d_example_pte$estimates$estimate,
  tutorial = unlist(d_example_reference[c("delta", "delta.s", "R.s")], use.names = FALSE)
)
d_example_comparison$difference <- d_example_comparison$pipeline - d_example_comparison$tutorial
print(d_example_comparison, row.names = FALSE)

cat("\n[d_example] C1–C4 assumption checks\n")
set.seed(5)
d_example_checks <- check_assumptions(d_example_analysis, alpha = 0.05, B = 999L)
print(d_example_checks$summary)
# Per-stratum results: d_example_checks$robust$C2$by_layer
# Naive diagnostic: d_example_checks$naive$C2$by_layer
# This dataset has no baseline W, so the workflow ends with the pooled checks.

# Dataset 2: mediation::jobs ---------------------------------------------------
data("jobs", package = "mediation")
jobs_raw <- with(jobs,data.frame(
  Y=jobs$depress2,
  Z=jobs$treat,
  S=jobs$job_seek,
  W1=jobs$depress1,
  W2=jobs$econ_hard
))

jobs_analysis <- read_analysis_data(
  jobs_raw, y = "Y", z = "Z", s = "S", w = c("W1","W2"),
  y_direction = "lower", s_direction = "higher"
)

jobs_quicklook <- quicklook(jobs_analysis, statistic = TRUE, draw = interactive())

set.seed(10086)
jobs_pte <- PTE_estimate(jobs_analysis, alpha = 0.05, B = 999L)
print(jobs_pte$estimates, row.names = FALSE)

cat("\n[JOBS] Tutorial comparison standardized to control-arm W\n")
jobs_reference <- tutorial_pte_with_w(jobs_analysis)
jobs_comparison <- compare_pte_with_w(jobs_pte, jobs_reference)
print(jobs_comparison, row.names = FALSE)

cat("\n[JOBS] C1–C4 checks by baseline depression and economic hardship\n")
# Split each W column into five equal-width intervals. Formal C1 needs at least 20 treated participants per stratum.
# C2–C4 need at least 20 per arm per stratum. Adjust valid p-values separately for each of C1–C3 using Holm's method.
set.seed(10088)
jobs_checks <- check_assumptions(jobs_analysis, alpha = 0.05, B = 999L, min_arm_n = 20L)
print(jobs_checks$summary)
# Per-stratum results: jobs_checks$robust$C1$by_layer and jobs_checks$C4$by_layer.

cat("\n[JOBS] Heterogeneity by baseline depression and economic hardship\n")
# W1 is the baseline depression score, and W2 is economic hardship.
set.seed(10090)
jobs_heterogeneity <- run_dataset_heterogeneity(jobs_analysis, jobs_checks)

# Dataset 3: speff2trial::ACTG175 ----------------------------------------------
require_analysis_package("speff2trial")
data("ACTG175", package = "speff2trial")

actg175_raw <- subset(ACTG175, arms %in% c(0, 1))

actg175_analysis <- read_analysis_data(
  actg175_raw,
  y = "cd496", z = "arms", s = "cd420",
  w = c("age", "cd40"),
  y_direction = "higher", s_direction = "higher"
)

actg175_quicklook <- quicklook(actg175_analysis, statistic = TRUE, draw = interactive())

set.seed(10087)
actg175_pte <- PTE_estimate(actg175_analysis, alpha = 0.05, B = 999L)
print(actg175_pte$estimates, row.names = FALSE)

cat("\n[ACTG175] Tutorial comparison standardized to control-arm W\n")
actg175_reference <- tutorial_pte_with_w(actg175_analysis)
actg175_comparison <- compare_pte_with_w(actg175_pte, actg175_reference)
print(actg175_comparison, row.names = FALSE)

cat("\n[ACTG175] C1–C4 checks by baseline age and CD4 count\n")
# Use complete cases from these two arms with the same stratification, minimum counts, and adjustment.
set.seed(10089)
actg175_checks <- check_assumptions(actg175_analysis, alpha = 0.05, B = 999L, min_arm_n = 20L)
print(actg175_checks$summary)
# Per-stratum results: actg175_checks$robust$C3$by_layer and actg175_checks$C4$by_layer.

cat("\n[ACTG175] Heterogeneity by baseline age and CD4 count\n")
set.seed(10091)
actg175_heterogeneity <- run_dataset_heterogeneity(actg175_analysis, actg175_checks)

# Dataset 4: Simulated data ----------------------------------------------------
# Run this standalone script directly to reproduce only the formal analysis example.
source(file.path(script_dir, "run_simulated_heterogeneity_en.R"), local = TRUE)
