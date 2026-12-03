# Run this file with Source in RStudio or with Rscript run_simulated_heterogeneity_en.R.
# This script regenerates the simulated dataset and runs the formal heterogeneity analysis.

# Find the script path in the call stack when sourced, or in --file when run with Rscript.
script_path <- NULL
for (frame in rev(sys.frames())) {
  if (!is.null(frame$ofile)) {
    script_path <- frame$ofile
    break
  }
}
if (is.null(script_path)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  file_arg <- setdiff(file_arg, "--file=-")
  if (length(file_arg)) script_path <- sub("^--file=", "", file_arg[1L])
}
script_dir <- if (is.null(script_path)) getwd() else dirname(normalizePath(script_path))
source(file.path(script_dir, "pipeline_en.R"))

# Usage: simulated_raw <- simulate_heterogeneity_data().
# Each joint stratum has n_per_arm participants per arm. The default gives 25 * 90 = 2250 rows.
# Draw W1 and W2 uniformly within each stratum. Each arm uses its own fixed grid for S.
# Treatment S values are generally higher and span the control range. The treatment effect on Y varies with W1 and W2.
simulate_heterogeneity_data <- function(n_per_arm = 45L) {
  check_count(n_per_arm, "n_per_arm", minimum = 20L)
  cells <- expand.grid(w1_lower = 0:4, w2_lower = 0:4)
  cell_n <- 2L * n_per_arm
  z <- rep(0:1, each = n_per_arm)
  s0 <- seq(0.05, 0.95, length.out = n_per_arm)
  s1 <- seq(0, 1, length.out = n_per_arm)^0.8
  s <- c(s0, s1)

  raw <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    w1 <- cells$w1_lower[i] + runif(cell_n)
    w2 <- cells$w2_lower[i] + runif(cell_n)
    y <- 2 * s + 0.10 * w1 + 0.10 * w2 +
      z * (0.30 + 0.10 * w1 + 0.08 * w2) + rnorm(cell_n, sd = 0.02)
    data.frame(Y = y, Z = z, S = s, W1 = w1, W2 = w2)
  }))
  # Set the W endpoints so that the pipeline's equal-width cut points align with the simulated strata.
  raw$W1[which.min(raw$W1)] <- 0
  raw$W2[which.min(raw$W2)] <- 0
  raw$W1[which.max(raw$W1)] <- 5
  raw$W2[which.max(raw$W2)] <- 5
  raw
}

set.seed(10093)
simulated_raw <- simulate_heterogeneity_data()
simulated_analysis <- read_analysis_data(
  simulated_raw, y = "Y", z = "Z", s = "S", w = c("W1", "W2"),
  y_direction = "higher", s_direction = "higher"
)

cat("\n[Simulated data] Data overview\n")
simulated_quicklook <- quicklook(simulated_analysis, statistic = TRUE, draw = interactive())

cat("\n[Simulated data] Overall PTE\n")
set.seed(10095)
simulated_pte <- PTE_estimate(simulated_analysis, alpha = 0.05, B = 999L)
print(simulated_pte$estimates, row.names = FALSE)

cat("\n[Simulated data] Stratified C1–C4 checks and formal analysis screening\n")
set.seed(10094)
simulated_checks <- check_assumptions(simulated_analysis, alpha = 0.05, B = 999L)
print(simulated_checks$summary)
simulated_gate <- heterogeneity_gate(simulated_checks)
print(simulated_gate)
if (!simulated_gate$eligible) {
  stop(paste("The simulated data did not pass screening for formal analysis.",
             paste(simulated_gate$reasons, collapse = " / ")),
       call. = FALSE)
}

cat("\n[Simulated data] Formal heterogeneity analysis with estimates, intervals, and omnibus tests\n")
set.seed(10096)
simulated_heterogeneity <- heterogeneity_analysis(
  simulated_analysis, checks = simulated_checks, exploratory = FALSE,
  type = "both", variance = TRUE, test = TRUE
)
cat(simulated_heterogeneity$status, "\n")

# Both methods report the two effects, PTE, and percentile PTE intervals on the same W grid.
simulated_grid <- simulated_heterogeneity$fit$return.grid
print(simulated_grid[c("W1", "W2", "delta", "delta.s", "R.s", "R.s.lower", "R.s.upper",
                       "delta.two.step", "delta.s.two.step", "R.s.two.step",
                       "R.s.lower.two.step", "R.s.upper.two.step")], digits = 5L, row.names = FALSE)
simulated_tests <- data.frame(
  method = c("Parametric F-test", "Two-stage omnibus test"),
  p_value = as.numeric(simulated_heterogeneity$fit$pval)
)
cat("\n[Simulated data] Omnibus heterogeneity tests\n")
print(simulated_tests, row.names = FALSE)
