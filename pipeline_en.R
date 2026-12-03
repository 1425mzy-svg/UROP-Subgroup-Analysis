# Step 1: Install and load Rsurrogate -----------------------------------------

# requireNamespace() checks whether the package is available. quietly = TRUE suppresses messages.
if (!requireNamespace("Rsurrogate", quietly = TRUE)) {
  # install.packages() installs the missing package from CRAN.
  install.packages("Rsurrogate", repos = "https://cloud.r-project.org")
}

# library() loads the package so its functions, such as R.s.estimate(), are available.
library(Rsurrogate)

# Step 2: Prepare analysis data -----------------------------------------------

# Usage: analysis_data <- read_analysis_data("trial.csv", y = "outcome",
#   z = "arm", s = "marker", w = c("age", "baseline"), y_direction = "lower",
#   s_direction = "higher", control = "placebo", treatment = "active")
# path accepts a CSV path or an existing data frame. y, z, s, and w name the input columns.
# Set directions according to the study definitions. "lower" means lower values are better.
# control and treatment are the input arm labels and default to 0 and 1, respectively.
# Returns a data frame with Y, Z, S, and W columns. Original column names are in attr(..., "audit").
# Use w = character() for the Tutorial comparison without W. W must be continuous and numeric.
read_analysis_data <- function(path, y, z, s, w, y_direction, s_direction,
                               control = 0, treatment = 1) {
  y_direction <- match.arg(y_direction, c("higher", "lower"))
  s_direction <- match.arg(s_direction, c("higher", "lower"))
  stopifnot(is.character(w), length(y) == 1L, length(z) == 1L, length(s) == 1L)
  columns <- c(y, z, s, w)
  # read.csv() preserves the column names, trims unquoted fields, and recognizes missing values.
  missing_codes <- c("", "NA", "NaN")
  input <- if (is.data.frame(path)) {
    as.data.frame(path)
  } else {
    stopifnot(is.character(path), length(path) == 1L, !is.na(path))
    read.csv(path, check.names = FALSE, colClasses = "character",
             na.strings = missing_codes, strip.white = TRUE)
  }
  if (!is.character(columns) || anyNA(columns) || any(!nzchar(columns)) ||
      anyDuplicated(columns) || anyDuplicated(names(input)) ||
      any(!columns %in% names(input))) {
    stop("Specify existing, distinct columns for Y, Z, S, and each W.", call. = FALSE)
  }

  # arm preserves text labels such as 01. Numeric conversion applies separately to Y, S, and W.
  labels <- trimws(as.character(c(control, treatment)))
  if (length(control) != 1L || length(treatment) != 1L ||
      anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Specify two distinct, nonempty arm labels.", call. = FALSE)
  }
  selected <- input[columns]
  if (!all(vapply(selected, function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
    stop("Analysis columns must be one-dimensional vectors.", call. = FALSE)
  }
  arm <- trimws(as.character(selected[[z]]))
  arm[arm %in% missing_codes] <- NA_character_
  if (any(!is.na(arm) & !arm %in% labels)) {
    stop("The treatment column contains labels outside the specified control and treatment arms.", call. = FALSE)
  }
  selected[[z]] <- match(arm, labels) - 1L
  for (column in c(y, s, w)) {
    raw <- selected[[column]]
    # Preserve the precision of numeric columns and parse character or factor columns by their labels.
    if (is.numeric(raw) && !is.complex(raw)) {
      values <- as.numeric(raw)
    } else {
      raw <- trimws(as.character(raw))
      raw[raw %in% missing_codes] <- NA_character_
      values <- suppressWarnings(as.numeric(raw))
      if (any(is.na(values) & !is.na(raw))) {
        stop(sprintf("Column %s contains values that cannot be converted to numbers.", column), call. = FALSE)
      }
    }
    values[!is.finite(values)] <- NA_real_
    selected[[column]] <- values
  }

  # complete.cases() checks the selected analysis columns. Each arm must retain at least one row.
  keep <- complete.cases(selected)
  analysis_data <- selected[keep, , drop = FALSE]
  names(analysis_data) <- make.names(c("Y", "Z", "S", w), unique = TRUE)
  rownames(analysis_data) <- NULL
  validate_analysis_data(analysis_data)

  # As with Y_good in Jobs_new.R, the outcome definition determines the direction.
  if (y_direction == "lower") analysis_data$Y <- -analysis_data$Y
  if (s_direction == "lower") analysis_data$S <- -analysis_data$S
  attr(analysis_data, "audit") <- list(
    input_n = nrow(input), analysis_n = nrow(analysis_data), dropped_n = sum(!keep),
    missing_by_column = colSums(is.na(selected)), column_mapping = setNames(columns, names(analysis_data)),
    labels = setNames(labels, c("control", "treatment")),
    y_direction = y_direction, s_direction = s_direction
  )
  message(sprintf("Retained %d of %d rows. Excluded %d rows.", sum(keep), length(keep), sum(!keep)))
  analysis_data
}

# Usage: validate_analysis_data(analysis_data). The downstream helpers share this input contract.
# data is the cleaned data frame. All columns other than Y, Z, and S are treated as W.
validate_analysis_data <- function(data) {
  if (!is.data.frame(data) || !all(c("Y", "Z", "S") %in% names(data)) ||
      anyDuplicated(names(data)) || !nrow(data)) {
    stop("analysis_data must be a nonempty data frame containing Y, Z, and S.", call. = FALSE)
  }
  if (!all(vapply(data, function(x) is.numeric(x) && is.null(dim(x)) &&
                  all(is.finite(x)), logical(1)))) {
    stop("Every column in analysis_data must be a finite numeric vector.", call. = FALSE)
  }
  if (!setequal(unique(data$Z), c(0, 1))) {
    stop("After cleaning, Z must contain both control (0) and treatment (1).", call. = FALSE)
  }
  invisible(data)
}

# Usage: w_columns(analysis_data). Returns the baseline covariate names for modeling and stratification.
w_columns <- function(data) setdiff(names(data), c("Y", "Z", "S"))

# Usage: arm_rows(analysis_data). which() returns the row indices for each arm.
arm_rows <- function(data) {
  list(control = which(data$Z == 0), treatment = which(data$Z == 1))
}

# Usage: check_alpha(0.05) or check_count(999, "B", 2).
# value must be a single integer and minimum is its lower bound. Validate before running long calculations.
check_alpha <- function(alpha) {
  stopifnot(is.numeric(alpha), length(alpha) == 1L, is.finite(alpha),
            alpha > 0, alpha < 1)
}

check_count <- function(value, name, minimum = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < minimum || value != floor(value) || value > .Machine$integer.max) {
    stop(sprintf("%s must be an integer of at least %d.", name, minimum), call. = FALSE)
  }
}

# Step 3: Explore Y and S ------------------------------------------------------

# Usage: quicklook(analysis_data, estimate = TRUE, p.value = TRUE, statistic = FALSE)
# The three flags control which Spearman fields print. The function returns all fields. Use draw = FALSE to skip plots.
quicklook <- function(analysis_data, estimate = TRUE, p.value = TRUE,
                      statistic = FALSE, draw = TRUE) {
  validate_analysis_data(analysis_data)
  flags <- list(estimate = estimate, p.value = p.value, statistic = statistic, draw = draw)
  stopifnot(all(vapply(flags, function(x) is.logical(x) && length(x) == 1L &&
                        !is.na(x), logical(1))))
  data <- analysis_data
  labels <- c("Control", "Treatment")
  if (draw) {
    # par() saves and restores plot settings. group is a factor with readable arm labels.
    previous_par <- graphics::par(mfrow = c(1, 3))
    on.exit(graphics::par(previous_par), add = TRUE)
    group <- factor(data$Z, levels = 0:1, labels = labels)
    colors <- c("#2C6D99", "#BD562F")
    graphics::plot(data$S, data$Y, col = colors[data$Z + 1], pch = 19,
                   xlab = "S", ylab = "Y", main = "Y versus S")
    graphics::legend("topleft", legend = labels, col = colors, pch = 19, bty = "n")
    graphics::boxplot(data$Y ~ group, col = colors, ylab = "Y", main = "Y by arm")
    graphics::boxplot(data$S ~ group, col = colors, ylab = "S", main = "S by arm")
  }

  rows <- arm_rows(data)
  # cor.test() estimates rank correlation by arm. exact = FALSE uses an approximation that handles ties.
  # Return NA for an arm with too few observations or a constant input.
  correlations <- lapply(rows, function(index) {
    s <- data$S[index]
    y <- data$Y[index]
    if (length(index) < 3L || length(unique(s)) < 2L || length(unique(y)) < 2L) {
      return(c(estimate = NA_real_, p.value = NA_real_, statistic = NA_real_))
    }
    fit <- cor.test(s, y, method = "spearman", exact = FALSE)
    c(estimate = unname(fit$estimate), p.value = fit$p.value,
      statistic = unname(fit$statistic))
  })
  result <- data.frame(group = labels, n = lengths(rows), do.call(rbind, correlations),
                       row.names = NULL)
  print(result[c("group", "n", names(flags)[seq_len(3L)][c(estimate, p.value, statistic)])],
        row.names = FALSE)
  invisible(result)
}

# Step 4: Overall treatment effect, residual effect, and PTE -------------------

# Usage: fit_outcome_model(analysis_data). The same lm() model serves PTE and naive C3.
# reformulate() combines S and W in a formula. Backticks handle covariate names containing spaces.
fit_outcome_model <- function(data) {
  predictors <- paste0("`", c("S", w_columns(data)), "`", collapse = " + ")
  formula <- reformulate(paste0("Z * (", predictors, ")"), response = "Y")
  lm(formula, data = data)
}

# Usage: outcome_contrast(fit, control_data). newdata supplies the same S and W for both arms.
# predict() estimates the mean at Z = 1 and Z = 0. Returns the treatment-minus-control contrast for each row.
outcome_contrast <- function(fit, newdata) {
  if (anyNA(coef(fit))) stop("The outcome model is rank deficient. The prediction contrast is unavailable.", call. = FALSE)
  mu1 <- predict(fit, newdata = transform(newdata, Z = 1))
  mu0 <- predict(fit, newdata = transform(newdata, Z = 0))
  unname(mu1 - mu0)
}

# Usage: pte_point(analysis_data). Returns point estimates and any model failure. Bootstrap draws use it as well.
pte_point <- function(data) {
  control_data <- data[data$Z == 0, , drop = FALSE]
  delta <- mean(data$Y[data$Z == 1]) - mean(control_data$Y)
  if (!is.finite(delta)) delta <- NA_real_
  residual <- tryCatch({
    fit <- fit_outcome_model(data)
    list(value = mean(outcome_contrast(fit, control_data)), issue = NA_character_)
  }, error = function(e) list(value = NA_real_, issue = conditionMessage(e)))
  ratio <- if (is.na(delta) || delta == 0) NA_real_ else 1 - residual$value / delta
  if (!is.finite(ratio)) ratio <- NA_real_
  list(values = c(delta = delta, deltaS = residual$value, RS = ratio), issue = residual$issue)
}

# Usage: resample_arms(arm_rows(analysis_data)). Sample with replacement within each arm at its original size.
resample_arms <- function(rows) {
  unlist(lapply(rows, function(index) index[sample.int(length(index), replace = TRUE)]),
         use.names = FALSE)
}

# Usage: PTE_estimate(analysis_data, alpha = 0.05, B = 999)
# The confidence level is 1 - alpha. B is the number of within-arm bootstrap draws.
# delta_fraction sets the near-zero threshold as a fraction of the SD of Y. Use 0 to flag only exact zeros.
# Returns three estimates, percentile intervals, bootstrap draws, and stability diagnostics. Intervals are NA when too few draws are valid.
PTE_estimate <- function(analysis_data, alpha = 0.05, B = 999L, delta_fraction = 0.10) {
  validate_analysis_data(analysis_data)
  check_alpha(alpha)
  check_count(B, "B", 2L)
  stopifnot(is.numeric(delta_fraction), length(delta_fraction) == 1L,
            is.finite(delta_fraction), delta_fraction >= 0)
  point <- pte_point(analysis_data)
  rows <- arm_rows(analysis_data)
  # replicate() puts one bootstrap draw in each column. Recompute arm means and refit lm() for every draw.
  draws <- replicate(B, {
    sample_data <- analysis_data[resample_arms(rows), , drop = FALSE]
    pte_point(sample_data)$values
  })
  valid <- rowSums(is.finite(draws))
  min_valid <- max(2, ceiling(0.8 * B))
  limits <- t(apply(draws, 1L, function(draw) {
    usable <- draw[is.finite(draw)]
    if (length(usable) < min_valid) return(c(NA_real_, NA_real_))
    quantile(usable, c(alpha / 2, 1 - alpha / 2), names = FALSE)
  }))
  estimates <- data.frame(quantity = names(point$values), estimate = unname(point$values),
                          lower = limits[, 1L], upper = limits[, 2L],
                          valid_bootstrap = unname(valid), row.names = NULL)
  threshold <- delta_fraction * sd(analysis_data$Y)
  delta_limits <- limits["delta", ]
  stability <- list(
    model_issue = point$issue, delta_threshold = threshold,
    delta_near_zero = abs(point$values[["delta"]]) <= threshold,
    delta_CI_includes_zero = all(is.finite(delta_limits)) &&
      delta_limits[1L] <= 0 && delta_limits[2L] >= 0,
    RS_outside_0_1 = if (is.finite(point$values[["RS"]])) {
      point$values[["RS"]] < 0 || point$values[["RS"]] > 1
    } else NA,
    insufficient_bootstrap = names(valid)[valid < min_valid]
  )
  list(estimates = estimates, stability = stability, bootstrap = t(draws),
       confidence_level = 1 - alpha, B = B)
}

# Step 5: Diagnose surrogate paradox assumptions -------------------------------
# Knowlton C1, C2, and C3 (Section 2.3) correspond to Hsiao A2, A1, and A3 (Sections 3.3, 3.1, and 3.5).
# Apply Hsiao's tests within equal-width W strata. These tests describe each stratum as a whole.
# C5 involves unobservable potential outcomes. C6 assumes a shared score for two effects in the two-stage method.

# Usage: strata <- make_w_strata(analysis_data).
# For 1, 2, or 3+ W columns, use 10, 5, or 3 equal-width bins per column. Cut points go into the bin on their right. Include the maximum.
# by_row labels the joint stratum for each row. breaks holds the cut points, and possible includes empty strata.
# A constant W needs one bin. Store only occupied strata to keep large grids manageable.
make_w_strata <- function(analysis_data) {
  validate_analysis_data(analysis_data)
  w <- w_columns(analysis_data)
  dimension <- length(w)
  if (!dimension) {
    return(list(by_row = rep("all", nrow(analysis_data)), breaks = list(), possible = 1))
  }
  bins <- c(10L, 5L, 3L)[min(dimension, 3L)]
  breaks <- lapply(analysis_data[w], function(x) {
    unique(seq(min(x), max(x), length.out = bins + 1L))
  })
  # cut() maps continuous W to equal-width bins. Labels follow the W column order, as in age=2|base=1.
  indices <- Map(function(x, thresholds, column) {
    index <- if (length(thresholds) == 1L) rep(1L, length(x)) else
      cut(x, thresholds, labels = FALSE, right = FALSE, include.lowest = TRUE)
    paste0(column, "=", index)
  }, analysis_data[w], breaks, names(breaks))
  list(by_row = do.call(paste, c(unname(indices), sep = "|")), breaks = breaks,
       possible = prod(pmax(1L, lengths(breaks) - 1L)))
}

# Usage: layer_result(detail = "Insufficient sample size"). The stratum checks share these fields.
# holds records the naive sign diagnostics or C4. Formal decisions use p_value with Holm adjustment.
# grid_fraction is the share of the C3 overlap grid included in the test.
layer_result <- function(statistic = NA_real_, p_value = NA_real_, critical = NA_real_,
                         holds = NA, grid_fraction = NA_real_, detail = "") {
  data.frame(statistic = statistic, p_value = p_value, critical_unadjusted = critical,
             holds = holds, grid_fraction = grid_fraction, detail = detail)
}

# Usage: collect_layer_checks(data, strata, "robust", 0.05, check_layer, B = 999).
# check_layer takes the stratum data and the row indices for both arms. Holm adjustment is applied separately to each assumption.
# Returns per-stratum results and coverage. empty_layers counts unobserved joint strata.
collect_layer_checks <- function(data, strata, method, alpha, check_layer, B = NULL) {
  stopifnot(length(strata$by_row) == nrow(data), !anyNA(strata$by_row))
  groups <- split(seq_len(nrow(data)), strata$by_row)
  details <- lapply(names(groups), function(label) {
    sample_data <- data[groups[[label]], , drop = FALSE]
    rows <- arm_rows(sample_data)
    cbind(data.frame(layer = label, n_control = length(rows$control),
                     n_treatment = length(rows$treatment)),
          check_layer(sample_data, rows))
  })
  details <- do.call(rbind, details)
  if (method == "robust") {
    # p.adjust() uses only strata with valid p-values. NA marks unavailable results.
    testable <- is.finite(details$p_value)
    details$p_adjusted <- NA_real_
    details$p_adjusted[testable] <- p.adjust(details$p_value[testable], method = "holm")
    flagged <- details$p_adjusted <= alpha
    details$status <- ifelse(testable, ifelse(flagged, "Violation detected", "No violation detected"), "Unable to assess")
  } else {
    testable <- !is.na(details$holds)
    flagged <- !details$holds
    labels <- if (method == "coverage") c("Sample ranges covered", "Sample ranges not covered") else
      c("Sample diagnostic satisfied", "Reversal flagged by sample diagnostic")
    details$status <- ifelse(testable, ifelse(flagged, labels[2L], labels[1L]), "Unable to assess")
  }
  empty_layers <- strata$possible - nrow(details)
  status <- if (any(flagged, na.rm = TRUE)) {
    if (method == "robust") "Violation detected" else labels[2L]
  } else if (!any(testable)) {
    "Unable to assess"
  } else if (method == "robust") {
    "No violation detected in testable strata"
  } else {
    paste0(labels[1L], " in assessable strata")
  }
  # The smallest Monte Carlo p-value is 1 / (B + 1). The first Holm threshold is alpha divided by the number of testable strata.
  smallest_holm_p <- if (!is.null(B) && any(testable)) min(1, sum(testable) / (B + 1)) else NA_real_
  list(method = method, status = status, by_layer = details, strata = strata,
       observed_layers = nrow(details), empty_layers = empty_layers,
       testable_layers = sum(testable), flagged_layers = sum(flagged, na.rm = TRUE),
       covered_n = sum((details$n_control + details$n_treatment)[testable]),
       total_n = nrow(data), min_holm_bootstrap_p = smallest_holm_p,
       bootstrap_resolution_ok = is.na(smallest_holm_p) || smallest_holm_p <= alpha)
}

# Usage: undersmoothed_bw(analysis_data$S). Multiply Scott's bandwidth by n^(-0.1), following Hsiao's simulations.
# bw.nrd() computes Scott's bandwidth. If ties leave the IQR at zero, use the SD-based bandwidth with the same undersmoothing factor.
undersmoothed_bw <- function(s) {
  bandwidth <- bw.nrd(s)
  if (!is.finite(bandwidth) || bandwidth <= 0) bandwidth <- 1.06 * sd(s) * length(s)^(-0.2)
  bandwidth * length(s)^(-0.1)
}

# Usage: gaussian_weights(s, grid, h). Rows are evaluation points and columns are observations.
# outer() computes pairwise distances. Subtract the largest log weight in each row to avoid underflow of all weights.
gaussian_weights <- function(s, grid, h) {
  log_weights <- -0.5 * (outer(grid, s, "-") / h)^2
  exp(log_weights - apply(log_weights, 1L, max))
}

# Usage: monotone_windows(sort(s), m = 5). S must be sorted in ascending order.
# Scan windows with at least m observations. Q is the square root of the within-window sum of squared deviations of S from its mean.
# Use cumulative sums for the window means and Q. Return the window indices and reusable quantities.
monotone_windows <- function(s, m) {
  n <- length(s)
  # Rescale S to limit cancellation in second moments. The product bQ is invariant to this rescaling.
  x <- (s - min(s)) / diff(range(s))
  starts <- seq_len(n - m + 1L)
  counts <- n - starts - m + 2L
  left <- rep(starts, times = counts)
  right <- sequence(counts, from = starts + m - 1L)
  size <- right - left + 1L
  sum_x <- c(0, cumsum(x))
  sum_x2 <- c(0, cumsum(x^2))
  x_mean <- (sum_x[right + 1L] - sum_x[left]) / size
  q2 <- sum_x2[right + 1L] - sum_x2[left] - size * x_mean^2
  keep <- x[right] > x[left] & q2 > 0
  list(x = x, left = left[keep], right = right[keep] + 1L,
       x_mean = x_mean[keep], q = sqrt(q2[keep]))
}

# Usage: monotone_stat(y, windows). y follows the same S order used to build the windows.
# The least-squares slope is b = sum((S - mean(S)) * Y) / Q^2.
# Compute -bQ from two cumulative sums. Returns the largest standardized reverse slope in Hsiao equation (4).
monotone_stat <- function(y, windows) {
  if (!length(windows$q)) return(NA_real_)
  y <- y - mean(y)
  sum_y <- c(0, cumsum(y))
  sum_xy <- c(0, cumsum(windows$x * y))
  left <- windows$left
  right <- windows$right
  cross <- sum_xy[right] - sum_xy[left] - windows$x_mean * (sum_y[right] - sum_y[left])
  max(-cross / windows$q)
}

# Usage: monotonicity_test_layer(s, y, B = 999, alpha = 0.05, m = NULL).
# m defaults to max(3, floor(0.05 * n)) so small strata still have usable windows.
# Remove the trend by kernel regression, hold sorted S fixed, and resample residuals to calculate T_m*.
# Hsiao Section 3.3 describes the residual bootstrap and assumes identically distributed errors within an arm, among other conditions.
monotonicity_test_layer <- function(s, y, B, alpha, m) {
  n <- length(s)
  if (is.null(m)) m <- max(3L, floor(0.05 * n))
  if (n < m || length(unique(s)) < 3L || length(unique(y)) < 2L) {
    return(layer_result(detail = "The window is too large, or S or Y has insufficient variation."))
  }
  ordered <- order(s)
  s <- s[ordered]
  y <- y[ordered]
  h <- undersmoothed_bw(s)
  windows <- monotone_windows(s, m)
  observed <- monotone_stat(y, windows)
  if (!is.finite(observed) || !is.finite(h) || h <= 0) {
    return(layer_result(detail = "No valid window or bandwidth could be computed."))
  }
  weights <- gaussian_weights(s, s, h)
  mu_hat <- kernel_mean(weights, y)
  residuals <- y - mu_hat
  if (any(!is.finite(residuals))) return(layer_result(detail = "Kernel regression produced nonfinite residuals."))
  boot <- replicate(B, monotone_stat(residuals[sample.int(n, replace = TRUE)], windows))
  if (any(!is.finite(boot))) return(layer_result(detail = "The window statistic could not be calibrated."))
  layer_result(statistic = observed, p_value = (1 + sum(boot >= observed)) / (B + 1),
               critical = unname(quantile(boot, 1 - alpha)),
               detail = sprintf("Minimum window size: %d. Bandwidth: %.4g.", m, h))
}

# Usage: AssumptionCheck1(analysis_data, method = "robust", B = 999L).
# naive follows Jobs_new.R Section 6.1 and takes the slope of S in the treatment-arm model Y ~ S + W.
# A single slope can miss local decreases. robust scans windows within each treatment stratum (Hsiao Section 3.3).
# Knowlton C1 concerns the treatment arm. Hsiao A2 also calls for a separate control-arm test.
AssumptionCheck1 <- function(analysis_data, method = c("robust", "naive"), alpha = 0.05,
                             B = 999L, min_arm_n = 20L, m = NULL,
                             strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  method <- match.arg(method)
  check_alpha(alpha)
  check_count(min_arm_n, "min_arm_n", 3L)
  if (method == "naive") {
    # naive fits one model for the entire treatment arm, with W included in the model.
    overall_strata <- list(by_row = rep("all", nrow(analysis_data)), breaks = list(), possible = 1)
    return(collect_layer_checks(analysis_data, overall_strata, method, alpha, function(d, rows) {
      predictors <- paste0("`", c("S", w_columns(d)), "`")
      fit <- lm(reformulate(predictors, "Y"), data = d[rows$treatment, , drop = FALSE])
      if (anyNA(coef(fit)) || df.residual(fit) < 1L) {
        return(layer_result(detail = "The treatment-arm model is rank deficient or has no residual degrees of freedom."))
      }
      slope <- unname(coef(fit)["S"])
      layer_result(statistic = slope, holds = slope >= 0, detail = "Treatment-arm slope of S adjusted for W.")
    }))
  }
  check_count(B, "B", 2L)
  if (!is.null(m)) check_count(m, "m", 3L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    index <- rows$treatment
    if (length(index) < min_arm_n) return(layer_result(detail = "Insufficient treatment-arm sample size."))
    monotonicity_test_layer(d$S[index], d$Y[index], B, alpha, m)
  }, B = B)
}

# Usage: AssumptionCheck2(analysis_data, method = "naive").
# naive follows Jobs_new.R Section 6.3 and flags any reversal of the empirical survival curves.
# robust uses Hsiao's first-order stochastic dominance test (Section 3.1). The exact maximum CDF difference occurs at an observed jump.
# min_arm_n is the minimum size per arm per stratum. A1 calibration assumes continuity and common compact support.
AssumptionCheck2 <- function(analysis_data, method = c("robust", "naive"), alpha = 0.05,
                             min_arm_n = 20L, strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  method <- match.arg(method)
  check_alpha(alpha)
  check_count(min_arm_n, "min_arm_n", 2L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    n <- lengths(rows)
    if (any(n < min_arm_n)) return(layer_result(detail = "Insufficient sample size in at least one arm."))
    s0 <- d$S[rows$control]
    s1 <- d$S[rows$treatment]
    grid <- sort(unique(c(s0, s1)))
    if (length(grid) < 2L) return(layer_result(detail = "S has no variation."))
    difference <- ecdf(s1)(grid) - ecdf(s0)(grid)
    violation <- max(difference)
    if (method == "naive") {
      return(layer_result(statistic = violation, holds = violation <= 0,
                          detail = "Maximum reverse difference in survival probabilities."))
    }
    statistic <- sqrt(1 / sum(1 / n)) * violation
    note <- if (anyDuplicated(d$S)) "S has ties. Interpret the continuous-support calibration with care." else ""
    layer_result(statistic, p_value = exp(-2 * statistic^2),
                 critical = sqrt(-log(alpha) / 2), detail = note)
  })
}

# Usage: naive_outcome_grid(analysis_data, 50, 1000). Returns the Cartesian S/W grid from the JOBS analysis.
# Use the pooled overlap of the two arms for S and the marginal 20th, 50th, and 80th percentiles for each W column.
# max_w_points caps the number of W combinations. If exceeded, the caller marks the check as unavailable.
naive_outcome_grid <- function(data, grid_n, max_w_points) {
  rows <- arm_rows(data)
  ranges <- lapply(rows, function(index) range(data$S[index]))
  lower <- max(ranges$control[1L], ranges$treatment[1L])
  upper <- min(ranges$control[2L], ranges$treatment[2L])
  if (lower >= upper) stop("The two arms have insufficient overlap in their pooled S ranges.", call. = FALSE)
  w_grid <- lapply(data[w_columns(data)], function(x) {
    unique(quantile(x, c(0.2, 0.5, 0.8), names = FALSE))
  })
  if (prod(lengths(w_grid)) > max_w_points) {
    stop("The number of W grid combinations for naive C3 exceeds max_w_points.", call. = FALSE)
  }
  expand.grid(c(list(S = seq(lower, upper, length.out = grid_n)), w_grid),
              KEEP.OUT.ATTRS = FALSE)
}

# Usage: kernel_mean(weights, y, counts). Each weight column corresponds to one entry in y.
# counts gives the number of times each original observation appears in a within-arm bootstrap draw.
# Weighting by counts gives the same smoother as duplicating the sampled rows before kernel smoothing.
kernel_mean <- function(weights, y, counts = rep(1, length(y))) {
  numerator <- drop(weights %*% (counts * y))
  denominator <- drop(weights %*% counts)
  numerator / denominator
}

# Usage: conditional_mean_test_layer(s0, y0, s1, y1, 999, .05, 101, 5).
# Start with grid_n equally spaced points in the common S range. Retain a point if each arm has at least
# min_local_n observations within twice its bandwidth. Fix the bandwidths and the grid for the within-arm bootstrap.
conditional_mean_test_layer <- function(s0, y0, s1, y1, B, alpha, grid_n, min_local_n) {
  n0 <- length(s0)
  n1 <- length(s1)
  lower <- max(min(s0), min(s1))
  upper <- min(max(s0), max(s1))
  if (lower >= upper || length(unique(s0)) < 3L || length(unique(s1)) < 3L) {
    return(layer_result(detail = "The arms have insufficient S overlap or too few distinct S values."))
  }
  h0 <- undersmoothed_bw(s0)
  h1 <- undersmoothed_bw(s1)
  if (any(!is.finite(c(h0, h1))) || min(h0, h1) <= 0) {
    return(layer_result(detail = "No valid bandwidth could be estimated."))
  }
  grid <- seq(lower, upper, length.out = grid_n)
  supported <- rowSums(abs(outer(grid, s0, "-")) <= 2 * h0) >= min_local_n &
    rowSums(abs(outer(grid, s1, "-")) <= 2 * h1) >= min_local_n
  fraction <- mean(supported)
  if (sum(supported) < 2L) {
    return(layer_result(grid_fraction = fraction, detail = "Too few comparable grid points in the common S range."))
  }
  weights0 <- gaussian_weights(s0, grid[supported], h0)
  weights1 <- gaussian_weights(s1, grid[supported], h1)
  # Hsiao Section 3.5 uses mu0 - mu1. Large positive values signal a lower treatment-arm mean somewhere on the grid.
  scale <- sqrt(1 / (1 / n0 + 1 / n1))
  difference <- kernel_mean(weights0, y0) - kernel_mean(weights1, y1)
  observed <- scale * max(difference)
  if (!is.finite(observed)) {
    return(layer_result(grid_fraction = fraction, detail = "The kernel regression contrast is nonfinite."))
  }
  boot <- replicate(B, {
    counts0 <- tabulate(sample.int(n0, replace = TRUE), nbins = n0)
    counts1 <- tabulate(sample.int(n1, replace = TRUE), nbins = n1)
    boot_difference <- kernel_mean(weights0, y0, counts0) -
      kernel_mean(weights1, y1, counts1)
    # Center the curve pointwise before taking its maximum to calibrate the bootstrap under the null.
    scale * max(boot_difference - difference)
  })
  boot <- boot[is.finite(boot)]
  note <- sprintf("Common range: [%g, %g]. Grid points tested: %d/%d. Bandwidths: %.4g/%.4g. Valid draws: %d/%d.",
                  lower, upper, sum(supported), grid_n, h0, h1, length(boot), B)
  if (length(boot) < max(2, ceiling(0.8 * B))) {
    return(layer_result(statistic = observed, grid_fraction = fraction,
                        detail = paste("Too few valid bootstrap draws.", note)))
  }
  # Count failed draws as possible exceedances to obtain a conservative Monte Carlo p-value.
  p <- (1 + sum(boot >= observed) + (B - length(boot))) / (B + 1)
  critical <- unname(quantile(c(boot, rep(Inf, B - length(boot))), 1 - alpha, type = 1))
  layer_result(observed, p_value = p, critical = critical, grid_fraction = fraction, detail = note)
}

# Usage: AssumptionCheck3(analysis_data, method = "robust", B = 999L).
# naive follows Jobs_new.R Section 6.4 and predicts on a pooled S/W grid with a linear model. Linearity may hide local
# negative contrasts, while pooled S overlap can lead to extrapolation at some W values. Any negative contrast is flagged.
# robust estimates both curves within each stratum and uses the centered, within-arm bootstrap from Hsiao Section 3.5.
# With grid_n = NULL, naive uses 50 S points and robust uses 101. min_arm_n is the minimum size per arm per stratum.
AssumptionCheck3 <- function(analysis_data, method = c("robust", "naive"), alpha = 0.05,
                             B = 999L, min_arm_n = 20L, grid_n = NULL, min_local_n = 5L,
                             max_w_points = 1000L, strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  method <- match.arg(method)
  check_alpha(alpha)
  check_count(min_arm_n, "min_arm_n", 3L)
  if (is.null(grid_n)) grid_n <- if (method == "naive") 50L else 101L
  check_count(grid_n, "grid_n", 2L)
  if (method == "naive") {
    check_count(max_w_points, "max_w_points")
    overall_strata <- list(by_row = rep("all", nrow(analysis_data)), breaks = list(), possible = 1)
    return(collect_layer_checks(analysis_data, overall_strata, method, alpha, function(d, rows) {
      if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "Insufficient sample size in at least one arm."))
      tryCatch({
        grid <- naive_outcome_grid(d, grid_n, max_w_points)
        difference <- outcome_contrast(fit_outcome_model(d), grid)
        layer_result(statistic = min(difference), holds = all(difference >= 0),
                     detail = sprintf("Minimum predicted treatment-minus-control contrast across %d grid points.", nrow(grid)))
      }, error = function(e) layer_result(detail = conditionMessage(e)))
    }))
  }
  check_count(B, "B", 2L)
  check_count(min_local_n, "min_local_n", 2L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "Insufficient sample size in at least one arm."))
    conditional_mean_test_layer(d$S[rows$control], d$Y[rows$control],
                                d$S[rows$treatment], d$Y[rows$treatment],
                                B, alpha, grid_n, min_local_n)
  }, B = B)
}

# Usage: AssumptionCheck4(analysis_data, min_arm_n = 20L).
# Compare sample extrema within each W stratum. Knowlton Section 2.3 assumes S is continuous with bounded interval support.
# Three distinct values is a minimum for this check. Sample extrema alone cannot establish population support.
AssumptionCheck4 <- function(analysis_data, min_arm_n = 20L,
                             strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  check_count(min_arm_n, "min_arm_n", 2L)
  collect_layer_checks(analysis_data, strata, "coverage", NA_real_, function(d, rows) {
    if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "Insufficient sample size in at least one arm."))
    s0 <- d$S[rows$control]
    s1 <- d$S[rows$treatment]
    support_covered <- min(s1) <= min(s0) && max(s1) >= max(s0)
    status <- if (min(length(unique(s0)), length(unique(s1))) < 3L) NA else support_covered
    detail <- sprintf("Control range: [%g, %g]. Treatment range: [%g, %g]. Distinct S values: %d/%d.",
                      min(s0), max(s0), min(s1), max(s1),
                      length(unique(s0)), length(unique(s1)))
    layer_result(holds = status, detail = detail)
  })
}

# Usage: checks <- check_assumptions(analysis_data, B = 999L, include_naive = TRUE).
# B is the number of bootstrap draws per stratum for each of C1 and C3. C2 uses a theoretical cutoff.
# Return both robust and naive diagnostics. The formal heterogeneity decision uses the robust results and C4.
check_assumptions <- function(analysis_data, alpha = 0.05, B = 999L, min_arm_n = 20L,
                              include_naive = TRUE) {
  stopifnot(is.logical(include_naive), length(include_naive) == 1L, !is.na(include_naive))
  strata <- make_w_strata(analysis_data)
  robust <- list(
    C1 = AssumptionCheck1(analysis_data, "robust", alpha, B, min_arm_n, strata = strata),
    C2 = AssumptionCheck2(analysis_data, "robust", alpha, min_arm_n, strata = strata),
    C3 = AssumptionCheck3(analysis_data, "robust", alpha, B, min_arm_n, strata = strata)
  )
  naive <- if (include_naive) list(
    C1 = AssumptionCheck1(analysis_data, "naive", alpha, min_arm_n = min_arm_n),
    C2 = AssumptionCheck2(analysis_data, "naive", alpha, min_arm_n, strata = strata),
    C3 = AssumptionCheck3(analysis_data, "naive", alpha, min_arm_n = min_arm_n)
  ) else NULL
  c4 <- AssumptionCheck4(analysis_data, min_arm_n, strata)
  summary <- do.call(rbind, lapply(c(robust, list(C4 = c4)), function(result) {
    data.frame(status = result$status, tested_layers = result$testable_layers,
               flagged_layers = result$flagged_layers, empty_layers = result$empty_layers,
               covered_n = result$covered_n, total_n = result$total_n,
               bootstrap_resolution_ok = result$bootstrap_resolution_ok)
  }))
  list(summary = summary, robust = robust, naive = naive, C4 = c4,
       C5 = "This assumption involves unobservable potential outcomes and cannot be verified from these data.",
       C6 = "The shared score captures all dependence of Delta(W) and Delta_S(W) on W.")
}

# Step 6: Formal or exploratory heterogeneity analysis ------------------------

# Usage: heterogeneity_gate(checks). Use the check_assumptions() output for the same data.
# A lack of detected violations describes the observed sample. Formal analysis requires sufficient data in each planned stratum,
# full C3 overlap-grid coverage, sample range coverage under C4, and enough bootstrap resolution for Holm adjustment.
heterogeneity_gate <- function(checks) {
  requirements <- c(checks$robust, list(C4 = checks$C4))
  reasons <- character()
  for (condition in names(requirements)) {
    result <- requirements[[condition]]
    if (result$flagged_layers > 0) reasons <- c(reasons, paste(condition, "has flagged strata"))
    if (result$testable_layers < result$observed_layers || result$empty_layers > 0) {
      reasons <- c(reasons, paste(condition, "has empty or unassessable strata"))
    }
    if (!result$bootstrap_resolution_ok) {
      reasons <- c(reasons, paste(condition, "needs more bootstrap draws to reach the Holm threshold"))
    }
  }
  fractions <- checks$robust$C3$by_layer$grid_fraction
  if (any(fractions < 1, na.rm = TRUE)) reasons <- c(reasons, "C3 has incomplete coverage of the common S grid")
  list(eligible = !length(reasons), reasons = reasons)
}

# Usage: require_analysis_package("cohetsurr"). Check the dependency when its analysis is requested.
require_analysis_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    install.packages(package, repos = "https://cloud.r-project.org")
    if (!requireNamespace(package, quietly = TRUE)) {
      stop(sprintf("Could not load %s. Check the installation output.", package), call. = FALSE)
    }
  }
}

# Usage: heterogeneity_grid(analysis_data, W.grid = NULL, max_grid_points = 1000).
# Each cohetsurr W.grid column supplies candidate values. The package builds their Cartesian product.
# Defaults follow JOBS: the 20th, 50th, and 80th percentiles. Binary columns use the observed values 0 and 1.
# Use NA to pad columns of different lengths. The cap prevents unexpectedly large grids.
heterogeneity_grid <- function(data, W.grid, max_grid_points) {
  w <- w_columns(data)
  if (is.null(W.grid)) {
    W.grid <- vapply(data[w], function(x) {
      if (all(x %in% c(0, 1))) return(c(0, 1, NA_real_))
      points <- unique(quantile(x, c(0.2, 0.5, 0.8), names = FALSE))
      length(points) <- 3L
      points
    }, numeric(3L))
  } else {
    W.grid <- as.matrix(W.grid)
    if (!is.numeric(W.grid) || ncol(W.grid) != length(w) || any(is.infinite(W.grid))) {
      stop("W.grid must be a numeric matrix with columns in W order.", call. = FALSE)
    }
    if (!is.null(colnames(W.grid)) && !identical(colnames(W.grid), w)) {
      stop("W.grid column names and order must match W in analysis_data.", call. = FALSE)
    }
  }
  counts <- colSums(!is.na(W.grid))
  if (any(counts == 0L) || prod(counts) > max_grid_points) {
    stop("Provide at least one value per W.grid column and at most max_grid_points combinations.", call. = FALSE)
  }
  colnames(W.grid) <- w
  W.grid
}

# Usage: heterogeneity_analysis(analysis_data, checks = checks).
# Supply checks for the same data. Omit checks to run the formal diagnostics first.
# exploratory = TRUE lets the analysis proceed when screening criteria are unmet. W.grid specifies the reporting points.
# For one continuous W, use the Tutorial's hetsurr kernel method. type applies to multiple W columns.
# For multiple W columns, use Knowlton's cohetsurr with type "model", "two step", or "both".
# variance and test control uncertainty estimates and heterogeneity tests. Returns the package output.
heterogeneity_analysis <- function(analysis_data, checks = NULL, exploratory = FALSE,
                                    type = c("both", "model", "two step"),
                                    W.grid = NULL, variance = TRUE, test = TRUE,
                                    max_grid_points = 1000L) {
  validate_analysis_data(analysis_data)
  type <- match.arg(type)
  flags <- list(exploratory, variance, test)
  stopifnot(all(vapply(flags, function(x) is.logical(x) && length(x) == 1L &&
                        !is.na(x), logical(1))))
  check_count(max_grid_points, "max_grid_points")
  w <- w_columns(analysis_data)
  if (!length(w)) stop("Heterogeneity analysis requires at least one W column.", call. = FALSE)
  if (is.null(checks) && !exploratory) {
    checks <- check_assumptions(analysis_data, include_naive = FALSE)
  }
  gate <- if (is.null(checks)) NULL else heterogeneity_gate(checks)
  if (!exploratory && !gate$eligible) {
    return(list(status = "Formal analysis was not run", gate = gate, fit = NULL))
  }

  data <- analysis_data
  rows <- arm_rows(data)
  if (any(lengths(rows) < 3L)) stop("Heterogeneity analysis requires at least three participants per arm.", call. = FALSE)
  varies <- function(index) vapply(data[index, w, drop = FALSE],
                                   function(x) length(unique(x)) > 1L, logical(1))
  if (!all(varies(rows$control) & varies(rows$treatment))) {
    stop("Each W column must vary within both arms for heterogeneity analysis.", call. = FALSE)
  }
  if (length(w) == 1L) {
    require_analysis_package("hetsurr")
    control_data <- data[rows$control, , drop = FALSE]
    treatment_data <- data[rows$treatment, , drop = FALSE]
    if (!is.null(W.grid) && (!is.numeric(W.grid) || !is.null(dim(W.grid)) ||
        !length(W.grid) || length(W.grid) > max_grid_points || any(!is.finite(W.grid)))) {
      stop("For a single W column, W.grid must be a finite numeric vector of length at most max_grid_points.", call. = FALSE)
    }
    if (test && !is.null(W.grid) && length(unique(W.grid)) < 2L) {
      stop("A heterogeneity test requires at least two distinct W grid points.", call. = FALSE)
    }
    fit <- hetsurr::hetsurr.fun(
      y1 = treatment_data$Y, y0 = control_data$Y, s1 = treatment_data$S, s0 = control_data$S,
      w1 = treatment_data[[w]], w0 = control_data[[w]], wf.grd = W.grid,
      type = "cont", var.want = variance, test.want = test
    )
    method <- "hetsurr: kernel"
  } else {
    grid <- heterogeneity_grid(data, W.grid, max_grid_points)
    if (test && !any(apply(grid, 2L, function(x) length(unique(x[!is.na(x)])) >= 2L))) {
      stop("A heterogeneity test requires at least two distinct W grid points.", call. = FALSE)
    }
    require_analysis_package("cohetsurr")
    # W.mat retains the column names. As in Jobs_new.R, the package computes estimates, intervals, and global tests.
    fit <- cohetsurr::complex.heterogeneity(
      y = data$Y, s = data$S, a = data$Z, W.mat = as.matrix(data[w]),
      type = type, variance = variance, test = test, W.grid = grid
    )
    method <- paste("cohetsurr:", type)
  }
  list(status = if (exploratory) "Exploratory analysis" else "Formal analysis", method = method,
       gate = gate, fit = fit)
}

# Full workflow for a CSV file. Replace the example path and column names before running each line.
# analysis_data <- read_analysis_data("trial.csv", y = "primary_outcome",
#   z = "arm", s = "surrogate", w = c("age", "baseline"),
#   y_direction = "lower", s_direction = "higher")
# quicklook(analysis_data, estimate = TRUE, p.value = TRUE, statistic = TRUE)
# set.seed(20261203)  # Set the random seed to reproduce the bootstrap.
# pte <- PTE_estimate(analysis_data, alpha = 0.05, B = 999L)
# pte$estimates
# pte$stability
# checks <- check_assumptions(analysis_data, alpha = 0.05, B = 999L)
# checks$summary
# checks$naive$C1$by_layer
# checks$robust$C3$by_layer
# heterogeneity <- heterogeneity_analysis(analysis_data, checks)
# heterogeneity$gate
# heterogeneity$fit
