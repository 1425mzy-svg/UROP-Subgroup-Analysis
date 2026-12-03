# 第 1 步：安装并加载 Rsurrogate -----------------------------------------------

# requireNamespace() 检查当前 R 环境能否使用这个包；quietly = TRUE 关闭检查提示。
if (!requireNamespace("Rsurrogate", quietly = TRUE)) {
  # install.packages() 从 CRAN 镜像安装缺少的包。
  install.packages("Rsurrogate", repos = "https://cloud.r-project.org")
}

# library() 加载包。之后可直接调用包的函数，例如 R.s.estimate()。
library(Rsurrogate)

# 第 2 步：准备分析数据 -------------------------------------------------------

# 用法：analysis_data <- read_analysis_data("trial.csv", y = "outcome",
#   z = "arm", s = "marker", w = c("age", "baseline"), y_direction = "lower",
#   s_direction = "higher", control = "placebo", treatment = "active")
# 第一个参数 path 可给 CSV 路径或已有 data.frame；y/z/s/w 是输入的列名。
# 方向按研究含义指定，lower 表示数值越低越好。
# control/treatment 是输入里的组别值，默认分别是 0/1。
# 返回 Y、Z、S、W... 的数据框。W 保留规范化后的原列名，原列名见 attr(..., "audit")。
# w = character() 可用于 Tutorial 的无 W 对照。当前要求 W 为连续数值。
read_analysis_data <- function(path, y, z, s, w, y_direction, s_direction,
                               control = 0, treatment = 1) {
  y_direction <- match.arg(y_direction, c("higher", "lower"))
  s_direction <- match.arg(s_direction, c("higher", "lower"))
  stopifnot(is.character(w), length(y) == 1L, length(z) == 1L, length(s) == 1L)
  columns <- c(y, z, s, w)
  # read.csv() 读入原始列名；去除字段两端空格，将空白和 NA 当作缺失。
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
    stop("请为 Y、Z、S 和各个 W 指定存在且互不重复的列名。", call. = FALSE)
  }

  # arm 保留文本标签（例如 01）；数值转换单独作用于 Y、S、W。
  labels <- trimws(as.character(c(control, treatment)))
  if (length(control) != 1L || length(treatment) != 1L ||
      anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("请指定两个不同且非空的组别标签。", call. = FALSE)
  }
  selected <- input[columns]
  if (!all(vapply(selected, function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
    stop("分析列必须是一维向量。", call. = FALSE)
  }
  arm <- trimws(as.character(selected[[z]]))
  arm[arm %in% missing_codes] <- NA_character_
  if (any(!is.na(arm) & !arm %in% labels)) {
    stop("治疗列含有 control/treatment 之外的标签。", call. = FALSE)
  }
  selected[[z]] <- match(arm, labels) - 1L
  for (column in c(y, s, w)) {
    raw <- selected[[column]]
    # 已有数值列直接转换，保留原精度；字符或因子列按显示值解析。
    if (is.numeric(raw) && !is.complex(raw)) {
      values <- as.numeric(raw)
    } else {
      raw <- trimws(as.character(raw))
      raw[raw %in% missing_codes] <- NA_character_
      values <- suppressWarnings(as.numeric(raw))
      if (any(is.na(values) & !is.na(raw))) {
        stop(sprintf("列 %s 含有无法转换为数值的内容。", column), call. = FALSE)
      }
    }
    values[!is.finite(values)] <- NA_real_
    selected[[column]] <- values
  }

  # complete.cases() 仅检查纳入分析的列；清理后至少要保留两组各一人。
  keep <- complete.cases(selected)
  analysis_data <- selected[keep, , drop = FALSE]
  names(analysis_data) <- make.names(c("Y", "Z", "S", w), unique = TRUE)
  rownames(analysis_data) <- NULL
  validate_analysis_data(analysis_data)

  # 和 Jobs_new.R 的 Y_good 一样，方向由指标定义决定，避免根据相关性选方向。
  if (y_direction == "lower") analysis_data$Y <- -analysis_data$Y
  if (s_direction == "lower") analysis_data$S <- -analysis_data$S
  attr(analysis_data, "audit") <- list(
    input_n = nrow(input), analysis_n = nrow(analysis_data), dropped_n = sum(!keep),
    missing_by_column = colSums(is.na(selected)), column_mapping = setNames(columns, names(analysis_data)),
    labels = setNames(labels, c("control", "treatment")),
    y_direction = y_direction, s_direction = s_direction
  )
  message(sprintf("保留 %d/%d 行；删除 %d 行。", sum(keep), length(keep), sum(!keep)))
  analysis_data
}

# 用法：validate_analysis_data(analysis_data)。下游 helper 共用同一输入约定。
# data 是清理后的数据框；除 Y/Z/S 外的列都视为 W。
validate_analysis_data <- function(data) {
  if (!is.data.frame(data) || !all(c("Y", "Z", "S") %in% names(data)) ||
      anyDuplicated(names(data)) || !nrow(data)) {
    stop("analysis_data 必须是含 Y、Z、S 的非空数据框。", call. = FALSE)
  }
  if (!all(vapply(data, function(x) is.numeric(x) && is.null(dim(x)) &&
                  all(is.finite(x)), logical(1)))) {
    stop("analysis_data 各列必须是有限的数值向量。", call. = FALSE)
  }
  if (!setequal(unique(data$Z), c(0, 1))) {
    stop("清理后的 Z 必须同时包含对照组 0 和治疗组 1。", call. = FALSE)
  }
  invisible(data)
}

# 用法：w_columns(analysis_data)。返回基线协变量列名，供建模和分层共用。
w_columns <- function(data) setdiff(names(data), c("Y", "Z", "S"))

# 用法：arm_rows(analysis_data)。which() 返回两组在数据框内的行号。
arm_rows <- function(data) {
  list(control = which(data$Z == 0), treatment = which(data$Z == 1))
}

# 用法：check_alpha(0.05) / check_count(999, "B", 2)。
# value 为单个整数，minimum 是允许的下限；检查在耗时计算开始前完成。
check_alpha <- function(alpha) {
  stopifnot(is.numeric(alpha), length(alpha) == 1L, is.finite(alpha),
            alpha > 0, alpha < 1)
}

check_count <- function(value, name, minimum = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < minimum || value != floor(value) || value > .Machine$integer.max) {
    stop(sprintf("%s 必须是至少为 %d 的整数。", name, minimum), call. = FALSE)
  }
}

# 第 3 步：快速查看 Y 和 S ----------------------------------------------------

# 用法：quicklook(analysis_data, estimate = TRUE, p.value = TRUE, statistic = FALSE)
# 三个开关控制打印的 Spearman 字段；返回两组的完整统计。draw = FALSE 只计算。
quicklook <- function(analysis_data, estimate = TRUE, p.value = TRUE,
                      statistic = FALSE, draw = TRUE) {
  validate_analysis_data(analysis_data)
  flags <- list(estimate = estimate, p.value = p.value, statistic = statistic, draw = draw)
  stopifnot(all(vapply(flags, function(x) is.logical(x) && length(x) == 1L &&
                        !is.na(x), logical(1))))
  data <- analysis_data
  labels <- c("对照组", "治疗组")
  if (draw) {
    # par() 保存和恢复图形设置；group 是带可读标签的治疗组因子。
    previous_par <- graphics::par(mfrow = c(1, 3))
    on.exit(graphics::par(previous_par), add = TRUE)
    group <- factor(data$Z, levels = 0:1, labels = labels)
    colors <- c("#2C6D99", "#BD562F")
    graphics::plot(data$S, data$Y, col = colors[data$Z + 1], pch = 19,
                   xlab = "S", ylab = "Y", main = "Y 与 S")
    graphics::legend("topleft", legend = labels, col = colors, pch = 19, bty = "n")
    graphics::boxplot(data$Y ~ group, col = colors, ylab = "Y", main = "按组比较 Y")
    graphics::boxplot(data$S ~ group, col = colors, ylab = "S", main = "按组比较 S")
  }

  rows <- arm_rows(data)
  # cor.test() 按组计算秩相关；exact = FALSE 采用适用于有并列秩的近似计算。
  # n 过少或输入常数时相应统计量记为 NA。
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

# 第 4 步：总体治疗效应、残余效应和 PTE ---------------------------------------

# 用法：fit_outcome_model(analysis_data)。同一个 lm() 模型用于 PTE 和 naive C3。
# reformulate() 将 S 与所有 W 拼成公式；反引号允许 helper 接收含空格的 W 列名。
fit_outcome_model <- function(data) {
  predictors <- paste0("`", c("S", w_columns(data)), "`", collapse = " + ")
  formula <- reformulate(paste0("Z * (", predictors, ")"), response = "Y")
  lm(formula, data = data)
}

# 用法：outcome_contrast(fit, control_data)。newdata 提供相同的 S 和 W。
# predict() 分别预测 Z=1 和 Z=0 的均值，返回逐行的治疗组减对照组。
outcome_contrast <- function(fit, newdata) {
  if (anyNA(coef(fit))) stop("结局模型秩不足，无法稳定估计预测差。", call. = FALSE)
  mu1 <- predict(fit, newdata = transform(newdata, Z = 1))
  mu0 <- predict(fit, newdata = transform(newdata, Z = 0))
  unname(mu1 - mu0)
}

# 用法：pte_point(analysis_data)。返回点估计及模型失败原因，bootstrap 也调用此函数。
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

# 用法：resample_arms(arm_rows(analysis_data))。在每组内有放回抽取相同行数。
resample_arms <- function(rows) {
  unlist(lapply(rows, function(index) index[sample.int(length(index), replace = TRUE)]),
         use.names = FALSE)
}

# 用法：PTE_estimate(analysis_data, alpha = 0.05, B = 999)
# alpha 决定 1-alpha 的区间水平；B 是组内 bootstrap 次数。
# delta_fraction 定义近零诊断门槛相对 Y 标准差的比例；0 表示只看精确零。
# 返回三项估计、百分位区间、重抽样结果和稳定性诊断；有效次数不足时区间为 NA。
PTE_estimate <- function(analysis_data, alpha = 0.05, B = 999L, delta_fraction = 0.10) {
  validate_analysis_data(analysis_data)
  check_alpha(alpha)
  check_count(B, "B", 2L)
  stopifnot(is.numeric(delta_fraction), length(delta_fraction) == 1L,
            is.finite(delta_fraction), delta_fraction >= 0)
  point <- pte_point(analysis_data)
  rows <- arm_rows(analysis_data)
  # replicate() 生成每列一次抽样的矩阵；每次重新计算两组均值并拟合 lm()。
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

# 第 5 步：替代悖论假设诊断 ---------------------------------------------------
# Knowlton §2.3 的 C1/C2/C3 分别对应 Hsiao §3.3/§3.1/§3.5 的 A2/A1/A3。
# Hsiao 不带 W；在等宽层内复用检验是层内诊断，无法覆盖层内每个 W=w。
# C5 涉及不可观测的潜在量。C6 是 two-stage 中两个效应共享评分的假设。

# 用法：strata <- make_w_strata(analysis_data)。
# 1、2、3+ 维 W 每维分别切 10、5、3 个等宽区间。分割点归入其右侧区间，最大值纳入。
# by_row 是每行的联合层标签；breaks 保存各列切点，possible 计入空层。
# 常数 W 只有一个区间。只保存有人的层，避免显式展开大量空单元。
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
  # cut() 把连续 W 映射到等宽区间。每个标签依 W 的列顺序读，例如 age=2|base=1。
  indices <- Map(function(x, thresholds, column) {
    index <- if (length(thresholds) == 1L) rep(1L, length(x)) else
      cut(x, thresholds, labels = FALSE, right = FALSE, include.lowest = TRUE)
    paste0(column, "=", index)
  }, analysis_data[w], breaks, names(breaks))
  list(by_row = do.call(paste, c(unname(indices), sep = "|")), breaks = breaks,
       possible = prod(pmax(1L, lengths(breaks) - 1L)))
}

# 用法：layer_result(detail = "样本不足")；单层检验都返回相同字段。
# holds 用于 naive 符号诊断或 C4；正式检验由 p_value 和 Holm 校正作出结论。
# grid_fraction 表示 C3 共同范围的网格中实际检验的比例。
layer_result <- function(statistic = NA_real_, p_value = NA_real_, critical = NA_real_,
                         holds = NA, grid_fraction = NA_real_, detail = "") {
  data.frame(statistic = statistic, p_value = p_value, critical_unadjusted = critical,
             holds = holds, grid_fraction = grid_fraction, detail = detail)
}

# 用法：collect_layer_checks(data, strata, "robust", 0.05, check_layer, B = 999)。
# check_layer 接收该层数据和两组行号；每项假设单独做 Holm 校正。
# 返回逐层明细及覆盖，同时用 empty_layers 汇报从未观测到的联合层。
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
    # p.adjust() 只对有数值结果的层校正；NA 表示无法判断。
    testable <- is.finite(details$p_value)
    details$p_adjusted <- NA_real_
    details$p_adjusted[testable] <- p.adjust(details$p_value[testable], method = "holm")
    flagged <- details$p_adjusted <= alpha
    details$status <- ifelse(testable, ifelse(flagged, "检出违背", "未检出违背"), "无法判断")
  } else {
    testable <- !is.na(details$holds)
    flagged <- !details$holds
    labels <- if (method == "coverage") c("样本范围覆盖", "样本范围未覆盖") else
      c("样本诊断符合", "样本诊断标出反向")
    details$status <- ifelse(testable, ifelse(flagged, labels[2L], labels[1L]), "无法判断")
  }
  empty_layers <- strata$possible - nrow(details)
  status <- if (any(flagged, na.rm = TRUE)) {
    if (method == "robust") "检出违背" else labels[2L]
  } else if (!any(testable)) {
    "无法判断"
  } else if (method == "robust") {
    "在可检验的层中未检出违背"
  } else {
    paste0("在可判断的层中", labels[1L])
  }
  # Monte Carlo p 值最小为 1/(B+1)，首个 Holm 阈值是 alpha / 可检验层数。
  smallest_holm_p <- if (!is.null(B) && any(testable)) min(1, sum(testable) / (B + 1)) else NA_real_
  list(method = method, status = status, by_layer = details, strata = strata,
       observed_layers = nrow(details), empty_layers = empty_layers,
       testable_layers = sum(testable), flagged_layers = sum(flagged, na.rm = TRUE),
       covered_n = sum((details$n_control + details$n_treatment)[testable]),
       total_n = nrow(data), min_holm_bootstrap_p = smallest_holm_p,
       bootstrap_resolution_ok = is.na(smallest_holm_p) || smallest_holm_p <= alpha)
}

# 用法：undersmoothed_bw(analysis_data$S)。按 Hsiao 模拟设置用 Scott 带宽乘 n^(-0.1)。
# bw.nrd() 计算 Scott 带宽。并列值令四分位距为零时，改用标准差版本并保留欠平滑因子。
undersmoothed_bw <- function(s) {
  bandwidth <- bw.nrd(s)
  if (!is.finite(bandwidth) || bandwidth <= 0) bandwidth <- 1.06 * sd(s) * length(s)^(-0.2)
  bandwidth * length(s)^(-0.1)
}

# 用法：gaussian_weights(s, grid, h)。行为评估点，列为原始观测。
# outer() 计算两两距离；每行减去最大对数权重，避免权重整体下溢。
gaussian_weights <- function(s, grid, h) {
  log_weights <- -0.5 * (outer(grid, s, "-") / h)^2
  exp(log_weights - apply(log_weights, 1L, max))
}

# 用法：monotone_windows(sort(s), m = 5)。s 已按 S 升序排列。
# 扫描至少 m 个观测的窗口。Q 是窗口内 S 离其均值的平方和的平方根。
# 用累计和求窗口均值和 Q；返回候选窗口边界及可复用的几何量。
monotone_windows <- function(s, m) {
  n <- length(s)
  # 中心化并缩放 S，避免大原始坐标在二次矩相减时丢失精度；bQ 对此变换不变。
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

# 用法：monotone_stat(y, windows)。y 与窗口构建时的 S 排序一致。
# 最小二乘斜率 b = sum((S - mean(S)) * Y) / Q^2。
# 代入 -bQ 后只需两组累计和。返回 Hsiao 式 (4) 的最大标准化反向斜率。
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

# 用法：monotonicity_test_layer(s, y, B = 999, alpha = 0.05, m = NULL)。
# m 默认取 max(3, floor(5% 的样本量))，以便小层仍有可拟合的窗口。
# 核回归去趋势后，固定排序后的 S，仅有放回重抽残差来计算 T_m*。
# 这是 Hsiao §3.3 的残差 bootstrap，依赖组内同分布误差等条件。
monotonicity_test_layer <- function(s, y, B, alpha, m) {
  n <- length(s)
  if (is.null(m)) m <- max(3L, floor(0.05 * n))
  if (n < m || length(unique(s)) < 3L || length(unique(y)) < 2L) {
    return(layer_result(detail = "窗口过大，或 S/Y 缺少足够变异。"))
  }
  ordered <- order(s)
  s <- s[ordered]
  y <- y[ordered]
  h <- undersmoothed_bw(s)
  windows <- monotone_windows(s, m)
  observed <- monotone_stat(y, windows)
  if (!is.finite(observed) || !is.finite(h) || h <= 0) {
    return(layer_result(detail = "无法计算有效窗口或带宽。"))
  }
  weights <- gaussian_weights(s, s, h)
  mu_hat <- kernel_mean(weights, y)
  residuals <- y - mu_hat
  if (any(!is.finite(residuals))) return(layer_result(detail = "核回归残差不全为有限值。"))
  boot <- replicate(B, monotone_stat(residuals[sample.int(n, replace = TRUE)], windows))
  if (any(!is.finite(boot))) return(layer_result(detail = "无法校准窗口统计量。"))
  layer_result(statistic = observed, p_value = (1 + sum(boot >= observed)) / (B + 1),
               critical = unname(quantile(boot, 1 - alpha)),
               detail = sprintf("最小窗口 m=%d；带宽 %.4g。", m, h))
}

# 用法：AssumptionCheck1(analysis_data, method = "robust", B = 999L)。
# naive 复现 Jobs_new.R §6.1：在治疗组拟合 Y ~ S + W，只读 S 的斜率。
# 单一平均斜率会漏掉局部下降；robust 按层在治疗组扫描多个窗口（Hsiao §3.3）。
# C1 对应 Knowlton 的治疗组条件；Hsiao A2 的完整检验还要求另测对照组。
AssumptionCheck1 <- function(analysis_data, method = c("robust", "naive"), alpha = 0.05,
                             B = 999L, min_arm_n = 20L, m = NULL,
                             strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  method <- match.arg(method)
  check_alpha(alpha)
  check_count(min_arm_n, "min_arm_n", 3L)
  if (method == "naive") {
    # naive 的目标是整个治疗组，用一行结果报告，W 仍进入线性模型。
    overall_strata <- list(by_row = rep("all", nrow(analysis_data)), breaks = list(), possible = 1)
    return(collect_layer_checks(analysis_data, overall_strata, method, alpha, function(d, rows) {
      predictors <- paste0("`", c("S", w_columns(d)), "`")
      fit <- lm(reformulate(predictors, "Y"), data = d[rows$treatment, , drop = FALSE])
      if (anyNA(coef(fit)) || df.residual(fit) < 1L) {
        return(layer_result(detail = "治疗组线性回归秩不足或无残差自由度。"))
      }
      slope <- unname(coef(fit)["S"])
      layer_result(statistic = slope, holds = slope >= 0, detail = "治疗组调整 W 后的 S 斜率。")
    }))
  }
  check_count(B, "B", 2L)
  if (!is.null(m)) check_count(m, "m", 3L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    index <- rows$treatment
    if (length(index) < min_arm_n) return(layer_result(detail = "治疗组人数不足。"))
    monotonicity_test_layer(d$S[index], d$Y[index], B, alpha, m)
  }, B = B)
}

# 用法：AssumptionCheck2(analysis_data, method = "naive")。
# naive 复现 Jobs_new.R §6.3：经验生存曲线任一点反向就标为 FALSE。
# robust 用 Hsiao §3.1 的一阶随机占优检验。经验 CDF 的最大差在观测跳点上精确取得。
# min_arm_n 是每层每组门槛。A1 的理论校准以连续和共同紧支持为前提。
AssumptionCheck2 <- function(analysis_data, method = c("robust", "naive"), alpha = 0.05,
                             min_arm_n = 20L, strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  method <- match.arg(method)
  check_alpha(alpha)
  check_count(min_arm_n, "min_arm_n", 2L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    n <- lengths(rows)
    if (any(n < min_arm_n)) return(layer_result(detail = "至少一组人数不足。"))
    s0 <- d$S[rows$control]
    s1 <- d$S[rows$treatment]
    grid <- sort(unique(c(s0, s1)))
    if (length(grid) < 2L) return(layer_result(detail = "S 没有变异。"))
    difference <- ecdf(s1)(grid) - ecdf(s0)(grid)
    violation <- max(difference)
    if (method == "naive") {
      return(layer_result(statistic = violation, holds = violation <= 0,
                          detail = "最大反向生存概率差。"))
    }
    statistic <- sqrt(1 / sum(1 / n)) * violation
    note <- if (anyDuplicated(d$S)) "存在并列 S；连续支持校准需谨慎解释。" else ""
    layer_result(statistic, p_value = exp(-2 * statistic^2),
                 critical = sqrt(-log(alpha) / 2), detail = note)
  })
}

# 用法：naive_outcome_grid(analysis_data, 50, 1000)。返回 JOBS 风格的 S/W 笛卡尔网格。
# S 用两组总体共同范围，W 用各边际的 20%、50%、80% 分位数。
# max_w_points 限制 W 笛卡尔组合数；超过上限时由调用方报告无法判断。
naive_outcome_grid <- function(data, grid_n, max_w_points) {
  rows <- arm_rows(data)
  ranges <- lapply(rows, function(index) range(data$S[index]))
  lower <- max(ranges$control[1L], ranges$treatment[1L])
  upper <- min(ranges$control[2L], ranges$treatment[2L])
  if (lower >= upper) stop("两组总体 S 的共同范围不足。", call. = FALSE)
  w_grid <- lapply(data[w_columns(data)], function(x) {
    unique(quantile(x, c(0.2, 0.5, 0.8), names = FALSE))
  })
  if (prod(lengths(w_grid)) > max_w_points) {
    stop("naive C3 的 W 网格组合超过 max_w_points。", call. = FALSE)
  }
  expand.grid(c(list(S = seq(lower, upper, length.out = grid_n)), w_grid),
              KEEP.OUT.ATTRS = FALSE)
}

# 用法：kernel_mean(weights, y, counts)。权重矩阵的列与 y 一一对应。
# counts 是一次组内 bootstrap 中每条原始观测被抽中的次数。
# 用重数重加权等价于把对应行复制到 bootstrap 数据中再进行核平滑。
kernel_mean <- function(weights, y, counts = rep(1, length(y))) {
  numerator <- drop(weights %*% (counts * y))
  denominator <- drop(weights %*% counts)
  numerator / denominator
}

# 用法：conditional_mean_test_layer(s0, y0, s1, y1, 999, .05, 101, 5)。
# 在共同 S 范围内等距取 grid_n 个点。两组各至少有 min_local_n 个观测落在该点
# 两倍带宽内才纳入检验。固定原样本的带宽，以及筛选后的网格，做组内 bootstrap。
conditional_mean_test_layer <- function(s0, y0, s1, y1, B, alpha, grid_n, min_local_n) {
  n0 <- length(s0)
  n1 <- length(s1)
  lower <- max(min(s0), min(s1))
  upper <- min(max(s0), max(s1))
  if (lower >= upper || length(unique(s0)) < 3L || length(unique(s1)) < 3L) {
    return(layer_result(detail = "两组共同 S 范围不足，或 S 的不同取值太少。"))
  }
  h0 <- undersmoothed_bw(s0)
  h1 <- undersmoothed_bw(s1)
  if (any(!is.finite(c(h0, h1))) || min(h0, h1) <= 0) {
    return(layer_result(detail = "无法估计有效带宽。"))
  }
  grid <- seq(lower, upper, length.out = grid_n)
  supported <- rowSums(abs(outer(grid, s0, "-")) <= 2 * h0) >= min_local_n &
    rowSums(abs(outer(grid, s1, "-")) <= 2 * h1) >= min_local_n
  fraction <- mean(supported)
  if (sum(supported) < 2L) {
    return(layer_result(grid_fraction = fraction, detail = "共同范围内可比较的网格点不足。"))
  }
  weights0 <- gaussian_weights(s0, grid[supported], h0)
  weights1 <- gaussian_weights(s1, grid[supported], h1)
  # 统计量沿用 Hsiao §3.5 的方向 μ0-μ1；正值大表示治疗组在某处更差。
  scale <- sqrt(1 / (1 / n0 + 1 / n1))
  difference <- kernel_mean(weights0, y0) - kernel_mean(weights1, y1)
  observed <- scale * max(difference)
  if (!is.finite(observed)) {
    return(layer_result(grid_fraction = fraction, detail = "无法计算有限的核回归差。"))
  }
  boot <- replicate(B, {
    counts0 <- tabulate(sample.int(n0, replace = TRUE), nbins = n0)
    counts1 <- tabulate(sample.int(n1, replace = TRUE), nbins = n1)
    boot_difference <- kernel_mean(weights0, y0, counts0) -
      kernel_mean(weights1, y1, counts1)
    # 逐点减去观测差，随后取最大值。顺序决定 bootstrap 的零假设校准。
    scale * max(boot_difference - difference)
  })
  boot <- boot[is.finite(boot)]
  note <- sprintf("共同范围 [%g, %g]；入检网格 %d/%d；带宽 %.4g/%.4g；有效抽样 %d/%d。",
                  lower, upper, sum(supported), grid_n, h0, h1, length(boot), B)
  if (length(boot) < max(2, ceiling(0.8 * B))) {
    return(layer_result(statistic = observed, grid_fraction = fraction,
                        detail = paste("有效重抽样不足。", note)))
  }
  # 不成功的重抽样按可能超越观测统计量计入，给出保守的 Monte Carlo p 值。
  p <- (1 + sum(boot >= observed) + (B - length(boot))) / (B + 1)
  critical <- unname(quantile(c(boot, rep(Inf, B - length(boot))), 1 - alpha, type = 1))
  layer_result(observed, p_value = p, critical = critical, grid_fraction = fraction, detail = note)
}

# 用法：AssumptionCheck3(analysis_data, method = "robust", B = 999L)。
# naive 复现 Jobs_new.R §6.4 的线性模型与总体 S/W 网格。线性形状可掩盖局部负差，
# 总体 S 重叠也可能在部分 W 外推，且微小负差会直接触发标记。
# robust 依 Hsiao §3.5 在层内分别估计两条曲线，并用分组居中 bootstrap 校准。
# grid_n = NULL 时 naive 用 50 个 S 点，robust 用 101 个。min_arm_n 是每层每组人数门槛。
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
      if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "至少一组人数不足。"))
      tryCatch({
        grid <- naive_outcome_grid(d, grid_n, max_w_points)
        difference <- outcome_contrast(fit_outcome_model(d), grid)
        layer_result(statistic = min(difference), holds = all(difference >= 0),
                     detail = sprintf("最小治疗组减对照组预测差；评估了 %d 个网格点。", nrow(grid)))
      }, error = function(e) layer_result(detail = conditionMessage(e)))
    }))
  }
  check_count(B, "B", 2L)
  check_count(min_local_n, "min_local_n", 2L)
  collect_layer_checks(analysis_data, strata, method, alpha, function(d, rows) {
    if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "至少一组人数不足。"))
    conditional_mean_test_layer(d$S[rows$control], d$Y[rows$control],
                                d$S[rows$treatment], d$Y[rows$treatment],
                                B, alpha, grid_n, min_local_n)
  }, B = B)
}

# 用法：AssumptionCheck4(analysis_data, min_arm_n = 20L)。
# 在同一 W 层比较样本极值。Knowlton §2.3 还要求 S 连续且有有限区间支持；
# 有至少三个不同观测值只是最低可用条件，样本范围无法验证总体支持。
AssumptionCheck4 <- function(analysis_data, min_arm_n = 20L,
                             strata = make_w_strata(analysis_data)) {
  validate_analysis_data(analysis_data)
  check_count(min_arm_n, "min_arm_n", 2L)
  collect_layer_checks(analysis_data, strata, "coverage", NA_real_, function(d, rows) {
    if (any(lengths(rows) < min_arm_n)) return(layer_result(detail = "至少一组人数不足。"))
    s0 <- d$S[rows$control]
    s1 <- d$S[rows$treatment]
    support_covered <- min(s1) <= min(s0) && max(s1) >= max(s0)
    status <- if (min(length(unique(s0)), length(unique(s1))) < 3L) NA else support_covered
    detail <- sprintf("对照组 [%g, %g]；治疗组 [%g, %g]；两组不同 S 取值数 %d/%d。",
                      min(s0), max(s0), min(s1), max(s1),
                      length(unique(s0)), length(unique(s1)))
    layer_result(holds = status, detail = detail)
  })
}

# 用法：checks <- check_assumptions(analysis_data, B = 999L, include_naive = TRUE)。
# B 是 C1 和 C3 各自每层的 bootstrap 次数；C2 用理论临界值。
# robust 与 naive 并列保存；是否进入正式异质性分析只参考 robust 和 C4。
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
       C5 = "涉及不可观测的潜在量，无法用当前数据验证。",
       C6 = "给定共享评分时，原 W 不再影响 Delta(W) 和 Delta_S(W)；本脚本记录此方法假设。")
}

# 第 6 步：正式或探索性的异质性分析 -------------------------------------------

# 用法：heterogeneity_gate(checks)。checks 是同一份数据的 check_assumptions() 输出。
# 未检出只代表已有样本下的诊断结果。默认正式分析要求计划层都有足够信息，
# 同时要求 C3 的共同范围网格完整、C4 的样本覆盖未出现反向，以及 Holm 分辨率足够。
heterogeneity_gate <- function(checks) {
  requirements <- c(checks$robust, list(C4 = checks$C4))
  reasons <- character()
  for (condition in names(requirements)) {
    result <- requirements[[condition]]
    if (result$flagged_layers > 0) reasons <- c(reasons, paste(condition, "有层被标记"))
    if (result$testable_layers < result$observed_layers || result$empty_layers > 0) {
      reasons <- c(reasons, paste(condition, "有空层或无法判断的层"))
    }
    if (!result$bootstrap_resolution_ok) {
      reasons <- c(reasons, paste(condition, "需增加 B 才能达到 Holm 阈值"))
    }
  }
  fractions <- checks$robust$C3$by_layer$grid_fraction
  if (any(fractions < 1, na.rm = TRUE)) reasons <- c(reasons, "C3 的共同 S 网格覆盖不完整")
  list(eligible = !length(reasons), reasons = reasons)
}

# 用法：require_analysis_package("cohetsurr")。异质性分析调用时才检查相应依赖。
require_analysis_package <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    install.packages(package, repos = "https://cloud.r-project.org")
    if (!requireNamespace(package, quietly = TRUE)) {
      stop(sprintf("无法加载 %s，请检查安装信息。", package), call. = FALSE)
    }
  }
}

# 用法：heterogeneity_grid(analysis_data, W.grid = NULL, max_grid_points = 1000)。
# cohetsurr 的 W.grid 每列提供该列 W 的候选值，包内再构造笛卡尔积。
# 默认沿用 JOBS 的 20%、50%、80% 分位数。二元数值列只提供已观测的 0 和 1。
# NA 可用于填充不同长度的列；上限防止意外运行巨大的组合网格。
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
      stop("W.grid 必须是按 W 列顺序给出的数值矩阵。", call. = FALSE)
    }
    if (!is.null(colnames(W.grid)) && !identical(colnames(W.grid), w)) {
      stop("W.grid 的列名和顺序必须与 analysis_data 中的 W 一致。", call. = FALSE)
    }
  }
  counts <- colSums(!is.na(W.grid))
  if (any(counts == 0L) || prod(counts) > max_grid_points) {
    stop("请缩小 W.grid，确保每列有值且组合数不超过 max_grid_points。", call. = FALSE)
  }
  colnames(W.grid) <- w
  W.grid
}

# 用法：heterogeneity_analysis(analysis_data, checks = checks)。
# checks 来自同一份 analysis_data；省略时脚本会先做正式假设诊断。
# exploratory = TRUE 可以明确继续未通过筛查的数据。W.grid 用于指定报告点。
# 单个连续 W：Tutorial 的 hetsurr 核方法，type 参数仅用于多个 W。
# 多个 W：Knowlton 的 cohetsurr，type 可选 "model"、"two step" 或 "both"。
# variance/test 控制包是否估计不确定性及检验异质性。返回包的原始结果。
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
  if (!length(w)) stop("异质性分析需要至少一个 W。", call. = FALSE)
  if (is.null(checks) && !exploratory) {
    checks <- check_assumptions(analysis_data, include_naive = FALSE)
  }
  gate <- if (is.null(checks)) NULL else heterogeneity_gate(checks)
  if (!exploratory && !gate$eligible) {
    return(list(status = "正式分析未运行", gate = gate, fit = NULL))
  }

  data <- analysis_data
  rows <- arm_rows(data)
  if (any(lengths(rows) < 3L)) stop("异质性分析要求两组各至少三人。", call. = FALSE)
  varies <- function(index) vapply(data[index, w, drop = FALSE],
                                   function(x) length(unique(x)) > 1L, logical(1))
  if (!all(varies(rows$control) & varies(rows$treatment))) {
    stop("异质性分析要求每个 W 在两组内都有变异。", call. = FALSE)
  }
  if (length(w) == 1L) {
    require_analysis_package("hetsurr")
    control_data <- data[rows$control, , drop = FALSE]
    treatment_data <- data[rows$treatment, , drop = FALSE]
    if (!is.null(W.grid) && (!is.numeric(W.grid) || !is.null(dim(W.grid)) ||
        !length(W.grid) || length(W.grid) > max_grid_points || any(!is.finite(W.grid)))) {
      stop("单个 W 的 W.grid 应为长度不超过 max_grid_points 的有限数值向量。", call. = FALSE)
    }
    if (test && !is.null(W.grid) && length(unique(W.grid)) < 2L) {
      stop("异质性检验至少需要两个不同的 W 网格点。", call. = FALSE)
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
      stop("异质性检验至少需要两个不同的 W 网格点。", call. = FALSE)
    }
    require_analysis_package("cohetsurr")
    # W.mat 保留列名。与 Jobs_new.R 一样，包执行估计、区间和总体异质性检验。
    fit <- cohetsurr::complex.heterogeneity(
      y = data$Y, s = data$S, a = data$Z, W.mat = as.matrix(data[w]),
      type = type, variance = variance, test = test, W.grid = grid
    )
    method <- paste("cohetsurr:", type)
  }
  list(status = if (exploratory) "探索性分析" else "正式分析", method = method,
       gate = gate, fit = fit)
}

# 从 CSV 开始的完整调用顺序（替换示例列名及文件路径后，逐行执行）：
# analysis_data <- read_analysis_data("trial.csv", y = "primary_outcome",
#   z = "arm", s = "surrogate", w = c("age", "baseline"),
#   y_direction = "lower", s_direction = "higher")
# quicklook(analysis_data, estimate = TRUE, p.value = TRUE, statistic = TRUE)
# set.seed(20261203)  # 固定 R 的随机数种子，便于重现 bootstrap。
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
