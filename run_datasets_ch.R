# 用法：在 RStudio 中 Source 本文件，或运行 Rscript run_datasets.R。
# 在下方按数据集追加分析区段；通用分析函数由同目录的 pipeline.R 提供。

# Source 时从 ofile 取本文件路径；Rscript 则通过 --file 提供脚本路径。
script_path <- if (sys.nframe() > 0L) sys.frame(1L)$ofile else NULL
if (is.null(script_path)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) script_path <- sub("^--file=", "", file_arg[1L])
}
script_dir <- if (is.null(script_path)) getwd() else dirname(normalizePath(script_path))
source(file.path(script_dir, "pipeline.R"))

# 用法：reference <- tutorial_pte_with_w(jobs_analysis)。
# Tutorial §4.4 的多维 W 参数模型给出 Delta(w) 与 Delta_S(w)。
# 将两项效应都对对照组的经验 W 分布取平均，再计算比例。
# 在 cohetsurr 的参数模型中两项效应均为 W 的线性函数，因此在对照组 W 均值
# 上计算等价于在每位对照组参与者的 W 上计算后取平均。
tutorial_pte_with_w <- function(analysis_data) {
  w <- w_columns(analysis_data)
  if (length(w) < 2L) stop("这个 Tutorial 对照需要至少两列 W。", call. = FALSE)
  control_w <- analysis_data[analysis_data$Z == 0, w, drop = FALSE]
  w_grid <- matrix(colMeans(control_w), nrow = 1L, dimnames = list(NULL, w))
  reference <- heterogeneity_analysis(
    analysis_data, exploratory = TRUE, type = "model",
    W.grid = w_grid, variance = FALSE, test = FALSE
  )
  # return.grid 只有一行。转成标量，供总体 PTE 表格直接对照。
  as.list(vapply(reference$fit$return.grid[c("delta", "delta.s", "R.s")],
                 as.numeric, numeric(1L)))
}

# 用法：compare_pte_with_w(jobs_pte, jobs_reference)。
# Pipeline 的 Delta 是原始组间均值差，Tutorial 的 Delta 是按对照组 W
# 标准化的模型估计。两列 Delta_S 都以对照组 W 为目标。
compare_pte_with_w <- function(pte, reference) {
  result <- data.frame(
    quantity = pte$estimates$quantity,
    pipeline_observed_delta = pte$estimates$estimate,
    tutorial_control_W = unlist(reference[c("delta", "delta.s", "R.s")], use.names = FALSE)
  )
  result$difference <- result$pipeline_observed_delta - result$tutorial_control_W
  result
}

# 用法：jobs_heterogeneity <- run_dataset_heterogeneity(jobs_analysis, jobs_checks)。
# 复用已有 C1–C4 结果。筛查不足时继续做探索性分析，并报告原因。
# 两种模型都在各 W 的 20%、50%、80% 分位数组合上报告结果。
run_dataset_heterogeneity <- function(analysis_data, checks) {
  gate <- heterogeneity_gate(checks)
  result <- heterogeneity_analysis(
    analysis_data, checks = checks, exploratory = !gate$eligible,
    type = "both", variance = TRUE, test = TRUE
  )
  cat(result$status, "\n")
  if (!gate$eligible) {
    cat("正式分析筛查结果\n")
    writeLines(paste("-", gate$reasons))
  }

  # 控制台仅显示效应、PTE 及其区间。完整网格和方差保存在 result$fit。
  columns <- c(w_columns(analysis_data), "delta", "delta.s", "R.s", "R.s.lower", "R.s.upper",
               "delta.two.step", "delta.s.two.step", "R.s.two.step",
               "R.s.lower.two.step", "R.s.upper.two.step")
  print(result$fit$return.grid[columns], digits = 5L, row.names = FALSE)
  cat("总体异质性检验\n")
  tests <- data.frame(method = c("参数模型 F 检验", "Two-stage 总体检验"),
                      p_value = as.numeric(result$fit$pval))
  print(tests, row.names = FALSE)
  invisible(result)
}

# 数据集 1：Rsurrogate::d_example ---------------------------------------------
# 使用 Tutorial 的第一组替代指标 s0.a/s1.a。0 = 对照组，1 = 治疗组。
data("d_example", package = "Rsurrogate")
d_example_raw <- with(d_example, data.frame(
  Y = c(y0, y1),
  Z = rep(0:1, times = c(length(y0), length(y1))),
  S = c(s0.a, s1.a)
))

# 直接把包里的数据框交给 read_analysis_data() 做统一清理和校验。
# 此示例没有基线协变量，因此 w = character()，C1–C4 用总体单层。
d_example_analysis <- read_analysis_data(
  d_example_raw, y = "Y", z = "Z", s = "S", w = character(),
  y_direction = "higher", s_direction = "higher"
)

cat("\n[d_example] 快速查看\n")
# 在交互环境中绘图；命令行运行时显示 Spearman 结果。
d_example_quicklook <- quicklook(d_example_analysis, statistic = TRUE, draw = interactive())

cat("\n[d_example] 总体 PTE\n")
set.seed(1)
d_example_pte <- PTE_estimate(d_example_analysis, alpha = 0.05, B = 999L)
print(d_example_pte$estimates, row.names = FALSE)

# 用 Tutorial 的线性模型对照三个点估计，保留差值供检查。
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

cat("\n[d_example] C1–C4 假设诊断\n")
set.seed(5)
d_example_checks <- check_assumptions(d_example_analysis, alpha = 0.05, B = 999L)
print(d_example_checks$summary)
# 逐层结果示例：d_example_checks$robust$C2$by_layer
# 简单诊断示例：d_example_checks$naive$C2$by_layer
# 此数据集没有 W，因此分析到总体诊断为止。

# 数据集 2：mediation::jobs ---------------------------------------------------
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

cat("\n[JOBS] Tutorial 对照（按对照组 W 标准化）\n")
jobs_reference <- tutorial_pte_with_w(jobs_analysis)
jobs_comparison <- compare_pte_with_w(jobs_pte, jobs_reference)
print(jobs_comparison, row.names = FALSE)

cat("\n[JOBS] 按基线抑郁分数和经济困难程度分层检查 C1–C4\n")
# 两列 W 各切成五个等宽区间。C1 正式检验要求层内治疗组至少 20 人，
# C2–C4 要求层内两组各至少 20 人。C1–C3 的有效 p 值分别做 Holm 校正。
set.seed(10088)
jobs_checks <- check_assumptions(jobs_analysis, alpha = 0.05, B = 999L, min_arm_n = 20L)
print(jobs_checks$summary)
# 查看逐层结果，如 jobs_checks$robust$C1$by_layer 和 jobs_checks$C4$by_layer。

cat("\n[JOBS] 按基线抑郁分数和经济困难程度的异质性分析\n")
# 网格中的 W1 是基线抑郁分数，W2 是经济困难程度。
set.seed(10090)
jobs_heterogeneity <- run_dataset_heterogeneity(jobs_analysis, jobs_checks)

# 数据集 3：speff2trial::ACTG175 ----------------------------------------------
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

cat("\n[ACTG175] Tutorial 对照（按对照组 W 标准化）\n")
actg175_reference <- tutorial_pte_with_w(actg175_analysis)
actg175_comparison <- compare_pte_with_w(actg175_pte, actg175_reference)
print(actg175_comparison, row.names = FALSE)

cat("\n[ACTG175] 按基线年龄和基线 CD4 分层检查 C1–C4\n")
# 使用两臂中的完整病例，沿用同一套等宽分层、样本量门槛和校正规则。
set.seed(10089)
actg175_checks <- check_assumptions(actg175_analysis, alpha = 0.05, B = 999L, min_arm_n = 20L)
print(actg175_checks$summary)
# 查看逐层结果，如 actg175_checks$robust$C3$by_layer 和 actg175_checks$C4$by_layer。

cat("\n[ACTG175] 按基线年龄和基线 CD4 的异质性分析\n")
set.seed(10091)
actg175_heterogeneity <- run_dataset_heterogeneity(actg175_analysis, actg175_checks)
