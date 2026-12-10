# 诊断：msm 1.8.2 解析梯度是否因长观测间隔失真
# 用法（Windows，项目自带 R）：
#   set R_LIBS_USER=C:\path\to\Kailuan\library
#   C:\path\to\Kailuan\runtime\R-4.4.3\bin\Rscript.exe diagnose_msm_gradient.R "<候选模型 rds>" 4
# 候选模型在 process_cx8 下的 fit_candidates\<哈希>\ 目录中，例如
#   Time_homogeneous_Markov_nlm_msm_auto.rds
#   Piecewise_constant_Markov_nlm_msm_auto.rds
# 必须在全新 R 进程里运行，不要先 source functions.R（它可能替换 msm 的 grad.msm）。

suppressPackageStartupMessages({
  library(msm); library(data.table); library(numDeriv)
})
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("请给出候选模型 rds 路径。")
max_gap <- if (length(args) >= 2) as.numeric(args[2]) else 4
cat("msm version:", as.character(packageVersion("msm")), "\n")

m <- readRDS(args[1])
lik <- getFromNamespace("lik.msm", "msm")
grd <- getFromNamespace("grad.msm", "msm")
margs <- function(data, cmodel) list(msmdata = data, qmodel = m$qmodel, qcmodel = m$qcmodel,
  cmodel = cmodel, hmodel = m$hmodel, paramdata = m$paramdata)
fn <- function(t, a) as.numeric(do.call(lik, c(list(t), a)))
gr <- function(t, a) as.numeric(do.call(grd, c(list(t), a)))
theta <- unname(m$estimates[m$paramdata$optpars])

# ---- 1. 观测间隔与 ||Q t|| ----
mf <- m$data$mf
d <- data.table(patientid = mf[["(subject)"]], time_years = mf[["(time)"]],
                state = as.integer(mf[["(state)"]]), obstype = as.integer(mf[["(obstype)"]]))
cov_cols <- grep("^\\(", names(mf), invert = TRUE, value = TRUE)
for (k in cov_cols) d[[k]] <- mf[[k]]
setorder(d, patientid, time_years)
d[, next_time := shift(time_years, type = "lead"), by = patientid]
gap <- d[!is.na(next_time), next_time - time_years]
Q <- unclass(qmatrix.msm(m, covariates = 0, ci = "none"))
rmax <- max(-diag(as.matrix(Q)))
cat("\n间隔（年）分位数：\n"); print(round(quantile(gap, c(.5, .9, .99, .999, 1)), 2))
cat(sprintf("Q 最大行速率 %.3f/年；最长间隔 %.1f 年；max ||Qt|| ≈ %.1f\n",
            rmax, max(gap), rmax * max(gap)))
cat(sprintf("间隔 > %g 年的区间数：%d（占 %.2f%%）\n", max_gap, sum(gap > max_gap),
            100 * mean(gap > max_gap)))
cat("Q 的特征值：", format(signif(eigen(as.matrix(Q), only.values = TRUE)$values, 4)), "\n")

# ---- 2. 把长间隔等分，插入与 S1-S4 相容的删失行（似然不变） ----
split_long_intervals <- function(d, max_gap, code) {
  long <- d[!is.na(next_time) & next_time - time_years > max_gap]
  if (!nrow(long)) return(d[, !"next_time"])
  long[, n_ins := as.integer(ceiling((next_time - time_years) / max_gap)) - 1L]
  ins <- long[rep(seq_len(.N), n_ins)]
  ins[, j := seq_len(.N), by = .(patientid, time_years)]
  # 协变量（如 timeperiod）沿用区间起点行，与 msm 的分段常数约定一致
  ins[, time_years := time_years + j * (next_time - time_years) / (n_ins + 1L)]
  ins[, `:=`(state = code, obstype = 1L)]
  out <- rbind(d, ins[, names(d), with = FALSE])
  setorder(out, patientid, time_years)
  stopifnot(!anyDuplicated(out[, .(patientid, time_years)]))
  out[, !"next_time"]
}
cens <- as.integer(names(m$cmodel$states_list))
cens_states <- unname(lapply(m$cmodel$states_list, as.integer))
split_code <- as.integer(max(c(cens, nrow(Q))) * 2L + 1L)
ds <- split_long_intervals(d, max_gap, split_code)
cat(sprintf("\n插入切分行 %d 行（代码 %d，相容状态 S1-S4）\n", nrow(ds) - nrow(d), split_code))

cov_formula <- if (length(cov_cols)) reformulate(cov_cols) else NULL
m_split <- msm(state ~ time_years, subject = patientid, data = ds,
  qmatrix = as.matrix(Q), obstype = obstype, exacttimes = FALSE,
  censor = c(cens, split_code), censor.states = c(cens_states, list(1:4)),
  covariates = cov_formula, center = FALSE, fixedpars = TRUE)

a0 <- margs(m$data, m$cmodel)
a1 <- margs(m_split$data, m_split$cmodel)
L0 <- fn(theta, a0); L1 <- fn(theta, a1)
cat(sprintf("-2LL 原数据 %.6f | 切分后 %.6f | 差 %.2e（应接近 0）\n", L0, L1, L1 - L0))

# ---- 3. 解析梯度 vs 似然的数值梯度 ----
compare <- function(a, tag) {
  g_ana <- gr(theta, a)
  g_num <- numDeriv::grad(function(t) fn(t, a), theta)
  J <- numDeriv::jacobian(function(t) gr(t, a), theta)
  asym <- max(abs(J - t(J))) / max(1, max(abs(J)))
  H <- (J + t(J)) / 2
  v <- tryCatch(solve(H), error = function(e) NULL)
  step_se <- if (is.null(v) || any(diag(v) <= 0)) NA_real_ else {
    se <- sqrt(2 * diag(v)); max(abs(v %*% (g_ana - g_num)) / se)
  }
  cat(sprintf("\n[%s]\n  max|解析梯度| = %.4g   max|数值梯度| = %.4g   max|差| = %.4g\n",
              tag, max(abs(g_ana)), max(abs(g_num)), max(abs(g_ana - g_num))))
  cat(sprintf("  Jacobian 不对称度 = %.3g（gate 阈值 1e-3）\n", asym))
  cat(sprintf("  梯度差折合 Newton 步 = %.4g SE（gate 阈值 0.005）\n", step_se))
  print(round(rbind(analytic = g_ana, numerical = g_num), 4))
}
compare(a0, "原数据")
compare(a1, sprintf("长间隔按 <= %g 年切分", max_gap))
