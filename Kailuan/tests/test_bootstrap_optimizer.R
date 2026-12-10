# Each bootstrap replicate must run the selected optimizer once and no other.
# Run in a fresh process: Rscript Kailuan/tests/test_bootstrap_optimizer.R
args <- commandArgs(FALSE)
script <- gsub("~+~", " ", sub("^--file=", "", args[grepl("^--file=", args)]), fixed = TRUE)
setwd(file.path(dirname(normalizePath(script)), "..", "code"))
suppressPackageStartupMessages({library(msm); library(data.table)})
source("functions.R", encoding = "UTF-8")
Q <- rbind(c(0, .1, 0, 0), c(0, 0, .1, 0), c(0, 0, 0, .1), c(0, 0, 0, 0))
# Literal arguments: the refit re-evaluates the stored call, as in field_em_bfgs().
models <- list(
  nlm = msm(state ~ months, subject = ptnum, data = msm::psor, qmatrix = Q, center = FALSE,
            opt.method = "nlm", stepmax = 1, gradtol = 1e-8, steptol = 1e-8, iterlim = 10000),
  BFGS = msm(state ~ months, subject = ptnum, data = msm::psor, qmatrix = Q, center = FALSE,
             opt.method = "optim", method = "BFGS",
             control = list(maxit = 10000, reltol = 1e-12, fnscale = 806)))
calls <- character()
original <- getFromNamespace("msm.optim", "msm")
assignInNamespace("msm.optim", function(opt.method, ...) {
  calls <<- c(calls, opt.method)
  original(opt.method, ...)
}, ns = "msm")
stat <- function(m) as.numeric(pmatrix.msm(m, t = 5, ci = "none")[1, 2:4])
for (method in names(models)) {
  calls <- character()
  draws <- tongren_boot_replicates(models[[method]], stat, 4L, 1L, 703L)
  audit <- attr(draws, "bootstrap_audit")
  stopifnot(length(draws) == 4L, all(audit$optimizer == method), all(audit$passed_gate),
            all(is.na(audit$gate_cross)), length(calls) == 4L,
            all(calls == if (method == "nlm") "nlm" else "optim"))
  cat("PASS:", method, "selected; 4 replicates =", length(calls), "optimizations, all", unique(calls), "\n")
}
# A failed replicate must be rejected, not silently counted.
bad <- models$nlm; bad$opt$code <- 4L
stopifnot(!gate_bootstrap(bad, "nlm")$passed_gate)
bad <- models$nlm; bad$opt$hessian <- -bad$opt$hessian
stopifnot(!gate_bootstrap(bad, "nlm")$passed_gate)
bad <- models$nlm; bad$deriv <- bad$deriv + 50
stopifnot(!gate_bootstrap(bad, "nlm")$passed_gate)
cat("PASS: bad termination code, indefinite Hessian and unconverged gradient are rejected\n")
