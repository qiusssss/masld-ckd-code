# Standard errors from the audited Hessian (2026-12-02).
#
# msm takes its covariance matrix from the Hessian that nlm builds by finite differences. The gate
# compares those standard errors with the ones from the independent Richardson Hessian and requires
# agreement within 1%. On the Kailuan data two 03 sensitivity fits sat at the optimum (Newton step
# about 1e-5 SE, RDM about 1e-10, scaled condition 45-62, likelihood and Hessian checks passed) and
# failed only that comparison: the nlm Hessian was off by 1-3% along sparse transitions.
#
# For a fit whose ONLY failed check is that comparison, the covariance matrix, confidence limits and
# derived msm summaries are rebuilt from the audited Hessian, and the full gate (including the restart
# from 0.25 SE) is run again on the rebuilt fit. Accepted fits are marked se_source = "audited Hessian".
# Fits that pass, and fits that fail any other check, are not changed.
#
# This file is sourced after fit_gate.R and wraps gate_refresh, field_record_fit and gate_derivatives
# at run time. It is deliberately outside the fit recipe in cache_keys.R: fitted likelihoods, cut point
# choices, bootstrap draws and accepted fits are unchanged, so their caches stay valid. Every fit read
# from a cache passes through gate_refresh, so a fit that failed only on standard errors is rebuilt
# when it is next read, and the rebuilt fit is written back to its cache by the existing callers.

if (!isTRUE(attr(gate_refresh, "se_hessian_wrapped"))) {
  .se_hessian_base <- list(gate_refresh = gate_refresh, field_record_fit = field_record_fit,
    gate_derivatives = gate_derivatives)
}
.se_hessian_memo <- new.env()

# Rebuild every covariance-based part of an msm fit from H (Hessian of -2 log L at the estimate),
# exactly as msm::msm does after optimisation.
field_use_hessian <- function(m, H) {
  p <- m$paramdata
  H <- unname((H + t(H)) / 2)
  stopifnot(nrow(H) == length(p$optpars), all(is.finite(H)), all(eigen(H, symmetric = TRUE, only.values = TRUE)$values > 0))
  cov <- matrix(0, nrow = p$npars, ncol = p$npars)
  cov[p$optpars, p$optpars] <- solve(0.5 * H)
  keep <- !duplicated(abs(p$constr))
  cov <- cov[keep, keep, drop = FALSE][abs(p$constr), abs(p$constr), drop = FALSE]
  z <- qnorm(1 - 0.5 * (1 - m$cl))
  ci <- cbind(p$params - z * sqrt(diag(cov)), p$params + z * sqrt(diag(cov)))
  ci[p$fixedpars, ] <- NA
  gexpit <- getFromNamespace("gexpit", "msm")
  for (j in 1:2) ci[, j] <- gexpit(ci[, j], p$ranges[, "lower", drop = FALSE], p$ranges[, "upper", drop = FALSE])
  p$covmat <- cov
  p$ci <- ci
  if (!is.null(p$opt)) p$opt$hessian <- H
  m$paramdata <- p
  m$covmat <- cov
  m$ci <- ci
  m$opt$hessian <- H
  m$foundse <- TRUE
  m <- getFromNamespace("msm.form.output", "msm")(m, "intens")
  base <- if (isTRUE(m$center)) "mean" else 0
  q <- msm::qmatrix.msm(m, covariates = base)
  m$Qmatrices$baseline <- q$estimates
  m$QmatricesSE$baseline <- q$SE
  m$QmatricesL$baseline <- q$L
  m$QmatricesU$baseline <- q$U
  m$sojourn <- msm::sojourn.msm(m, covariates = base)
  m
}

# The audit of gate_local, reused once for the rebuilt fit (its stored Hessian is then the audit itself).
gate_derivatives <- function(m, theta, stored_H = NULL) {
  memo <- .se_hessian_memo$value
  if (!is.null(memo) && identical(unname(theta), memo$theta) && identical(stored_H, memo$H) &&
      identical(m$minus2loglik, memo$minus2loglik)) {
    .se_hessian_memo$value <- NULL
    return(memo$audit)
  }
  .se_hessian_base$gate_derivatives(m, theta, stored_H)
}

gate_adopt_audit_hessian <- function(m, method) {
  x <- attr(m, "refit_diagnostics")
  if (is.null(x) || !identical(x$gate_version, gate_version()) || isTRUE(x$gate_H) ||
      !isTRUE(x$gate_step) || (length(x$gate_error) && nzchar(x$gate_error)) || !is.null(x$se_source))
    return(m)
  tol <- gate_limits()
  old <- options(kailuan.bounded_audit = identical(x$gradient_audit, bounded_audit_version()))
  on.exit(options(old))
  # Checks already recorded in the diagnostics need no new audit.
  recorded <- c(condition = isTRUE(x$scaled_condition <= tol[["condition"]]),
    stored_Hessian = isTRUE(x$hessian_difference <= tol[["hessian_check"]]),
    derivative_audit = isTRUE(x$gradient_difference_SE <= tol[["gradient_check_se"]]))
  if (!all(recorded)) {
    x$se_source <- "msm"
    x$se_rebuild_note <- paste("Not rebuilt; failed:", paste(names(recorded)[!recorded], collapse = ", "))
    attr(m, "refit_diagnostics") <- x
    return(m)
  }
  check <- tryCatch({
    if (!gate_code_ok(m$opt$code, method)) stop("Candidate optimizer termination code is not eligible.")
    i <- m$paramdata$optpars
    theta <- unname(m$estimates[i])
    audit <- .se_hessian_base$gate_derivatives(m, theta, m$opt$hessian)
    se_msm <- sqrt(diag(m$covmat)[i])
    other <- c(standard_errors = isTRUE(m$foundse) && length(theta) == length(audit$geometry$se) &&
        all(is.finite(se_msm) & se_msm > 0),
      condition = isTRUE(audit$geometry$condition <= tol[["condition"]]),
      derivative_audit = isTRUE(audit$reliable),
      stored_Hessian = isTRUE(audit$hessian_difference <= tol[["hessian_check"]]),
      log_likelihood = isTRUE(abs(audit$loss - m$minus2loglik) / 2 <= tol[["loglik"]]))
    se_difference <- max(abs(se_msm / audit$geometry$se - 1))
    list(other = other, se_difference = se_difference, audit = audit, theta = theta)
  }, error = function(e) {
    if (field_memory_failure(e)) stop(e)
    list(error = conditionMessage(e))
  })
  if (!is.null(check$error) || !all(check$other) || !(check$se_difference > 0.01)) {
    x$se_source <- "msm"
    x$se_rebuild_note <- if (!is.null(check$error)) check$error else if (!all(check$other))
      paste("Not rebuilt; failed:", paste(names(check$other)[!check$other], collapse = ", ")) else
      "Not rebuilt; standard errors already agree"
    if (is.null(check$error)) x$se_msm_max_rel_difference <- check$se_difference
    attr(m, "refit_diagnostics") <- x
    return(m)
  }
  rebuilt <- field_use_hessian(m, check$audit$H)
  memo_audit <- check$audit
  memo_audit$hessian_difference <- 0
  .se_hessian_memo$value <- list(theta = check$theta, H = rebuilt$opt$hessian,
    minus2loglik = rebuilt$minus2loglik, audit = memo_audit)
  local <- tryCatch(gate_local(rebuilt, method), finally = .se_hessian_memo$value <- NULL)
  y <- x
  y[names(local)] <- local
  y$se_source <- "audited Hessian"
  y$se_msm_max_rel_difference <- check$se_difference
  y$se_original_hessian_difference <- check$audit$hessian_difference
  y$se_rebuild_note <- if (isTRUE(y$gate_H && y$gate_step && y$gate_refine)) "" else y$gate_note
  attr(rebuilt, "refit_diagnostics") <- y
  rebuilt
}

gate_refresh <- function(m, method) {
  gate_adopt_audit_hessian(.se_hessian_base$gate_refresh(m, method), method)
}

field_record_fit <- function(m, optimizer, source, prior_fit = NULL) {
  gate_adopt_audit_hessian(.se_hessian_base$field_record_fit(m, optimizer, source, prior_fit), optimizer)
}

# The no-covariate reference of 04/04B keeps its model and its judgement together.
gate_single <- function(m, method) attr(gate_single_fit(m, method), "refit_diagnostics")
gate_single_fit <- function(m, method) {
  m <- gate_refresh(m, method)
  x <- attr(m, "refit_diagnostics")
  if (!identical(x$gate_version, gate_version())) {
    local <- gate_local(m, method)
    x <- c(x[setdiff(names(x), names(local))], local)
    attr(m, "refit_diagnostics") <- x
    m <- gate_adopt_audit_hessian(m, method)
    x <- attr(m, "refit_diagnostics")
  }
  x$passed_gate <- isTRUE(x$gate_H && x$gate_step && x$gate_refine)
  attr(m, "refit_diagnostics") <- x
  m
}
fit_no_covariate_reference <- function(
  panel, adjusted_fit, qmatrix, pci_cutpoints, cache_path, fingerprint
) {
  cached <- read_model_cache(cache_path)
  if (!is.null(cached) && cache_has_fingerprint(cached, fingerprint) &&
      identical(attr(cached, "refit_diagnostics")$gate_version, gate_version()) &&
      content2_fit_uses_current_likelihood(
        cached, piecewise = !is.null(pci_cutpoints)
      )) {
    if (!msm_fit_passes_gate(cached)) {
      cached <- gate_single_fit(cached, "nlm")
      save_rds_atomic(compact_msm_for_storage(cached), cache_path)
    }
    if (!msm_fit_passes_gate(cached)) stop("Reference model failed the numerical gate.")
    return(cached)
  }
  initial_q <- msm::qmatrix.msm(adjusted_fit, covariates = 0, ci = "none")
  allowed <- qmatrix != 0 & row(qmatrix) != col(qmatrix)
  initial_q[!allowed] <- 0
  diag(initial_q) <- 0
  reference <- fit_stage_model(
    panel, initial_q, NULL, constraint = NULL,
    pci_cutpoints = pci_cutpoints, optimizer = "nlm", field_path=paste0(cache_path,".partial.rds"), field_key=fingerprint,
    seed_paths = cache_path
  )
  reference <- gate_single_fit(reference, "nlm")
  reference <- stamp_analysis_fingerprint(reference, fingerprint)
  save_rds_atomic(compact_msm_for_storage(reference), cache_path)
  if (!msm_fit_passes_gate(reference)) stop("Reference model failed the numerical gate.")
  unlink(paste0(cache_path, ".partial.rds"))
  reference
}

attr(gate_refresh, "se_hessian_wrapped") <- TRUE
