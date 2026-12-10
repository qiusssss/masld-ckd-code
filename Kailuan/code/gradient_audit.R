# Derivative audit with steps scaled to each parameter's standard error (2026-12-03).
#
# The audit compares the analytic gradient with a numerical gradient of the likelihood and accepts the
# fit when the Newton step implied by their difference is at most 0.005 SE (gradient_check_se, unchanged).
# numDeriv's default step is 1e-4 * |theta|. For a parameter close to zero that step is tiny compared
# with its standard error, and rounding in -2 log L (about 5.7e5 on the Kailuan data) dominates the
# difference quotient. On site the 04B primary model (code 1, Newton step 1e-4 SE, RDM 9e-10, scaled
# condition 512, Hessian difference 0.002) failed only this check: difference 0.0086 SE, the smallest
# numDeriv step being 2.3e-6 SE. Central differences with steps of 0.1, 0.03 and 0.01 SE gave 0.026,
# 0.0024 and 0.00026 SE (pure truncation, shrinking as step^2), and the method below gave 4.7e-7 SE.
#
# The numerical gradient is now taken on the scale u = (theta - theta_hat) / SE, with Richardson
# extrapolation from a first step of 0.1 SE (halved four times), then converted back. Only that line of
# the audit changes; the analytic gradient, both Hessian checks, the restart and all tolerances are as
# before. Fits judged with this audit carry gradient_audit = gradient_audit_version().
#
# Fits saved earlier keep their judgement (decision of 2026-12-03: accepted fits are not audited again).
# A saved fit is audited again only when the old numerical gradient was the reason it failed: Newton
# step, condition number and stored-Hessian difference passed, the termination code is eligible, and
# gradient_difference_SE exceeded 0.005. The whole local gate is then run with the new audit, including
# the standard-error comparison and the 0.25 SE restart, which the earlier failure had skipped; if only
# the standard-error comparison fails, se_hessian.R rebuilds the covariance from the audited Hessian.
#
# Sourced before se_hessian.R, so that its wrappers build on these definitions. Outside the fit recipe
# in cache_keys.R: fitted models, cut point choices and bootstrap draws stay valid.

if (!isTRUE(attr(gate_refresh, "gradient_audit_wrapped"))) {
  .gradient_audit_base <- list(gate_refresh = gate_refresh, gate_local = gate_local)
}
gradient_audit_version <- function() "se_scaled_richardson_v1_20261203"
bounded_audit_version <- function() "se_scaled_bounded_richardson_v2_20261204"

audit_parameter_labels <- function(m, indices) {
  cells <- which(t(m$qmodel$imatrix) == 1L, arr.ind = TRUE)
  paths <- paste0("q", cells[, 2L], cells[, 1L])
  terms <- c("log baseline", as.character(m$qcmodel$covlabels))
  labels <- as.vector(outer(paths, terms, paste))
  label <- labels[indices]
  ifelse(is.na(label), paste("msm parameter", indices), paste0(label, " [", indices, "]"))
}

# Recompute only the failed column at a smaller symmetric step. Use both sides
# and keep the same Richardson extrapolation order and acceptance tolerances.
gate_bounded_difference <- function(fn, theta, steps, output_size, levels = 4L) {
  vapply(seq_along(theta), function(j) {
    h <- steps[j]
    for (attempt in 0:3) {
      values <- tryCatch(vapply(seq_len(levels), function(k) {
        delta <- h / 2^(k - 1L)
        plus <- minus <- theta
        plus[j] <- theta[j] + delta
        minus[j] <- theta[j] - delta
        (fn(plus) - fn(minus)) / (plus[j] - minus[j])
      }, numeric(output_size)), kailuan_audit_nonfinite = identity)
      if (!inherits(values, "error")) break
      h <- h / 2
    }
    if (inherits(values, "error")) stop(values)
    values <- matrix(values, nrow = output_size)
    for (k in seq_len(levels - 1L)) {
      factor <- 4^k
      values <- (factor * values[, -1L, drop = FALSE] - values[, -ncol(values), drop = FALSE]) / (factor - 1)
    }
    as.numeric(values)
  }, numeric(output_size))
}

gate_numerical_gradient <- function(fn, theta, se) {
  stopifnot(length(se) == length(theta), all(is.finite(se) & se > 0))
  numDeriv::grad(function(u) fn(theta + se * u), rep(0, length(theta)), method = "Richardson",
    method.args = list(eps = 0.1, d = 1e-4, zero.tol = 1e-8, r = 4, v = 2)) / se
}

# Same as fit_gate.R except the numerical gradient (marked).
gate_derivatives <- function(m, theta, stored_H = NULL) {
  args <- field_msm_args(m)
  bounded <- isTRUE(getOption("kailuan.bounded_audit"))
  checked <- function(value, t, step) {
    if (any(!is.finite(value))) {
      changed <- which(t != theta)
      location <- if (!length(changed)) "at the fitted estimates" else
        paste0("after perturbing ",
          paste(audit_parameter_labels(m, m$paramdata$optpars[changed]), collapse = ", "),
          " by ", paste(format(signif(t[changed] - theta[changed], 4)), collapse = ","))
      stop(errorCondition(paste0(step, " returned a non-finite value ", location, "; output index ",
        paste(which(!is.finite(value)), collapse = ","), "."), class = "kailuan_audit_nonfinite"))
    }
    value
  }
  fn <- function(t) checked(as.numeric(do.call(getFromNamespace("lik.msm", "msm"), c(list(t), args))),
    t, "msm likelihood")
  gr <- function(t) checked(as.numeric(do.call(field_native_score(), c(list(t), args))),
    t, "Analytic gradient in Hessian audit")
  g <- gr(theta)
  if (bounded) {
    stored_se <- if (is.matrix(m$covmat)) suppressWarnings(sqrt(diag(m$covmat)[m$paramdata$optpars])) else rep(1, length(theta))
    stored_se[!is.finite(stored_se) | stored_se <= 0] <- 1
    floor <- 64 * .Machine$double.eps * pmax(1, abs(theta))
    hess_steps <- pmax(floor, pmin(0.05, 0.02 * stored_se))
    raw_H <- gate_bounded_difference(gr, theta, hess_steps, length(theta))
    dim(raw_H) <- c(length(theta), length(theta))
  } else raw_H <- numDeriv::jacobian(gr, theta, method = "Richardson")
  asym <- max(abs(raw_H - t(raw_H))) / max(1, max(abs(raw_H)))
  if (!is.finite(asym) || asym > 1e-3) stop("Independent Hessian is materially asymmetric.")
  H <- (raw_H + t(raw_H))/2
  geo <- gate_geometry(H, g)
  numerical_g <- if (bounded) {
    steps <- pmax(floor, pmin(0.1, 0.1 * geo$se))
    gate_bounded_difference(fn, theta, steps, 1L)
  } else gate_numerical_gradient(fn, theta, geo$se)
  checked(numerical_g, theta, "Richardson numerical gradient")
  difference_g <- checked(g - numerical_g, theta, "Analytic minus numerical gradient")
  disagreement <- gate_geometry(H, difference_g)$step_se
  if (bounded) {
    check_H <- gate_bounded_difference(gr, theta, hess_steps / 2, length(theta), levels = 3L)
    dim(check_H) <- dim(raw_H)
  } else check_H <- numDeriv::jacobian(gr, theta, method = "Richardson",
    method.args = list(r = 3, d = 0.00005))
  check_H <- (check_H + t(check_H))/2
  gate_geometry(check_H, g)
  d <- sqrt(diag(H))
  numerical_H_difference <- norm((check_H-H)/outer(d,d), "2") / norm(H/outer(d,d), "2")
  difference <- if (is.null(stored_H)) 0 else {
    stopifnot(identical(dim(stored_H), dim(H)), all(is.finite(stored_H)))
    gate_geometry(stored_H, g)
    d <- sqrt(diag(H))
    norm((stored_H - H)/outer(d,d), "2") / norm(H/outer(d,d), "2")
  }
  tol <- gate_limits()
  list(H = H, g = g, geometry = geo, loss = fn(theta),
       hessian_difference = difference, gradient_difference_SE = disagreement,
       reliable = isTRUE(numerical_H_difference <= tol["hessian_check"] &&
         disagreement <= tol["gradient_check_se"]))
}

gate_audit_passed <- function(x) isTRUE(x$gate_H && x$gate_step && x$gate_refine)

gate_bounded_reason <- function(x) {
  reason <- if (length(x$gate_error)) x$gate_error else ""
  if (grepl("is.finite(g)", reason, fixed = TRUE) ||
      grepl("Independent Hessian is materially asymmetric", reason, fixed = TRUE) ||
      grepl("non-finite value after perturbing|Richardson numerical gradient returned a non-finite|Analytic minus numerical gradient returned a non-finite", reason)) {
    return(reason)
  }
  tol <- gate_limits()
  if (!nzchar(reason) && isTRUE(x$gate_step) && isTRUE(x$scaled_condition <= tol[["condition"]]) &&
      isTRUE(x$hessian_difference <= tol[["hessian_check"]]) &&
      isTRUE(x$gradient_difference_SE > tol[["gradient_check_se"]])) {
    return("Analytic and numerical gradients disagree at the standard step size.")
  }
  ""
}

gate_record_weak_parameters <- function(x, m) {
  idx <- m$paramdata$optpars
  if (gate_audit_passed(x) || !length(idx) || !is.matrix(m$covmat)) return(x)
  se <- suppressWarnings(sqrt(diag(m$covmat)[idx]))
  ranked <- head(order(se, decreasing = TRUE, na.last = TRUE), 3L)
  x$largest_stored_standard_errors <- paste(sprintf("%s estimate=%s SE=%s",
    audit_parameter_labels(m, idx[ranked]), signif(m$estimates[idx[ranked]], 5), signif(se[ranked], 5)), collapse = " | ")
  x
}

gate_bounded_local <- function(m, method, reason) {
  old <- options(kailuan.bounded_audit = TRUE)
  on.exit(options(old))
  x <- .gradient_audit_base$gate_local(m, method)
  x$gradient_audit <- bounded_audit_version()
  x$derivative_retry_attempted <- TRUE
  x$derivative_retry_reason <- reason
  gate_record_weak_parameters(x, m)
}

gate_local <- function(m, method) {
  x <- .gradient_audit_base$gate_local(m, method)
  bounded <- isTRUE(getOption("kailuan.bounded_audit"))
  x$gradient_audit <- if (bounded) bounded_audit_version() else gradient_audit_version()
  reason <- gate_bounded_reason(x)
  if (!bounded && !gate_audit_passed(x) && nzchar(reason)) return(gate_bounded_local(m, method, reason))
  gate_record_weak_parameters(x, m)
}

# A saved fit that failed only because of the old numerical gradient is judged again with the new audit.
gate_reaudit_gradient <- function(m, method) {
  x <- attr(m, "refit_diagnostics")
  if (is.null(x) || !identical(x$gate_version, gate_version()) || gate_audit_passed(x)) return(m)
  if (!isTRUE(x$derivative_retry_attempted) && !identical(x$gradient_audit, bounded_audit_version()) &&
      gate_code_ok(m$opt$code, method) && nzchar(reason <- gate_bounded_reason(x))) {
    if (is.null(x$gradient_audit) && !nzchar(x$gate_error)) local <- gate_local(m, method)
    else local <- gate_bounded_local(m, method, reason)
  } else {
    attr(m, "refit_diagnostics") <- gate_record_weak_parameters(x, m)
    return(m)
  }
  y <- x[setdiff(names(x), c("se_source", "se_rebuild_note", "se_msm_max_rel_difference",
    "se_original_hessian_difference"))]
  y[names(local)] <- local
  y$gradient_audit_previous_difference_SE <- x$gradient_difference_SE
  attr(m, "refit_diagnostics") <- y
  m
}

gate_refresh <- function(m, method) {
  gate_reaudit_gradient(.gradient_audit_base$gate_refresh(m, method), method)
}
attr(gate_refresh, "gradient_audit_wrapped") <- TRUE

# As in functions.R, but a saved audited fit judged again is written back, so that the new audit (and a
# standard-error rebuild) runs once rather than each time the fit is read.
content1_audited_fit <- function(model_input, pci_cutpoints, start_q, directory) {
  key <- object_md5(list("content1_audited_em5_v1", gate_version(), content1_markov_likelihood_version(),
    as.character(utils::packageVersion("msm")), getOption("kailuan.gradient_mode"),
    object_md5(model_input$data), start_q, pci_cutpoints))
  path <- file.path(directory, paste0("audited_", key, ".rds"))
  saved <- read_model_cache(path)
  if (!is.null(saved)) {
    judged <- gate_refresh(saved, "nlm")
    if (!identical(attr(judged, "refit_diagnostics"), attr(saved, "refit_diagnostics")))
      save_rds_atomic(judged, path, compress = "gzip")
    return(judged)
  }
  fit <- field_record_fit(content1_raw_fit(model_input, pci_cutpoints, start_q, directory), "nlm", "fresh")
  # An audit cut short by the time limit is a failure of this run, not a property of the fit.
  if (any(grepl("time limit", unlist(attr(fit, "refit_diagnostics")[c("gate_error", "gate_note")])))) stop("reached elapsed time limit during the audit")
  save_rds_atomic(fit, path, compress = "gzip")
  fit
}
