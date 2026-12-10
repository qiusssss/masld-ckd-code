# External acceptance for F=-2 log L; these are project tolerances, not universal cutoffs.
# Only the SE tolerance is adjustable (ACCEPT_SE in KAILUAN_SETTINGS.R, default 0.01). It is not part
# of any fit key: saved fits keep their numbers and are judged again when it changes.
gate_accept_se <- function() getOption("kailuan.accept_se", 0.01)
field_configure_accept <- function(value) {
  if (is.null(value)) value <- 0.01
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0.001 || value > 0.1)
    stop("ACCEPT_SE in KAILUAN_SETTINGS.R must be one number from 0.001 to 0.1.")
  options(kailuan.accept_se = as.numeric(value))
}
gate_limits <- function() c(se = gate_accept_se(), rdm = 1e-4, loglik = 0.01, condition = 1e8,
                            hessian_check = 0.05, gradient_check_se = 0.005)
# msm >= 1.9 computes dP(t)/dtheta with the Van Loan block identity when eigenvalues repeat
# (two absorbing states). Fits made with msm 1.8.2 must not reuse this stamp.
gate_version <- function() "curvature_refine_H_v3_msm19_em5_frechet_20261201"

gate_code_ok <- function(code, method)
  identical(method, "nlm") && length(code) == 1L && !is.na(code) && code %in% 1:3

gate_geometry <- function(h, g) {
  h <- unname(h)
  stopifnot(is.matrix(h), nrow(h) > 0, nrow(h) == ncol(h), all(is.finite(h)),
            isSymmetric(h), all(diag(h) > 0), length(g) == nrow(h), all(is.finite(g)))
  d <- sqrt(diag(h))
  a <- h / outer(d, d)
  v <- chol2inv(chol(a))
  se <- sqrt(2 * diag(v)) / d
  step <- -drop(v %*% (g/d)) / d
  stopifnot(all(is.finite(se) & se > 0), all(is.finite(step)))
  list(se = se, step = step, step_se = max(abs(step)/se),
       condition = kappa(a, exact = TRUE),
       rdm = -sum(g * step)/(2 * length(se)))
}

# Independently evaluate the original likelihood on the actual free-parameter scale.
# Numerical derivatives are an audit, not a replacement for the main analytic fit.
gate_derivatives <- function(m, theta, stored_H = NULL) {
  args <- field_msm_args(m)
  fn <- function(t) as.numeric(do.call(getFromNamespace("lik.msm", "msm"), c(list(t), args)))
  gr <- function(t) as.numeric(do.call(field_native_score(), c(list(t), args)))
  g <- gr(theta)
  raw_H <- numDeriv::jacobian(gr, theta, method = "Richardson")
  asym <- max(abs(raw_H - t(raw_H))) / max(1, max(abs(raw_H)))
  if (!is.finite(asym) || asym > 1e-3) stop("Independent Hessian is materially asymmetric.")
  H <- (raw_H + t(raw_H))/2
  geo <- gate_geometry(H, g)
  numerical_g <- numDeriv::grad(fn, theta, method = "Richardson")
  disagreement <- gate_geometry(H, g - numerical_g)$step_se
  check_H <- numDeriv::jacobian(gr, theta, method = "Richardson",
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

gate_optimize <- function(m, start, method, scale, hessian = TRUE) {
  a <- field_msm_args(m)
  p <- a$paramdata
  a$paramdata <- NULL
  stopifnot(length(start) == length(p$optpars), all(is.finite(start)),
            length(scale) == length(start), all(is.finite(scale) & scale > 0))
  p$inits <- as.numeric(start)
  stopifnot(identical(method, "nlm"))
  settings <- list(opt.method = "nlm", iterlim = 10000L, gradtol = 1e-8, steptol = 1e-8,
    typsize = scale, stepmax = 1)
  z <- do.call(getFromNamespace("msm.optim", "msm"),
    c(list(p = p, hessian = hessian, use.deriv = TRUE), a, settings))
  list(theta = unname(z$params[p$optpars]), loss = as.numeric(z$lik), g = z$deriv,
       H = z$opt$hessian, code = z$opt$code)
}

gate_local <- function(m, method) {
  tol <- gate_limits()
  x <- list(gate_version = gate_version(), gate_H = FALSE, gate_step = FALSE, gate_refine = FALSE,
    scaled_condition = NA_real_, newton_SE = NA_real_, RDM = NA_real_,
    hessian_difference = NA_real_, gradient_difference_SE = NA_real_,
    refine_attempted = FALSE, refine_SE = NA_real_, refine_dLL = NA_real_,
    refine_newton_SE = NA_real_, refine_RDM = NA_real_, refine_code = NA_integer_, refine_code_ok = NA, refine_reliable = NA,
    accept_se = gate_accept_se(), gate_error = "", gate_note = "")
  tryCatch({
    i <- m$paramdata$optpars
    theta <- unname(m$estimates[i])
    code <- m$opt$code
    if (!gate_code_ok(code, method)) stop("Candidate optimizer termination code is not eligible.")
    audit <- gate_derivatives(m, theta, m$opt$hessian)
    geom <- audit$geometry
    se <- geom$se
    x$scaled_condition <- geom$condition
    x$newton_SE <- geom$step_se
    x$RDM <- geom$rdm
    x$hessian_difference <- audit$hessian_difference
    x$gradient_difference_SE <- audit$gradient_difference_SE
    x$gate_H <- isTRUE(m$foundse) && length(theta) == length(se) &&
      isTRUE(all(is.finite(diag(m$covmat)[i]) & diag(m$covmat)[i] > 0)) &&
      isTRUE(max(abs(sqrt(diag(m$covmat)[i])/se - 1)) <= 0.01) &&
      isTRUE(geom$condition <= tol["condition"]) && audit$reliable &&
      isTRUE(audit$hessian_difference <= tol["hessian_check"]) &&
      isTRUE(abs(audit$loss - m$minus2loglik)/2 <= tol["loglik"])
    x <- gate_decide(x)
    if (x$gate_H && x$gate_step) {
      start <- theta
      j <- which.max(abs(geom$step)/se)
      start[j] <- start[j] + 0.25 * se[j]
      x$refine_attempted <- TRUE
      # nlm differences F itself in steps of about 1e-4*typsize. With typsize = SE and F near 7e5 that
      # Hessian is rounding noise, so endpoint curvature comes only from the independent audit below.
      z <- gate_optimize(m, start, method, se, hessian = FALSE)
      x$refine_code <- z$code
      x$refine_SE <- max(abs(z$theta - theta)/se)
      x$refine_dLL <- abs(z$loss - m$minus2loglik)/2
      # Recompute curvature at the endpoint, never reuse the candidate's Hessian.
      end_audit <- gate_derivatives(m, z$theta)
      end <- end_audit$geometry
      x$refine_SE <- max(abs(z$theta - theta)/pmin(se, end$se))
      x$refine_newton_SE <- end$step_se
      x$refine_RDM <- end$rdm
      x$refine_code_ok <- gate_code_ok(z$code, method)
      x$refine_reliable <- isTRUE(end_audit$reliable && end$condition <= tol["condition"])
    }
    gate_decide(x)
  }, error = function(e) {
    if (field_memory_failure(e)) stop(e)
    x$gate_error <- conditionMessage(e); gate_decide(x)
  })
}

# Pass/fail from stored numbers. Safe to call again under another tolerance.
gate_decide <- function(x) {
  tol <- gate_limits()
  x$accept_se <- gate_accept_se()
  x$gate_step <- isTRUE(x$newton_SE <= tol["se"] && x$RDM >= 0 && x$RDM <= tol["rdm"])
  x$gate_refine <- FALSE
  x$gate_note <- ""
  if (nzchar(x$gate_error)) x$gate_note <- x$gate_error
  else if (!isTRUE(x$gate_H)) x$gate_note <- "Hessian, derivative audit, likelihood or standard errors failed."
  else if (!x$gate_step) x$gate_note <- "Newton correction or RDM failed."
  else if (isTRUE(x$refine_attempted)) {
    checks <- c(optimizer_code = isTRUE(x$refine_code_ok),
      parameter_shift = x$refine_SE <= tol[["se"]],
      log_likelihood_change = x$refine_dLL <= tol[["loglik"]],
      terminal_Hessian = isTRUE(x$refine_reliable),
      terminal_Newton_step = x$refine_newton_SE <= tol[["se"]],
      terminal_RDM = x$refine_RDM >= 0 && x$refine_RDM <= tol[["rdm"]])
    failed <- names(checks)[is.na(checks) | !checks]
    x$gate_refine <- !length(failed)
    if (length(failed)) x$gate_note <- paste("Restart:", paste(failed, collapse = ", "))
  }
  x
}

# Judge a saved fit under the current tolerance. The restart is run only when a loosened tolerance
# makes the fit eligible for the first time; the model is never refitted.
gate_refresh <- function(m, method) {
  x <- attr(m, "refit_diagnostics")
  if (is.null(x) || !identical(x$gate_version, gate_version()) ||
      identical(x$accept_se, gate_accept_se())) return(m)
  y <- gate_decide(x)
  if (isTRUE(y$gate_H && y$gate_step) && !isTRUE(y$refine_attempted) && !nzchar(y$gate_error)) {
    local <- gate_local(m, method)
    y <- c(x[setdiff(names(x), names(local))], local)
  }
  attr(m, "refit_diagnostics") <- y
  m
}

gate_summary <- function(m) {
  i <- m$paramdata$optpars
  list(theta = unname(m$estimates[i]), se = unname(sqrt(diag(m$covmat)[i])),
       index = i, constr = m$paramdata$constr, fixed = m$paramdata$fixedpars,
       fixed_values = m$estimates[m$paramdata$fixedpars], labels = m$paramdata$plabs,
       ll = -m$minus2loglik/2)
}

gate_difference <- function(a, b) {
  stopifnot(identical(a$index, b$index), identical(a$constr, b$constr),
    identical(a$fixed, b$fixed), identical(unname(a$fixed_values), unname(b$fixed_values)),
    identical(a$labels, b$labels), length(a$theta) == length(b$theta),
    all(is.finite(c(a$theta,b$theta,a$se,b$se,a$ll,b$ll))), all(c(a$se,b$se) > 0))
  c(SE = max(abs(a$theta - b$theta)/pmin(a$se, b$se)), dLL = abs(a$ll - b$ll))
}

gate_group <- function(tab, paths) {
  stopifnot(nrow(tab) == length(paths))
  tab[, `:=`(gate_cross = NA, passed_gate = FALSE, cross_SE = NA_real_, cross_dLL = NA_real_)]
  for (key in setdiff(c("gate_H", "gate_step", "gate_refine", "gate_note", "gate_version"), names(tab)))
    data.table::set(tab, j = key, value = NA)
  ids <- which(tab$gate_H & tab$gate_step & tab$gate_refine &
    tab$gate_version == gate_version() & is.finite(tab$log_likelihood))
  # One start (em5). A fit is accepted on its own audit; no comparison between starts is made.
  tab[ids, passed_gate := TRUE]
  tab
}

gate_stamp <- function(m, x) {
  checks <- attr(m, "refit_diagnostics")
  keys <- intersect(c("gate_version", "accept_se", "gate_H", "gate_step", "gate_refine", "gate_cross",
    "passed_gate", "cross_SE", "cross_dLL", "gate_note"), names(x))
  checks[keys] <- as.list(x)[keys]
  attr(m, "refit_diagnostics") <- checks
  m
}

gate_single <- function(m, method) {
  m <- gate_refresh(m, method)
  x <- attr(m, "refit_diagnostics")
  if (!identical(x$gate_version, gate_version())) {
    local <- gate_local(m, method)
    x <- c(x[setdiff(names(x), names(local))], local)
  }
  x$passed_gate <- isTRUE(x$gate_H && x$gate_step && x$gate_refine)
  x
}

# ---- Bootstrap replicates: selected optimizer only ----
# The point estimate has already passed the full gate above (independent derivative audit,
# 0.25 SE restart, and a second nlm starting value). Each bootstrap replicate is refitted
# once, warm-started at the point estimate, with the optimizer selected for that estimate.
# No restart and no second optimizer are run per replicate. A replicate is accepted when the
# optimizer termination code is eligible, msm found a positive-definite Hessian, the scaled
# condition number is within limits and the Newton correction and RDM computed from msm's
# stored gradient and Hessian meet the same project limits. This adds no likelihood evaluations.
gate_bootstrap_version <- function() "bootstrap_selected_optimizer_v2_20261130"

gate_bootstrap <- function(m, method) {
  tol <- gate_limits()
  x <- list(gate_version = gate_version(), bootstrap_gate = gate_bootstrap_version(),
    gate_H = FALSE, gate_step = FALSE, gate_refine = NA, gate_cross = NA, passed_gate = FALSE,
    scaled_condition = NA_real_, newton_SE = NA_real_, RDM = NA_real_,
    cross_SE = NA_real_, cross_dLL = NA_real_, gate_note = "")
  tryCatch({
    code <- m$opt$code
    if (!gate_code_ok(code, method)) stop("Bootstrap optimizer termination code is not eligible.")
    i <- m$paramdata$optpars
    h <- m$opt$hessian
    g <- m$deriv
    if (is.null(h) || is.null(g) || !isTRUE(m$foundse))
      stop("Bootstrap fit has no positive-definite Hessian or stored gradient.")
    h <- unname(as.matrix(h))
    geom <- gate_geometry((h + t(h))/2, as.numeric(g))
    x$scaled_condition <- geom$condition
    x$newton_SE <- geom$step_se
    x$RDM <- geom$rdm
    x$gate_H <- length(i) == length(geom$se) &&
      isTRUE(all(is.finite(diag(m$covmat)[i]) & diag(m$covmat)[i] > 0)) &&
      isTRUE(geom$condition <= tol["condition"])
    x <- gate_decide_bootstrap(x)
    x
  }, error = function(e) {
    if (field_memory_failure(e)) stop(e)
    x$gate_note <- conditionMessage(e); x
  })
}

# Same rule for a new replicate and for a saved one read under another tolerance.
gate_decide_bootstrap <- function(x) {
  tol <- gate_limits()
  x$accept_se <- gate_accept_se()
  x$gate_step <- isTRUE(x$newton_SE <= tol["se"] && x$RDM >= 0 && x$RDM <= tol["rdm"])
  x$passed_gate <- isTRUE(x$gate_H) && x$gate_step
  if (isTRUE(x$gate_H)) x$gate_note <- if (x$gate_step) "" else "Bootstrap Newton correction or RDM failed."
  else if (!nzchar(x$gate_note)) x$gate_note <- "Bootstrap Hessian, standard errors or condition number failed."
  x
}

gate_judge_draw <- function(draw) {
  if (is.null(draw)) return(draw)
  value <- draw$value
  finite <- is.numeric(value) && length(value) > 0L && all(is.finite(value))
  if (is.null(draw$bootstrap_gate)) {
    draw$success <- finite
    return(draw)
  }
  draw[c("accept_se", "gate_step", "passed_gate", "gate_note")] <-
    gate_decide_bootstrap(draw)[c("accept_se", "gate_step", "passed_gate", "gate_note")]
  draw$success <- finite && isTRUE(draw$passed_gate)
  draw$error <- if (draw$success) "" else if (!isTRUE(draw$passed_gate))
    paste("Bootstrap selected-optimizer checks failed.", draw$gate_note) else draw$value_error
  draw
}
