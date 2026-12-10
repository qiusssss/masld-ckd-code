# All stage and PSOCK processes source this file from functions.R.
field_msm_score <- function(...) {
  score <- getOption("kailuan.msm_score", getFromNamespace("grad.msm", "msm"))
  if (!("Ccall.msm" %in% all.names(body(score))))
    stop("Unexpected msm score function. Start the analysis in a fresh R process.")
  score(...)
}
# The analytic score used everywhere: the same derivative as msm, one Frechet derivative per interval.
field_native_score <- function() fast_score

field_numerical_score <- function(params, ...) {
  loss <- getFromNamespace("lik.msm", "msm")
  numDeriv::grad(function(x) loss(x, ...), params, method.args = list(r = 2))
}

field_configure_score <- function(numerical) {
  stopifnot(is.logical(numerical), length(numerical) == 1L, !is.na(numerical))
  if (is.null(getOption("kailuan.msm_score"))) options(kailuan.msm_score = getFromNamespace("grad.msm", "msm"))
  score <- if (numerical) field_numerical_score else fast_score
  if (!identical(score, getFromNamespace("grad.msm", "msm")))
    utils::assignInNamespace("grad.msm", score, ns = "msm")
  options(kailuan.gradient_mode = if (numerical) "numDeriv" else "analytic_frechet")
}

field_msm_args <- function(m) {
  list(msmdata = m$data, qmodel = m$qmodel, qcmodel = m$qcmodel,
       cmodel = m$cmodel, hmodel = m$hmodel, paramdata = m$paramdata)
}

field_warm_covinits <- function(m) {
  labels <- m$qcmodel$covlabels
  if (!length(labels)) return(NULL)
  allowed <- t(m$qmodel$imatrix) == 1
  inits <- lapply(seq_along(labels), function(i) {
    # msm orders allowed transitions by row. A by-transition formula uses
    # only the transitions in the corresponding design column.
    beta <- t(m$Qmatrices[[1L + i]])[allowed]
    if (!is.null(m$qcmodel$cri)) beta <- beta[m$qcmodel$cri[, i] == 1]
    unname(beta)
  })
  setNames(inits, labels)
}

field_warm_nlm <- function(m, partial_path = NULL, partial_key = NULL) {
  if (!inherits(m, "msm") || isTRUE(m$center) || isTRUE(m$hmodel$hidden) ||
      isTRUE(m$paramdata$fixed) || !is.null(m$call$phase.states))
    stop("Expected an uncentred fitted 03, 04 or 04B Markov model.")
  spec <- m$call
  spec[[1L]] <- quote(msm::msm)
  spec$qmatrix <- msm::qmatrix.msm(m, covariates = 0, ci = "none")
  spec$covinits <- field_warm_covinits(m)
  spec$gen.inits <- FALSE
  spec$use.deriv <- TRUE
  if (!is.null(spec$fixedpars) && !is.numeric(spec$fixedpars)) {
    # The expanded 03 nested null stores an expression in its call.
    if (!is.null(m$qcmodel$cri)) stop("Cannot resolve symbolic fixedpars for this model.")
    spec$fixedpars <- match(m$paramdata$fixedpars, which(!duplicated(abs(m$paramdata$constr))))
  }
  tuning <- c("field_path", "field_key", "iterlim", "gradtol", "steptol",
              "stepmax", "print.level", "method", "control")
  for (name in intersect(tuning, names(spec))) spec[[name]] <- NULL
  spec$opt.method <- "nlm"
  if (!is.null(partial_path)) {
    spec$opt.method <- "fieldnlm"
    spec$field_path <- partial_path
    spec$field_key <- partial_key
  }
  spec$iterlim <- 10000L
  spec$gradtol <- spec$steptol <- 1e-8
  spec$stepmax <- if (is.numeric(m$call$stepmax)) m$call$stepmax else 1
  # Restore all original observations including explicit cut-point rows.
  frame <- stats::model.frame(prepare_msm_subject_bootstrap(m))
  refit_data <- msm:::reconstruct.data(frame)
  spec$data <- quote(refit_data)
  refit <- eval(spec)
  refit$call$opt.method <- "nlm"
  refit$call$field_path <- refit$call$field_key <- NULL
  inputs_match <- identical(m$paramdata$optpars, refit$paramdata$optpars) &&
    identical(m$paramdata$constr, refit$paramdata$constr) &&
    identical(m$paramdata$fixedpars, refit$paramdata$fixedpars) &&
    isTRUE(all.equal(unname(refit$paramdata$allinits), unname(m$estimates),
                     tolerance = 1e-10))
  initial_loss <- do.call(msm:::lik.msm, c(list(refit$paramdata$inits), field_msm_args(refit)))
  if (!inputs_match || !is.finite(initial_loss) ||
      abs(initial_loss - m$minus2loglik) > 1e-6 + 1e-10 * abs(m$minus2loglik))
    stop("Warm-start parameters or starting likelihood differ from the source fit.")
  refit <- restore_msm_bootstrap_markers(refit, m)
  attr(refit, "refit_start_minus2loglik") <- initial_loss
  compact_msm_for_storage(refit)
}

field_max_abs <- function(x) {
  if (length(x) && !anyNA(x)) max(abs(x)) else NA_real_
}

field_crude_q <- function(input, pattern) {
  msm::crudeinits.msm(state ~ time_years, subject = patientid, qmatrix = pattern,
    data = input$data, censor = input$censor_spec$codes, censor.states = input$censor_spec$states)
}

field_same_seed <- function(m, input, q, constraint) {
  if (!inherits(m, "msm") || !identical(m$call$opt.method, "nlm") ||
      isTRUE(m$center) || !is.null(m$call$fixedpars) ||
      !identical(unname(m$qmodel$imatrix > 0), unname(q > 0 & row(q) != col(q))) ||
      !identical(m$call$censor, input$censor_spec$codes) ||
      !identical(m$call$censor.states, input$censor_spec$states) ||
      !identical(m$call$constraint, constraint)) return(FALSE)
  # Compare formulas without their original R environments.
  if (!identical(deparse(m$call$covariates), deparse(input$covariates))) return(FALSE)
  if (!identical(as.numeric(c(m$pci, attr(m, "content2_piecewise_cutpoints"))),
                 as.numeric(input$pci_cutpoints))) return(FALSE)
  obs <- msm:::reconstruct.data(stats::model.frame(prepare_msm_subject_bootstrap(m)))
  cols <- names(obs)
  all(cols %in% names(input$data)) && nrow(obs) == nrow(input$data) &&
    all(vapply(cols, function(k) isTRUE(all.equal(obs[[k]], input$data[[k]],
      tolerance = 0, check.attributes = TRUE)), logical(1)))
}

field_find_seed <- function(paths, input, q, constraint = NULL) {
  paths <- unique(paths[file.exists(paths)])
  for (path in paths) {
    m <- tryCatch(readRDS(path), error = function(e) NULL)
    if (isTRUE(tryCatch(field_same_seed(m, input, q, constraint), error = function(e) FALSE))) {
      message("Starting from saved estimates: ", path)
      return(list(fit = m, source = basename(path)))
    }
  }
  list(fit = NULL, source = "fresh")
}

field_gradient_audit <- function(m, original = FALSE) {
  if (is.null(m) || inherits(m, "error")) return(list())
  a <- if (original || identical(getOption("kailuan.gradient_mode"), "numDeriv")) {
    tryCatch(do.call(field_native_score(),
      c(list(m$paramdata$params[m$paramdata$optpars]), field_msm_args(m))),
      error = function(e) NA_real_)
  } else m$deriv
  g <- m$opt[["gradient"]]
  d <- msm_numerical_diagnostics(m)
  call_setting <- m$call$use.deriv
  list(log_likelihood = -m$minus2loglik / 2, optimizer_code = d$optimizer_code,
       use_deriv_call = if (is.null(call_setting)) "default_TRUE" else paste(deparse(call_setting), collapse = ""),
       start_log_likelihood = if (is.null(attr(m, "refit_start_minus2loglik"))) NA_real_ else
         -attr(m, "refit_start_minus2loglik") / 2,
       stored_msm_deriv = field_max_abs(m$deriv), msm_analytic_gradient = field_max_abs(a),
       nlm_used_gradient = field_max_abs(g),
       gradient_difference = if (length(a) && length(a) == length(g)) field_max_abs(a - g) else NA_real_,
       positive_definite_Hessian = d$positive_definite_Hessian,
       Hessian_condition_number = d$Hessian_condition_number)
}

field_record_fit <- function(m, optimizer, source, prior_fit = NULL) {
  audit <- list(initial_matrix_source = source, retained_optimizer = optimizer,
                gradient_mode = getOption("kailuan.gradient_mode"))
  if (is.null(attr(m, "refit_start_minus2loglik")))
    attr(m, "refit_start_minus2loglik") <- do.call(msm:::lik.msm,
      c(list(m$paramdata$inits), field_msm_args(m)))
  current <- field_gradient_audit(m)
  audit[paste0(optimizer, "_", names(current))] <- current
  if (!is.null(prior_fit)) {
    original <- field_gradient_audit(prior_fit, original = TRUE)
    audit[paste0("original_", names(original))] <- original
  }
  attr(m, "refit_diagnostics") <- c(audit, gate_local(m, optimizer))
  attr(m, "strict_initial_q") <- m$qmodel$qmatrix
  m
}

field_nlm_candidate <- function(seed, fresh_nlm, partial_path, key) {
  fitted <- if (is.null(seed$fit)) fresh_nlm else
    field_warm_nlm(seed$fit, partial_path, object_md5(list(key, seed$source, seed$fit$estimates)))
  field_record_fit(fitted, "nlm", seed$source, seed$fit)
}

field_candidate_grid <- function(config)
  data.table::data.table(initial_method = config$model$initialization_methods, optimizer = "nlm")

field_bootstrap_call <- function(m) {
  call <- m$call
  call$qmatrix <- msm::qmatrix.msm(m, covariates = 0, ci = "none")
  call$covinits <- field_warm_covinits(m)
  call$gen.inits <- FALSE
  call$use.deriv <- TRUE
  call$opt.method <- "nlm"
  call$method <- call$control <- NULL
  call$gradtol <- call$steptol <- 1e-8
  call$iterlim <- 10000L
  call$stepmax <- 1
  call
}
