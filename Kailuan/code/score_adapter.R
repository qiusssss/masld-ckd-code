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
