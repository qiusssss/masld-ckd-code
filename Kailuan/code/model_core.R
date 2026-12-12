# [STATUS] These fields describe the fit. They never filter a returned model.
record_msm <- function(expr) {
  notes <- character()
  fit <- withCallingHandlers(expr, warning = function(w) {
    notes <<- unique(c(notes, conditionMessage(w)))
  })
  attr(fit, "msm_warnings") <- notes
  fit
}

msm_numerical_diagnostics <- function(fit, model_label = "model") {
  data.table::data.table(model = model_label,
    optimizer_code = if (length(fit$opt$code)) as.integer(fit$opt$code) else NA_integer_,
    msm_found_se = if (is.null(fit)) NA else isTRUE(fit$foundse),
    msm_warnings = paste(attr(fit, "msm_warnings"), collapse = " | "))
}

# [OPT] Keep nlm tuning and checkpointing. No secondary optimization after return.
run_nlm_fit <- function(fit_step) {
  fit <- record_msm(fit_step(1))
  fit$call$opt.method <- "nlm"
  fit$call$field_key <- fit$call$field_path <- NULL
  fit$call$stepmax <- 1
  fit
}

# When two starts are requested, keep the returned fit with the largest log-likelihood.
# A missing path indicates a caught R error, never a numerical tolerance.
choose_returned_fit <- function(diagnostics, paths) {
  available <- which(!is.na(paths))
  diagnostics[, selected := FALSE]
  if (!length(available)) return(list(fit = NULL, diagnostics = diagnostics))
  best <- available[order(-diagnostics$log_likelihood[available], na.last = TRUE)[1L]]
  diagnostics[best, selected := TRUE]
  list(fit = read_model_cache(paths[best]), diagnostics = diagnostics)
}

content1_markov_likelihood_version <- function() "homogeneous_v2_03"
content2_markov_likelihood_version <- function() "homogeneous_v2_04"
# msm (1.8.2 and 1.9) supports named optimizer adapters. Delegate to its original nlm
# implementation, retaining the likelihood, analytic gradient and Hessian.
msm.optim.fieldnlm <- function(..., field_path=NULL, field_key=NULL) {
  stock <- getFromNamespace("msm.optim.nlm","msm")
  if (is.null(field_path)) return(stock(...))
  stopifnot(is.character(field_key),length(field_key)==1L,nzchar(field_key))
  scope <- new.env(parent=environment(stock))
  scope$nlm <- function(f,p,...) {
    best <- list(key=field_key,loss=Inf,par=p)
    if (file.exists(field_path)) {
      saved <- readRDS(field_path)
      if (identical(saved$key,field_key) && identical(length(saved$par),length(p)) &&
          all(is.finite(saved$par)) && is.finite(saved$loss)) {
        best <- saved
        p <- best$par
        message("Resuming nlm from saved parameters: ", basename(field_path))
      }
    }
    saved_loss <- best$loss
    last <- proc.time()[["elapsed"]]
    objective <- function(par) {
      value <- f(par)
      if (is.finite(value) && value < best$loss) best <<- list(key=field_key,loss=as.numeric(value),par=par)
      now <- proc.time()[["elapsed"]]
      if (now-last >= getOption("kailuan.fit_save_seconds",300) && best$loss < saved_loss) {
        save_rds_atomic(best,field_path)
        last <<- now
        saved_loss <<- best$loss
      }
      value
    }
    stats::nlm(objective,p,...)
  }
  environment(stock) <- scope
  stock(...)
}

content1_model_input <- function(panel, qmatrix) {
  validate_content1_interval_observation_contract(panel)
  list(data = panel, censor_spec = msm_renal_censor_specification(), covariates = NULL)
}

finalize_content1_markov_fit <- function(fit, model_input) {
  stopifnot(inherits(fit, "msm"))
  attr(fit, "content1_markov_likelihood_version") <-
    content1_markov_likelihood_version()
  fit$call$covariates <- model_input$covariates
  fit$call$censor <- model_input$censor_spec$codes
  fit$call$censor.states <- model_input$censor_spec$states
  compact_msm_for_storage(fit)
}

content1_fit_uses_current_likelihood <- function(fit) {
  if (is.null(fit) || !inherits(fit, "msm") ||
      !identical(
        attr(fit, "content1_markov_likelihood_version"),
        content1_markov_likelihood_version()
      )) return(FALSE)
  TRUE
}

content1_censor_mapping_table <- function(fit) {
  if (is.null(fit$cmodel$states_list) || !length(fit$cmodel$states_list)) {
    return(data.table::data.table())
  }
  data.table::rbindlist(lapply(names(fit$cmodel$states_list), function(code) {
    states <- as.integer(fit$cmodel$states_list[[code]])
    data.table::data.table(
      observed_code = as.integer(code),
      compatible_states = paste0("S", states, collapse = ","),
      includes_S4 = 4L %in% states,
      mapping_role = "renal_partial_observation"
    )
  }))
}

content1_direct_skeleton_pearson <- function(
  fit, panel, timegroups = 4L, intervalgroups = 4L
) {
  stopifnot(inherits(fit, "msm"))
  nstates <- fit$qmodel$nstates
  direct <- data.table::copy(panel[state %in% seq_len(nstates)])
  data.table::setorder(direct, patientid, time_years)
  direct[, `:=`(
    previous_state = data.table::shift(state),
    previous_time = data.table::shift(time_years)
  ), by = patientid]
  intervals <- direct[!is.na(previous_state)]
  intervals[, interval_years := time_years - previous_time]
  if (!nrow(intervals) || any(intervals$interval_years <= 0)) {
    stop("Direct-observation skeleton contains no valid positive-length intervals.")
  }

  quantile_group <- function(values, requested_groups) {
    requested_groups <- max(1L, min(as.integer(requested_groups), length(unique(values))))
    breaks <- unique(as.numeric(stats::quantile(
      values, probs = seq(0, 1, length.out = requested_groups + 1L),
      na.rm = TRUE, names = FALSE
    )))
    if (length(breaks) < 2L) return(factor(rep("1", length(values))))
    breaks[1] <- -Inf
    breaks[length(breaks)] <- Inf
    cut(values, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  }
  intervals[, time_group := factor(quantile_group(time_years, timegroups))]
  intervals[, interval_group := factor(quantile_group(
    interval_years, intervalgroups
  )), by = time_group]

  intervals[, probability_signature := sprintf("%.12f", interval_years)]
  probability_keys <- intervals[
    !duplicated(probability_signature),
    .(probability_signature, previous_time, interval_years)
  ]
  probability_rows <- lapply(seq_len(nrow(probability_keys)), function(index) {
    key <- probability_keys[index]
    probability <- msm::pmatrix.msm(
      fit, t = key$interval_years, t1 = key$previous_time
    )
    class(probability) <- "matrix"
    data.table::data.table(
      probability_signature = key$probability_signature,
      previous_state = rep(seq_len(nstates), each = nstates),
      state = rep(seq_len(nstates), times = nstates),
      probability = as.numeric(t(probability))
    )
  })
  probability_lookup <- data.table::rbindlist(probability_rows)
  interval_ids <- intervals[, .(
    interval_id = .I, patientid, previous_time, time_years, interval_years,
    probability_signature,
    previous_state, observed_state = state, time_group, interval_group
  )]
  expanded <- merge(
    interval_ids, probability_lookup,
    by = c("probability_signature", "previous_state"),
    allow.cartesian = TRUE, sort = FALSE
  )
  expanded[, observed := as.integer(state == observed_state)]
  local <- expanded[, .(
    observed = sum(observed), expected = sum(probability)
  ), by = .(previous_state, state, time_group, interval_group)]
  local[, `:=`(
    from_state = paste0("S", previous_state),
    to_state = paste0("S", state),
    signed_pearson_component = data.table::fifelse(
      expected > sqrt(.Machine$double.eps),
      sign(observed - expected) * (observed - expected)^2 / expected,
      NA_real_
    )
  )]
  data.table::setcolorder(local, c(
    "from_state", "to_state", "time_group", "interval_group",
    "observed", "expected", "signed_pearson_component",
    "previous_state", "state"
  ))
  summary <- data.table::data.table(
    pearson_statistic = sum(abs(local$signed_pearson_component), na.rm = TRUE),
    assessed_intervals = nrow(intervals),
    coarsened_visits_excluded = panel[state %in% c(91L, 92L, 93L), .N],
    diagnostic_scope = paste(
      "Directly observed state skeleton only; expected probabilities use the",
      "fitted transition matrix across each complete interval"
    ),
    interpretation = paste(
      "Descriptive Pearson discrepancy without an omnibus p-value; within-subject",
      "dependence and excluded partial observations preclude a complete-model GOF claim"
    )
  )
  # Display metadata only: report the observed time range within the existing groups.
  time_group_ranges <- intervals[, .(minimum_year = min(time_years),
    maximum_year = max(time_years)), by = time_group]
  list(summary = summary, local = local, time_group_ranges = time_group_ranges)
}

msm_estimate_matrix_long <- function(object) {
  indices <- which(matrix(TRUE, nrow(object$estimates), ncol(object$estimates)), arr.ind = TRUE)
  data.table::data.table(
    from_state = rownames(object$estimates)[indices[, 1]],
    to_state = colnames(object$estimates)[indices[, 2]],
    estimate = object$estimates[indices],
    lower_95 = if (is.null(object$L)) NA_real_ else object$L[indices],
    upper_95 = if (is.null(object$U)) NA_real_ else object$U[indices]
  )
}
add_initial_rates <- function(diagnostics, fit) {
  cells <- which(fit$qmodel$imatrix > 0, arr.ind = TRUE)
  q <- attr(fit, "strict_initial_q")
  rates <- if (is.null(q)) fit$qmodel$qmatrix[cells] else q[cells]
  for (i in seq_along(rates)) {
    name <- paste0("initial_q", cells[i,1], cells[i,2])
    data.table::set(diagnostics, j = name, value = rates[i])
  }
  diagnostics
}


fit_content1_multistart <- function(panel, qmatrix, config, label,
                                    diagnostics_slug = "content1_time_homogeneous_multistart.csv") {
  starts <- field_initial_candidates(panel, qmatrix, config)
  jobs <- prepare_content1_candidates(panel, qmatrix, config, label, starts)
  workers <- analysis_worker_count(config$model$sensitivity_parallel_cores, length(jobs),
    reserve_cores = config$model$parallel_reserve_cores,
    auto_max_cores = config$model$parallel_auto_max_cores)
  attempts <- field_parallel(jobs, run_content1_job, workers)
  result <- choose_returned_fit(
    data.table::rbindlist(lapply(attempts, "[[", "diagnostics"), fill = TRUE),
    vapply(attempts, "[[", character(1), "fit_path"))
  save_csv_utf8(result$diagnostics, file.path(config$paths$results_dir, "tables", diagnostics_slug))
  if (is.null(result$fit)) stop(label, ": ", paste(result$diagnostics$error, collapse = " | "))
  result
}

content2_failure_summary <- function(diagnostics) {
  if (is.null(diagnostics) || !nrow(diagnostics)) return("No optimizer diagnostic was returned.")
  details <- unique(unlist(lapply(intersect(c("failure_reason", "error"), names(diagnostics)),
    function(column) as.character(diagnostics[[column]]))))
  details <- details[!is.na(details) & nzchar(details)]
  numerical <- vapply(seq_len(nrow(diagnostics)), function(i) {
    fields <- intersect(c("optimizer", "initial_method", "optimizer_code",
      "msm_found_se", "msm_warnings"), names(diagnostics))
    paste(paste(fields, unlist(diagnostics[i, ..fields]), sep = "="), collapse = ", ")
  }, character(1))
  paste(c("No model returned.", details, numerical), collapse = " | ")
}

content2_model_input <- function(panel, qmatrix, covariates) {
  validate_content2_interval_observation_contract(panel)
  spec <- if (nrow(qmatrix) == 4L || any(panel$state %in% 91:93))
    msm_renal_censor_specification() else list(codes = NULL, states = NULL)
  list(data = panel, censor_spec = spec, covariates = covariates)
}

finalize_content2_markov_fit <- function(
  fit, model_input, qmatrix, constraint, covinits, optimizer
) {
  attr(fit, "content2_markov_likelihood_version") <-
    content2_markov_likelihood_version()
  fit$call$qmatrix <- qmatrix
  fit$call$covariates <- model_input$covariates
  fit$call$constraint <- constraint
  fit$call$censor <- model_input$censor_spec$codes
  fit$call$censor.states <- model_input$censor_spec$states
  fit$call$covinits <- covinits
  fit$call$exacttimes <- FALSE
  compact_msm_for_storage(fit)
}

content2_fit_uses_current_likelihood <- function(fit) {
  if (is.null(fit) || !inherits(fit, "msm") || !identical(
      attr(fit, "content2_markov_likelihood_version"),
      content2_markov_likelihood_version()
  )) return(FALSE)
  TRUE
}
field_initial_candidates <- function(panel, qmatrix, config) {
  # A fully cached serial run also needs the registered msm S3 methods.
  loadNamespace("msm")
  pattern <- (qmatrix > 0 & row(qmatrix) != col(qmatrix)) * 1
  em <- tryCatch(em_start_for_panel(panel, pattern,
    file.path(config$paths$cache_dir, "initial_values", Sys.getenv("KAILUAN_STAGE", "single"))), error = identity)
  list(msm_auto = pattern, em5 = em)
}

field_start_q <- function(starts, method) {
  q <- starts[[method]]
  if (inherits(q, "error")) stop(conditionMessage(q))
  q
}


# [M03] Baseline intensities. Every visit retains its observed time.
content1_raw_fit <- function(model_input, start_q, directory) {
  censor_spec <- model_input$censor_spec
  key <- object_md5(list("homogeneous_v2_em5", content1_markov_likelihood_version(),
    as.character(utils::packageVersion("msm")), getOption("kailuan.gradient_mode"),
    lapply(list(fast_score, fast_score_plan, fast_score_expm, field_numerical_score), body),
    object_md5(model_input$data), start_q, deparse(body(content1_raw_fit))))
  path <- file.path(directory, paste0("raw_", key, ".rds"))
  saved <- read_model_cache(path)
  if (!is.null(saved)) return(saved)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  fit <- run_nlm_fit(function(limit) msm::msm(
    state ~ time_years, subject = patientid, data = model_input$data,
    qmatrix = start_q, gen.inits = FALSE, obstype = obstype,
    exacttimes = FALSE, censor = censor_spec$codes,
    censor.states = censor_spec$states, covariates = model_input$covariates,
    center = FALSE, use.deriv = TRUE, gradtol = 1e-8, steptol = 1e-8,
    opt.method = "fieldnlm", field_path = paste0(path, ".partial.rds"),
    field_key = key, iterlim = 10000, stepmax = limit, print.level = 0
  ))
  if (!identical(unname(fit$qmodel$imatrix > 0), unname(start_q > 0 & row(start_q) != col(start_q))))
    stop("msm initialization changed the allowed transitions.")
  fit$call$gen.inits <- FALSE
  fit$call$qmatrix <- msm::qmatrix.msm(fit, covariates = 0, ci = "none")
  fit <- finalize_content1_markov_fit(fit, model_input)
  save_rds_atomic(fit, path, compress = "gzip")
  unlink(paste0(path, ".partial.rds"))
  fit
}

prepare_content1_candidates <- function(
  panel, qmatrix, config, label, starts
) {
  model_input <- content1_model_input(panel, qmatrix)
  censor_spec <- model_input$censor_spec
  # Only the fitting columns are needed on each Windows worker.
  keep <- intersect(c("patientid", "time_years", "state", "obstype"), names(model_input$data))
  model_input$data <- data.table::as.data.table(model_input$data)[, ..keep]
  attempt_grid <- field_candidate_grid(config)
  candidate_signature <- object_md5(list(
    likelihood_version = content1_markov_likelihood_version(),
    scientific_version = config$model$scientific_cache_version,
    msm_version = as.character(utils::packageVersion("msm")),
    function_code = paste(deparse(body(prepare_content1_candidates)), collapse = "\n"),
    expanded_panel_hash = object_md5(model_input$data),
    qmatrix = qmatrix, label = label,
    initialization = config$model$initialization_methods,
    routes = attempt_grid, gradient_mode = getOption("kailuan.gradient_mode")
  ))
  candidate_directory <- file.path(
    RUN_SCRATCH_PATH, "fit_candidates", candidate_signature
  )
  dir.create(candidate_directory, recursive = TRUE, showWarnings = FALSE)
  raw_directory <- file.path(config$paths$work_root, "raw_fits")
  attempt_worker <- function(attempt_index) {
    method <- attempt_grid$initial_method[attempt_index]
    optimizer <- attempt_grid$optimizer[attempt_index]
    candidate_slug <- paste(
      gsub("[^A-Za-z0-9]+", "_", label), optimizer,
      method, sep = "_"
    )
    candidate_path <- file.path(candidate_directory, paste0(candidate_slug, ".rds"))
    cached_candidate <- read_model_cache(candidate_path)
    reused_candidate <- !is.null(cached_candidate)
    fit <- if (!is.null(cached_candidate)) cached_candidate else tryCatch({
      content1_raw_fit(model_input, field_start_q(starts, method), raw_directory)
    }, error = identity)
    if (!inherits(fit, "error") && !reused_candidate) {
      save_rds_atomic(fit, candidate_path, compress = "gzip")
      unlink(paste0(candidate_path, ".partial.rds"))
    }
    diagnostics <- if (inherits(fit, "error")) {
      msm_numerical_diagnostics(NULL, label)
    } else {
      msm_numerical_diagnostics(fit, label)
    }
    diagnostics[, `:=`(
      initial_method = method,
      reused_candidate = reused_candidate,
      optimizer = attempt_grid$optimizer[attempt_index],
      gradient_mode = getOption("kailuan.gradient_mode"),
      log_likelihood = if (inherits(fit, "error")) NA_real_ else as.numeric(logLik(fit)),
      worker_pid = Sys.getpid(),
      error = if (inherits(fit, "error")) conditionMessage(fit) else ""
    )]
    if (!inherits(fit, "error"))
      diagnostics <- add_initial_rates(diagnostics, fit)
    list(
      fit_path = if (inherits(fit, "error")) NA_character_ else candidate_path,
      diagnostics = diagnostics,
      log_likelihood = if (inherits(fit, "error")) NA_real_ else as.numeric(logLik(fit))
    )
  }
  run <- field_worker_function(attempt_worker)
  lapply(seq_len(nrow(attempt_grid)), function(i) list(run = run, index = i))
}


# [M04] Covariates and constraints for dynamic and binary exposures.
fit_stage_model <- function(
  panel, qmatrix, covariates, constraint = NULL,
  optimizer = "nlm", covinits = NULL, field_path=NULL, field_key=NULL, auto_initial = FALSE
) {
  optimizer <- match.arg(optimizer, "nlm")
  validate_content2_interval_observation_contract(panel)
  covariate_specification <- if (is.null(covariates)) {
    NULL
  } else if (is.list(covariates) || inherits(covariates, "formula")) {
    covariates
  } else {
    stats::as.formula(paste("~", paste(covariates, collapse = " + ")))
  }
  model_input <- content2_model_input(
    panel, qmatrix, covariate_specification
  )
  # 限制单次参数步长以避免高维完整模型在指数链接上数值溢出；
  # 这只改变优化算法，不改变模型、路径、协变量或约束。
  fit <- run_nlm_fit(function(limit) msm::msm(
    state ~ time_years, subject = patientid, data = model_input$data,
    qmatrix = qmatrix,
    gen.inits = FALSE, use.deriv = TRUE, obstype = obstype, exacttimes = FALSE,
    censor = model_input$censor_spec$codes,
    censor.states = model_input$censor_spec$states,
    covariates = model_input$covariates, constraint = constraint,
    covinits = covinits, center = FALSE,
    opt.method = "fieldnlm", field_path=field_path, field_key=field_key,
    iterlim = 10000, gradtol = 1e-8, steptol = 1e-8, stepmax = limit, print.level = 0
  ))
  if (!identical(unname(fit$qmodel$imatrix > 0), unname(qmatrix > 0 & row(qmatrix) != col(qmatrix))))
    stop("msm initialization changed the allowed transitions.")
  fit$call$gen.inits <- FALSE
  qmatrix <- msm::qmatrix.msm(fit, covariates = 0, ci = "none")
  finalize_content2_markov_fit(
    fit, model_input, qmatrix, constraint, covinits, optimizer
  )
}

# planner() makes every model call of the report; each call is recorded instead of fitted.
content2_prefit <- function(planner, config) {
  plan <- new.env()
  plan$jobs <- list()
  old <- options(kailuan.plan = plan)
  tryCatch(planner(), finally = options(old))
  if (!length(plan$jobs)) return(invisible(NULL))
  folder <- file.path(RUN_SCRATCH_PATH, "prefit")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  paths <- vapply(seq_along(plan$jobs), function(i) {
    path <- file.path(folder, sprintf("job_%02d.rds", i))
    save_rds_atomic(plan$jobs[[i]], path, compress = "gzip")
    path
  }, character(1))
  plan$jobs <- NULL
  invisible(gc(verbose = FALSE))
  workers <- analysis_worker_count(configured = config$model$sensitivity_parallel_cores, tasks = length(paths),
    reserve_cores = config$model$parallel_reserve_cores, auto_max_cores = config$model$parallel_auto_max_cores)
  cat(sprintf("[prefit] %d models on %d workers; %s\n", length(paths), workers, Sys.time()))
  errors <- unlist(field_parallel(paths, content2_prefit_job, workers))
  for (k in which(nzchar(errors))) cat("[prefit] ", basename(paths[k]), ": ", errors[k], "\n", sep = "")
  unlink(folder, recursive = TRUE)
  invisible(NULL)
}

fit_stage_model_multistart_shared <- function(
  panel, qmatrix, covariates, config, constraint = NULL,
  candidate_cache_prefix = NULL, fingerprint = NULL,
  default_cache_slug = "content2_candidate"
) {
  plan <- getOption("kailuan.plan")
  if (is.environment(plan)) {
    if (is.null(candidate_cache_prefix) || is.null(fingerprint)) stop("Cannot plan a fit without a cache key.")
    columns <- unique(c("patientid", "time_years", "state", "obstype",
      unlist(lapply(if (is.list(covariates)) covariates else list(covariates), all.vars))))
    plan$jobs[[length(plan$jobs) + 1L]] <- list(panel = data.table::as.data.table(panel)[, intersect(columns, names(panel)), with = FALSE],
      qmatrix = qmatrix, covariates = lapply(covariates, function(f) deparse1(f)), constraint = constraint,
      candidate_cache_prefix = candidate_cache_prefix, fingerprint = fingerprint, default_cache_slug = default_cache_slug)
    stop("planned")
  }
  starts <- field_initial_candidates(panel, qmatrix, config)
  candidate_grid <- field_candidate_grid(config)
  if (is.null(fingerprint)) fingerprint <- object_md5(list(
    config$model$scientific_cache_version, panel, qmatrix, deparse(covariates),
    constraint, candidate_grid, getOption("kailuan.gradient_mode")))
  if (is.null(candidate_cache_prefix)) {
    candidate_cache_prefix <- file.path(
      RUN_SCRATCH_PATH, "fit_candidates", default_cache_slug
    )
  }
  dir.create(dirname(candidate_cache_prefix), recursive = TRUE, showWarnings = FALSE)
  candidate_workers <- analysis_worker_count(
    configured = config$model$sensitivity_parallel_cores,
    tasks = nrow(candidate_grid),
    reserve_cores = config$model$parallel_reserve_cores,
    auto_max_cores = config$model$parallel_auto_max_cores
  )
  fit_candidate <- function(attempt_index) {
    method <- candidate_grid$initial_method[attempt_index]
    optimizer <- candidate_grid$optimizer[attempt_index]
    candidate_key <- paste(optimizer, method, sep = "_")
    candidate_path <- paste0(
      candidate_cache_prefix, "_",
      gsub("[^A-Za-z0-9_.-]", "_", candidate_key), ".rds"
    )
    cached_candidate <- read_model_cache(candidate_path)
    candidate <- tryCatch({
      if (!is.null(cached_candidate) &&
          identical(attr(cached_candidate, "candidate_key"), candidate_key) &&
          (is.null(fingerprint) || cache_has_fingerprint(cached_candidate, fingerprint)) &&
          content2_fit_uses_current_likelihood(
            cached_candidate
          ) &&
          !isTRUE(config$model$refit_content2_models)) {
        cached_candidate
      } else {
        fitted <- fit_stage_model(
          panel, field_start_q(starts, method), covariates, auto_initial = identical(method, "msm_auto"),
          constraint = constraint,
          optimizer = optimizer, field_path=if (!is.null(fingerprint)) paste0(candidate_path,".partial.rds"),
          field_key=paste(fingerprint,candidate_key)
        )
        attr(fitted, "candidate_key") <- candidate_key
        if (!is.null(fingerprint)) {
          fitted <- stamp_analysis_fingerprint(fitted, fingerprint)
        }
        save_rds_atomic(compact_msm_for_storage(fitted), candidate_path, compress = "gzip")
        unlink(paste0(candidate_path, ".partial.rds"))
        fitted
      }
    }, error = function(error) error)
    if (inherits(candidate, "error") && field_memory_failure(conditionMessage(candidate))) stop(candidate)
    failed <- inherits(candidate, "error")
    diagnostic <- msm_numerical_diagnostics(if (!failed) candidate, "content2")
    diagnostic[, `:=`(optimizer = optimizer, initial_method = method,
      log_likelihood = if (failed) NA_real_ else as.numeric(logLik(candidate)),
      failure_reason = if (failed) conditionMessage(candidate) else "",
      worker_pid = Sys.getpid(), gradient_mode = getOption("kailuan.gradient_mode", "msm"))]
    if (failed) candidate_path <- NA_character_
    if (!inherits(candidate, "error")) diagnostic <- add_initial_rates(diagnostic, candidate)
    rm(candidate, cached_candidate)
    invisible(gc(verbose = FALSE))
    list(diagnostics = diagnostic, fit_path = candidate_path)
  }
  candidate_results <- field_parallel(
    seq_len(nrow(candidate_grid)), fit_candidate, workers = candidate_workers
  )
  diagnostics <- data.table::rbindlist(
    lapply(candidate_results, `[[`, "diagnostics"), fill = TRUE
  )
  fitted_paths <- vapply(candidate_results, `[[`, character(1), "fit_path")
  choose_returned_fit(diagnostics, fitted_paths)
}
fit_no_covariate_reference <- function(
  panel, adjusted_fit, qmatrix, cache_path, fingerprint
) {
  cached <- read_model_cache(cache_path)
  if (!is.null(cached) && cache_has_fingerprint(cached, fingerprint) &&
      content2_fit_uses_current_likelihood(
        cached
      )) return(cached)
  # 以调整模型在所有显式协变量为 0 时的 Q 作为起点。
  initial_q <- msm::qmatrix.msm(adjusted_fit, covariates = 0, ci = "none")
  allowed <- qmatrix != 0 & row(qmatrix) != col(qmatrix)
  initial_q[!allowed] <- 0
  diag(initial_q) <- 0
  reference <- fit_stage_model(
    panel, initial_q, NULL, constraint = NULL,
    optimizer = "nlm", field_path=paste0(cache_path,".partial.rds"), field_key=fingerprint
  )
  reference <- stamp_analysis_fingerprint(reference, fingerprint)
  save_rds_atomic(compact_msm_for_storage(reference), cache_path)
  unlink(paste0(cache_path, ".partial.rds"))
  reference
}


# [Q13] Structural comparison only. No ordinary chi-square test at a boundary.
content1_q13_compare <- function(zero, estimated) {
  models <- list(zero = zero, estimated = estimated)
  returned <- vapply(models, inherits, logical(1), "msm")
  value <- function(f) vapply(models, function(m) if (inherits(m, "msm")) f(m) else NA_real_, numeric(1))
  ll <- value(function(m) as.numeric(logLik(m)))
  aic <- value(AIC)
  rate <- value(function(m) msm::qmatrix.msm(m, ci = "none")[1, 3])
  change <- NA_real_
  if (all(returned)) {
    p5 <- lapply(models, function(m) as.matrix(msm::pmatrix.msm(m, t = 5, ci = "none")))
    change <- max(abs(p5$estimated - p5$zero))
  }
  include <- if (!returned[["zero"]]) NA else if (!returned[["estimated"]]) FALSE else
    aic[["estimated"]] <= aic[["zero"]] - 2 && rate[["estimated"]] > 1e-6
  list(include = include, table = data.table::data.table(
    q13 = c("fixed at zero", "estimated"), fit_returned = unname(returned),
    log_likelihood = unname(ll), AIC = unname(aic), delta_AIC = unname(aic - aic[["zero"]]),
    q13_rate = unname(rate), five_year_probability_max_change = c(0, change),
    chosen = c(identical(include, FALSE), identical(include, TRUE)),
    optimizer_code = unname(value(function(m) as.numeric(m$opt$code))),
    msm_found_se = unname(value(function(m) as.numeric(m$foundse))),
    warnings = vapply(models, function(m) paste(attr(m, "msm_warnings"), collapse = " | "), character(1)),
    error = vapply(models, function(m) if (inherits(m, "error")) conditionMessage(m) else "", character(1))))
}
# Fitted in parallel as soon as 04 and 04B have been released.
content1_sensitivity_jobs <- function(config ) {
  scenarios <- lapply(config$ckd_endpoint$sensitivity_keys, function(k)
    list(id = paste0("ckd_", k), endpoint = k, glycemia = config$glycemia_state$primary_key))
  if ("ada_single_fpg" %in% config$glycemia_state$sensitivity_keys)
    scenarios <- c(scenarios, list(list(id = "ifg56", endpoint = config$ckd_endpoint$reference_primary_key, glycemia = "ada_single_fpg")))
  do.call(c, lapply(scenarios, function(x) tryCatch({
    cfg <- config
    cfg$ckd_endpoint$primary_key <- x$endpoint
    cfg$glycemia_state$primary_key <- x$glycemia
    panel <- readRDS(cohort_path(cfg, "content1"))
    q <- make_qmatrix(selected_glycemia_state_definition(cfg)$include_q13, include_death = cfg$definitions$supports_death)
    jobs <- prepare_content1_candidates(panel, q, config, paste("Content-1 sensitivity", x$id),
      field_initial_candidates(panel, q, config))
    lapply(jobs, function(job) {
      job$output <- list(stem = paste0("content1_sensitivity_", x$id),
        config = list(paths = list(results_dir = config$paths$results_dir),
          model = list(primary_times_years = config$model$primary_times_years)))
      job
    })
  }, error = function(e) { message("Sensitivity prefit skipped (", x$id, "): ", conditionMessage(e)); list() })))
}

# [INFERENCE] msm can return coefficients without a covariance matrix.
msm_covariance_block <- function(fit, indices) {
  if (is.null(fit$covmat)) return(matrix(NA_real_, length(indices), length(indices)))
  fit$covmat[indices, indices, drop = FALSE]
}
