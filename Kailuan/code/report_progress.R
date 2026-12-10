# Reporting and recovery helpers. The fit and bootstrap recipes are defined in cache_keys.R.
content1_prevalence_cache <- function(fit, times, cache_dir, model_path, fit_reused,
                                      calculate = msm::prevalence.msm) {
  path <- file.path(cache_dir, "models", "content1_prevalence.rds")
  model_hash <- unname(tools::md5sum(model_path))
  stopifnot(length(model_hash) == 1L, !is.na(model_hash))
  key <- object_md5(list(model = model_hash, times = times,
    prediction = "msm_prevalence_population_no_ci", msm = as.character(utils::packageVersion("msm"))))
  cached <- tryCatch(read_model_cache(path), error = function(e) {
    message("[03 prevalence] Could not read ", path, ": ", conditionMessage(e))
    NULL
  })
  valid <- function(x) {
    fields <- c("Observed", "Expected", "Observed percentages", "Expected percentages")
    n <- fit$qmodel$nstates
    inherits(x, "msm.prevalence") && all(vapply(seq_along(fields), function(i) {
      value <- x[[fields[i]]]
      is.numeric(value) && identical(dim(value), c(length(times), n + as.integer(i <= 2L))) &&
        isTRUE(all.equal(suppressWarnings(as.numeric(rownames(value))), times, tolerance = 1e-12)) &&
        (i > 2L || ("Total" %in% colnames(value) && all(is.finite(value[, "Total"]))))
    }, logical(1)))
  }
  if (valid(cached) && cache_has_fingerprint(cached, key)) {
    message("[03 prevalence] Reused cached calibration.")
    return(cached)
  }
  if (valid(cached) && is.null(attr(cached, "analysis_fingerprint")) && isTRUE(fit_reused)) {
    receipt <- tryCatch(read_model_cache(file.path(cache_dir, "stage_03.rds")), error = function(e) NULL)
    i <- match(c(basename(model_path), basename(path)), basename(if (is.null(receipt$files)) character() else receipt$files))
    hashes <- c(model_hash, unname(tools::md5sum(path)))
    proven_pair <- all(!is.na(i)) && identical(unname(receipt$md5[i]), hashes)
    # An interrupted old render may have saved prevalence without the HTML receipt.
    # Its accepted model must already have existed before this unkeyed output was written.
    mtime <- file.info(c(model_path, path))$mtime
    from_interrupted_render <- isTRUE(mtime[2] > mtime[1]) &&
      (is.na(i[1]) || identical(unname(receipt$md5[i[1]]), model_hash))
    if (proven_pair || from_interrupted_render) {
      cached <- stamp_analysis_fingerprint(cached, key)
      save_rds_atomic(cached, path)
      message("[03 prevalence] Reused legacy calibration (", if (proven_pair) "verified receipt" else
        "existing accepted model and matching time grid", ").")
      return(cached)
    }
  }
  message("[03 prevalence] Computing calibration for the selected model.")
  result <- field_with_slot(function() calculate(fit, times = times, covariates = "population", ci = "none"))
  if (!valid(result)) stop("Invalid prevalence result; the previous calibration file was kept.")
  result <- stamp_analysis_fingerprint(result, key)
  save_rds_atomic(result, path)
  result
}

report_model_csv <- function(config, stem, name, table) {
  folder <- file.path(config$paths$results_dir, "tables", "by_model")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(folder, paste0(stem, "_", name, ".csv"))
  if (ncol(table)) save_csv_utf8(table, path)
  else if (file.exists(path) && unlink(path) != 0L) stop("Cannot remove outdated table: ", path)
}

content2_ckd_paths <- c("Normoglycemia - CKD", "IFG - CKD", "T2DM - CKD")

with_table_update <- function(config, stem, update) {
  token <- Sys.getenv("KL_STAGE_TOKEN")
  if (!nzchar(token)) return(invisible(NULL))
  folder <- file.path(config$paths$cache_dir, "scratch", "table_updates", token, stem)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(folder, "write.lock")
  for (i in seq_len(100L)) {
    if (dir.create(lock, showWarnings = FALSE)) {
      on.exit(unlink(lock, recursive = TRUE))
      return(update(folder))
    }
    Sys.sleep(0.05)
  }
  warning("Concurrent table update was held; individual model tables were saved in by_model.")
  invisible(NULL)
}

content2_ready_tables <- function(config, output, fit, summary, ckd) {
  if (is.null(output$analysis_id)) return(invisible(NULL))
  id <- output$analysis_id
  folder <- file.path(config$paths$results_dir, "tables")
  if (endsWith(output$cache_prefix, "_sensitivity")) {
    prefix <- sub("^content2_dynamic_", "content2_", output$cache_prefix)
    with_table_update(config, prefix, function(state) {
      row <- data.table::copy(summary)
      row[, analysis_id := id]
      ratios <- data.table::copy(ckd)
      if (nrow(ratios)) ratios[, `:=`(analysis_id = id, analysis = output$label)]
      save_rds_atomic(list(status = row, ratios = ratios), file.path(state, paste0(id, ".rds")))
      entries <- lapply(list.files(state, "[.]rds$", full.names = TRUE), readRDS)
      statuses <- data.table::rbindlist(lapply(entries, `[[`, "status"), fill = TRUE)
      data.table::setcolorder(statuses, c("analysis_id", "analysis", "execution_status"))
      save_csv_utf8(statuses, file.path(folder, paste0(prefix, "_model_status.csv")))
      effects <- data.table::rbindlist(lapply(entries, `[[`, "ratios"), fill = TRUE)
      if (nrow(effects)) {
        data.table::setcolorder(effects, c("analysis_id", "analysis"))
        save_csv_utf8(effects, file.path(folder, paste0(prefix, "_ckd_hazards.csv")))
      }
    })
  } else if (endsWith(output$cache_prefix, "_subgroup") && !is.null(fit)) {
    key <- sub("_[01]$", "", id)
    exposure_levels <- fit$qcmodel$covlabels[grepl(output$exposure, fit$qcmodel$covlabels)]
    components <- tryCatch(list(content2_ckd_coefficient_components(fit, exposure_levels)), error = function(e) NULL)
    if (is.null(components)) return(invisible(NULL))
    prefix <- output$cache_prefix
    with_table_update(config, prefix, function(state) {
      save_rds_atomic(components, file.path(state, paste0(id, ".rds")))
      paths <- file.path(state, paste0(key, "_", 0:1, ".rds"))
      if (!all(file.exists(paths))) return(invisible(NULL))
      pair <- lapply(paths, readRDS)
      result <- content2_subgroup_comparisons(pair[[1L]], pair[[2L]], exposure_levels)
      result[, `:=`(subgroup = key,
        execution_status = ifelse(is.finite(p_value), "completed", "not_estimable"),
        failure_reason = ifelse(is.finite(p_value), "", "Singular or non-finite contrast covariance"))]
      report_model_csv(config, paste(prefix, key, sep = "_"), "comparisons", result)
      save_rds_atomic(result, file.path(state, paste0(key, ".comparison.rds")))
      available <- list.files(state, "[.]comparison[.]rds$", full.names = TRUE)
      save_csv_utf8(data.table::rbindlist(lapply(available, readRDS), fill = TRUE),
        file.path(folder, paste0(prefix, "_comparisons.csv")))
    })
  }
}

publish_content2_model <- function(config, output, fit = NULL, diagnostics = NULL,
                                    summary = NULL, hazards = NULL, error = "") {
  if (is.null(error)) error <- ""
  if (is.null(fit) && is.null(summary) && !nzchar(error) && !is.null(diagnostics)) {
    error <- field_gate_failure_text(diagnostics)
  }
  if (is.null(summary)) summary <- data.table::data.table(
    analysis = output$label,
    execution_status = if (is.null(fit)) "failed" else if (isTRUE(output$primary))
      "passed_gate_reference_pending" else "completed",
    failure_reason = error
  ) else {
    summary <- data.table::copy(summary)
    summary[, execution_status := if (isTRUE(full_prespecified_model_converged)) "completed" else "failed"]
  }
  if (!is.null(diagnostics)) {
    report_model_csv(config, output$stem, "optimizer_diagnostics", diagnostics)
  }
  if (is.null(hazards)) hazards <- if (is.null(fit)) data.table::data.table() else single_model_hazards(list(fit))
  # Calculate the same CKD contrasts as the report, even if a different fit is still running.
  ckd <- if (!nrow(hazards)) hazards else hazards[transition %chin% content2_ckd_paths]
  if (nrow(ckd) && nzchar(output$exposure)) ckd <- ckd[grepl(output$exposure, covariate)]
  report_model_csv(config, output$stem, "ckd_intensity_ratios", ckd)
  if (isTRUE(output$primary)) {
    glycemia <- if (!nrow(hazards)) hazards else hazards[transition %chin%
      c("Normoglycemia - IFG", "IFG - Normoglycemia", "Normoglycemia - T2DM", "IFG - T2DM")]
    report_model_csv(config, output$stem, "glycemic_intensity_ratios", glycemia)
  }
  report_model_csv(config, output$stem, "status", summary)
  content2_ready_tables(config, output, fit, summary, ckd)
}

content1_probability_tables <- function(config, fit) {
  times <- config$model$primary_times_years
  tables <- lapply(times, function(year) {
    p <- msm::pmatrix.msm(fit, t = year, t1 = 0, ci = "none")
    class(p) <- "matrix"
    table <- data.table::as.data.table(p, keep.rownames = "from_state")
    save_csv_utf8(table, file.path(config$paths$results_dir, "tables", sprintf("content1_pmatrix_%sy.csv", year)))
    table
  })
  setNames(tables, paste0(times, " years"))
}

content1_prefit_progress <- function(job) {
  outcome <- run_content1_job(job)
  output <- job$output
  if (is.null(output)) return(outcome)
  diagnostics <- gate_group(data.table::copy(outcome$diagnostics), outcome$fit_path)
  report_model_csv(output$config, output$stem, "optimizer_diagnostics", diagnostics)
  passed <- isTRUE(diagnostics$passed_gate[1])
  if (passed) {
    fit <- read_model_cache(outcome$fit_path)
    periods <- if (length(fit$pci)) as.list(model_timeperiod_levels(fit$pci)) else list(NULL)
    intensities <- data.table::rbindlist(lapply(periods, function(period) {
      q <- msm::qmatrix.msm(fit, covariates = if (is.null(period)) "mean" else list(timeperiod = period))
      tab <- msm_estimate_matrix_long(q)
      tab[, followup_period := if (is.null(period)) "All follow-up" else period]
      tab
    }))
    probabilities <- data.table::rbindlist(lapply(output$config$model$primary_times_years, function(year) {
      p <- msm::pmatrix.msm(fit, t = year, t1 = 0, ci = "none")
      class(p) <- "matrix"
      data.table::melt(data.table::as.data.table(p, keep.rownames = "from_state"), id.vars = "from_state",
        variable.name = "to_state", value.name = "probability")[, horizon_years := year]
    }))
    report_model_csv(output$config, output$stem, "transition_intensities", intensities)
    report_model_csv(output$config, output$stem, "transition_probabilities", probabilities)
  }
  report_model_csv(output$config, output$stem, "status", data.table::data.table(
    analysis = diagnostics$model[1], execution_status = if (passed) "completed" else "failed",
    failure_reason = if (passed) "" else diagnostics$gate_note[1]))
  outcome
}

# The prefit plan stores the reporting information separately from the model arguments and cache key.
content2_report_model <- function(expr, config, stem, label, exposure = "", primary = FALSE,
                                   analysis_id = NULL, cache_prefix = NULL) {
  plan <- getOption("kailuan.plan")
  before <- if (is.environment(plan)) length(plan$jobs) else 0L
  result <- tryCatch(force(expr), error = identity)
  output <- list(stem = stem, label = label, exposure = exposure, primary = primary,
    analysis_id = analysis_id, cache_prefix = cache_prefix)
  if (is.environment(plan) && length(plan$jobs) > before) {
    for (index in seq.int(before + 1L, length(plan$jobs))) plan$jobs[[index]]$output <- output
  } else if ((!is.environment(plan) || !isTRUE(getOption("kailuan.defer_model_output"))) &&
             !inherits(result, "error")) {
    fit <- if (length(result[["fits"]])) result[["fits"]][[1L]] else result[["fit"]]
    publish_content2_model(config, output, fit = fit, diagnostics = result$diagnostics,
      summary = result$summary, hazards = result$hazards, error = result$error)
  } else if (!is.environment(plan) && inherits(result, "error") && !field_memory_failure(result)) {
    publish_content2_model(config, output, error = conditionMessage(result))
  }
  if (inherits(result, "error")) stop(result)
  result
}

content2_report_sensitivity <- function(analysis_id, analysis_name, ..., config, exposure_prefix,
                                        cache_prefix) {
  content2_report_model(
    fit_content2_sensitivity_model(analysis_id = analysis_id, analysis_name = analysis_name, ...,
      config = config, exposure_prefix = exposure_prefix, cache_prefix = cache_prefix),
    config, paste(cache_prefix, analysis_id, sep = "_"), analysis_name, exposure_prefix,
    analysis_id = analysis_id, cache_prefix = cache_prefix
  )
}

q13_sensitivity_models <- c(
  ifg56_q13_shared = "IFG 5.6 mmol/L | q13 shared across liver-status groups",
  ifg56_q13_common_time = "IFG 5.6 mmol/L | q13 constant across follow-up periods",
  ifg56_q13_zero = "IFG 5.6 mmol/L | q13 fixed at zero"
)

content2_q13_fallback_order <- function(evidence, piecewise) {
  if (is.null(evidence) || !any(unlist(evidence))) return(character())
  c(if (isTRUE(evidence$liver) || isTRUE(evidence$baseline)) "ifg56_q13_shared",
    if (piecewise) "ifg56_q13_common_time", "ifg56_q13_zero")
}

content2_share_q13 <- function(covariates, exposure) {
  stopifnot("1-3" %in% names(covariates), exposure %in% all.vars(covariates[["1-3"]]))
  terms <- setdiff(all.vars(covariates[["1-3"]]), exposure)
  covariates[["1-3"]] <- if (length(terms)) stats::reformulate(terms, env = baseenv()) else ~ 1
  covariates
}

content2_ifg56_analysis <- function(worker, piecewise) {
  audit <- new.env(parent = emptyenv())
  old <- options(kailuan.ifg56_audit = audit)
  on.exit(options(old), add = TRUE)
  original <- worker("ifg56")
  results <- list(ifg56 = original)
  for (id in content2_q13_fallback_order(audit$evidence, piecewise)) {
    results[[id]] <- worker(id)
    if (isTRUE(results[[id]]$summary$full_prespecified_model_converged)) break
  }
  results
}

content2_plan_ifg56 <- function(worker, include_q13, piecewise) {
  plan <- getOption("kailuan.plan")
  index <- length(plan$jobs) + 1L
  field_plan_try(worker("ifg56"), "ifg56")
  if (!isTRUE(include_q13) || length(plan$jobs) != index) return(invisible(NULL))
  old <- options(kailuan.defer_model_output = TRUE)
  on.exit(options(old), add = TRUE)
  ids <- names(q13_sensitivity_models)
  if (!piecewise) ids <- setdiff(ids, "ifg56_q13_common_time")
  for (id in ids) {
    result <- tryCatch(worker(id), error = identity)
    if (length(plan$jobs) == index + 1L) {
      alternate <- plan$jobs[[index + 1L]]
      if (identical(alternate$panel, plan$jobs[[index]]$panel)) alternate$panel <- NULL
      plan$jobs[[index]]$fallbacks[[id]] <- alternate
      plan$jobs[[index + 1L]] <- NULL
    } else if (!inherits(result, "error") && isTRUE(result$summary$full_prespecified_model_converged)) {
      plan$jobs[[index]]$fallbacks[[id]] <- list(cached = TRUE)
    }
  }
  invisible(NULL)
}

q13_likelihood_slice <- function(candidate, free_position, contrast, prefix, fingerprint, step = 2) {
  theta <- unname(candidate$estimates[candidate$paramdata$optpars])
  recipe <- list(version = "q13_single_coefficient_slice_v1", fingerprint = fingerprint,
    position = free_position, theta = theta, loss = candidate$minus2loglik)
  if (step != 2) recipe$step <- step
  key <- object_md5(recipe)
  path <- paste0(prefix, ".q13_slice.", key, ".rds")
  saved <- read_model_cache(path)
  if (!is.null(saved)) return(saved)
  args <- field_msm_args(candidate)
  loss <- getFromNamespace("lik.msm", "msm")
  values <- data.table::rbindlist(lapply(c(0, -step, step), function(delta) {
    trial <- theta
    trial[free_position] <- trial[free_position] + delta
    value <- tryCatch(as.numeric(do.call(loss, c(list(trial), args))), error = identity)
    if (inherits(value, "error") && field_memory_failure(value)) stop(value)
    data.table::data.table(contrast = contrast, log_coefficient_shift = delta,
      log_coefficient = trial[free_position],
      minus_twice_log_likelihood = if (is.numeric(value)) value else NA_real_,
      message = if (inherits(value, "error")) conditionMessage(value) else if (!is.finite(value))
        "Non-finite value from the original likelihood" else "")
  }))
  values[, change_from_fitted_log_likelihood := -(minus_twice_log_likelihood - minus_twice_log_likelihood[1L]) / 2]
  values[, interpretation := "One-coefficient likelihood slice; all other coefficients held fixed"]
  save_rds_atomic(values, path)
  values
}

content2_ifg56_evidence <- function(prefix, fingerprint, diagnostics, panel, config, pci_cutpoints) {
  stem <- basename(prefix)
  exposure <- if (startsWith(stem, "content2_binary_")) "liver_status_binary_code" else "liver_status_dynamic_code"
  reason <- field_gate_failure_text(diagnostics)
  audited <- lapply(seq_len(nrow(diagnostics)), function(i) {
    method <- paste(diagnostics$optimizer[i], diagnostics$initial_method[i], sep = "_")
    path <- paste0(prefix, "_", method, ".joint.", getOption("kailuan.gradient_mode"), ".rds")
    candidate <- read_model_cache(path)
    if (!cache_has_fingerprint(candidate, fingerprint)) return(NULL)
    # msm numbers intensities across rows. Expanded qcov coefficients use the same order.
    transitions <- which(t(candidate$qmodel$imatrix) == 1L, arr.ind = TRUE)
    q13 <- which(transitions[, 2L] == 1L & transitions[, 1L] == 3L)
    if (length(q13) != 1L) return(list(coefficients = data.table::data.table(
      candidate = method, coefficient_type = "q13_absent", weak_q13 = FALSE, gate_error = reason)))
    covariates <- as.character(candidate$qcmodel$covlabels)
    coefficient_type <- c("baseline", ifelse(startsWith(covariates, exposure), "liver_status",
      ifelse(startsWith(covariates, "timeperiod"), "followup_period", "adjustment")))
    index <- q13 + seq.int(0L, length(covariates)) * candidate$qmodel$npars
    free <- match(index, candidate$paramdata$optpars)
    se <- if (is.matrix(candidate$covmat)) suppressWarnings(sqrt(diag(candidate$covmat)[index])) else rep(NA_real_, length(index))
    estimate <- unname(candidate$estimates[index])
    contrast <- c("baseline log intensity", covariates)
    available <- !is.na(free) & is.finite(estimate)
    large_se <- available & is.finite(se) & se > 3
    coefficients <- data.table::data.table(candidate = method, coefficient_type = coefficient_type,
      contrast = contrast, msm_parameter_index = index,
      estimate_log_intensity_ratio = ifelse(coefficient_type == "baseline", NA_real_, estimate),
      estimate_log_intensity = ifelse(coefficient_type == "baseline", estimate, NA_real_),
      stored_log_se = se,
      stored_analytic_gradient = if (length(candidate$deriv)) candidate$deriv[free] else NA_real_,
      weak_q13 = coefficient_type == "liver_status" & large_se,
      period_log_se_gt_3 = coefficient_type == "followup_period" & large_se,
      gate_error = reason)
    # Diagnose failed candidates even when no exposure estimate crosses the fallback threshold.
    # Use one short slice per term type, prioritizing an unavailable or large standard error.
    slices <- lapply(c("liver_status", "followup_period"), function(type) {
      at <- which(available & coefficient_type == type)
      if (!length(at)) return(NULL)
      j <- at[which.max(ifelse(is.finite(se[at]) & se[at] > 0, se[at], Inf))]
      step <- if (is.finite(se[j]) && se[j] > 0) min(2, se[j]) else 0.5
      slice <- field_with_slot(function()
        q13_likelihood_slice(candidate, free[j], contrast[j], prefix, fingerprint, step))
      data.table::copy(slice)[, `:=`(candidate = method, coefficient_type = type)]
    })
    list(coefficients = coefficients, likelihood = data.table::rbindlist(slices, fill = TRUE))
  })
  evidence <- data.table::rbindlist(lapply(audited, `[[`, "coefficients"), fill = TRUE)
  if (!nrow(evidence)) evidence <- data.table::data.table(
    coefficient_type = "no_matching_candidate", weak_q13 = FALSE, gate_error = reason)
  report_model_csv(config, stem, "q13_diagnostics", evidence)
  report_model_csv(config, stem, "q13_likelihood_slice",
    data.table::rbindlist(lapply(audited, `[[`, "likelihood"), fill = TRUE))
  intervals <- panel[, .(state, exposure_group = as.character(get(exposure)),
    next_state = data.table::shift(state, type = "lead"),
    interval_years = data.table::shift(time_years, type = "lead") - time_years,
    time_years), by = patientid]
  intervals <- intervals[state == 1L & interval_years > 0]
  intervals[, followup_period := if (length(pci_cutpoints))
    cut(time_years, breaks = c(-Inf, pci_cutpoints, Inf), right = FALSE) else "All follow-up"]
  support <- intervals[, .(persons = data.table::uniqueN(patientid),
    intervals_from_observed_S1 = .N,
    intervals_with_next_observed_S3 = sum(next_state == 3L, na.rm = TRUE),
    observed_interval_years = sum(interval_years)), by = .(exposure_group, followup_period)]
  support[, interpretation := "Adjacent observed state pairs; instantaneous transitions are latent"]
  report_model_csv(config, stem, "q13_observed_support", support)
  list(liver = any(evidence$weak_q13),
    period = any(evidence$period_log_se_gt_3),
    baseline = any(evidence$coefficient_type == "baseline" & is.finite(evidence$stored_log_se) &
      evidence$stored_log_se > 3, na.rm = TRUE))
}

# Model-specific alternate specifications stay outside the existing fit recipe.
# The exact likelihood and all other path-specific time effects are retained.
.report_add_timeperiod <- content2_add_timeperiod_covariate
content2_add_timeperiod_covariate <- function(covariates, qmatrix) {
  result <- .report_add_timeperiod(covariates, qmatrix)
  if (isTRUE(getOption("kailuan.q13_common_time"))) result[["1-3"]] <- covariates[["1-3"]]
  result
}

# Only a targeted, failed 5.6 candidate is inspected. The underlying fit function and its cache
# contract are unchanged. The reduced formulation uses its own analysis ID and checkpoint path.
.report_fit_multistart <- fit_stage_model_multistart_shared
fit_stage_model_multistart_shared <- function(panel, qmatrix, covariates, config, constraint = NULL,
    pci_cutpoints = NULL, candidate_cache_prefix = NULL, fingerprint = NULL,
    default_cache_slug = "content2_candidate") {
  audit <- getOption("kailuan.ifg56_audit")
  target <- is.environment(audit) && length(candidate_cache_prefix) == 1L && basename(candidate_cache_prefix) %in%
    c("content2_dynamic_sensitivity_ifg56", "content2_binary_sensitivity_ifg56")
  common_time <- isTRUE(endsWith(if (is.null(candidate_cache_prefix)) "" else candidate_cache_prefix, "_ifg56_q13_common_time"))
  if (common_time) {
    old <- options(kailuan.q13_common_time = TRUE)
    on.exit(options(old))
  }
  answer <- .report_fit_multistart(panel, qmatrix, covariates, config, constraint, pci_cutpoints,
    candidate_cache_prefix, fingerprint, default_cache_slug)
  if (target && is.null(answer$fit)) {
    audit$evidence <- content2_ifg56_evidence(candidate_cache_prefix, fingerprint, answer$diagnostics,
      panel, config, pci_cutpoints)
  }
  answer
}

content2_prefit_job <- function(path) {
  job <- readRDS(path)
  fallbacks <- job$fallbacks
  job$fallbacks <- NULL
  config <- load_analysis_config()
  log_folder <- file.path(config$paths$work_root, "run_logs")
  dir.create(log_folder, recursive = TRUE, showWarnings = FALSE)
  audit <- new.env(parent = emptyenv())
  old <- options(kailuan.ifg56_audit = audit)
  on.exit(options(old), add = TRUE)
  run <- function(spec) {
    output <- spec$output
    spec$output <- NULL
    spec$covariates <- lapply(spec$covariates, function(f) stats::as.formula(f, env = baseenv()))
    started <- Sys.time()
    label <- basename(spec$candidate_cache_prefix)
    answer <- tryCatch(do.call(fit_stage_model_multistart_shared, c(spec, list(config = config))),
                        error = identity)
    if (inherits(answer, "error") && field_memory_failure(answer)) stop(answer)
    reason <- if (inherits(answer, "error")) conditionMessage(answer) else if (is.null(answer$fit))
      field_gate_failure_text(answer$diagnostics) else ""
    if (inherits(answer, "error")) answer <- list()
    if (!is.null(output)) {
      summary <- if (!is.null(output$analysis_id)) data.table::data.table(
        analysis = output$label, persons = data.table::uniqueN(spec$panel$patientid),
        rows = nrow(spec$panel), persons_reaching_ckd = spec$panel[state == 4L, data.table::uniqueN(patientid)],
        full_prespecified_model_converged = !is.null(answer$fit), failure_reason = reason)
      publish_content2_model(config, output, fit = answer$fit, diagnostics = answer$diagnostics,
        summary = summary, error = reason)
    }
    if (grepl("_ifg56$", label) && length(content2_q13_fallback_order(audit$evidence, length(spec$pci_cutpoints) > 0L))) {
      reason <- paste0(reason, "; weak q13 coefficient(s); proceeding to the path-specific fit")
    }
    cat(sprintf("%s  %s  %.1f min  %s\n", format(Sys.time()), label,
      as.numeric(difftime(Sys.time(), started, units = "mins")), if (nzchar(reason)) reason else "passed"),
      file = file.path(log_folder, paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")), append = TRUE)
    reason
  }
  reason <- run(job)
  for (id in content2_q13_fallback_order(audit$evidence, length(job$pci_cutpoints) > 0L)) {
    next_fit <- fallbacks[[id]]
    if (is.null(next_fit) || isTRUE(next_fit$cached)) break
    if (is.null(next_fit$panel)) next_fit$panel <- job$panel
    if (!nzchar(run(next_fit))) break
  }
  reason
}
