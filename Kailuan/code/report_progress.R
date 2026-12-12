# Reporting and recovery helpers. The fit and bootstrap recipes are defined in cache_keys.R.
content1_prevalence_cache <- function(fit, times, cache_dir, model_path,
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
    error <- content2_failure_summary(diagnostics)
  }
  if (is.null(summary)) summary <- data.table::data.table(
    analysis = output$label,
    execution_status = if (is.null(fit)) "failed" else if (isTRUE(output$primary))
      "fitted_reference_pending" else "completed",
    failure_reason = error
  ) else {
    summary <- data.table::copy(summary)
    summary[, execution_status := if (isTRUE(full_prespecified_model_fitted)) "completed" else "failed"]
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
  diagnostics <- data.table::copy(outcome$diagnostics)
  report_model_csv(output$config, output$stem, "optimizer_diagnostics", diagnostics)
  returned <- !is.na(outcome$fit_path)
  if (returned) {
    fit <- read_model_cache(outcome$fit_path)
    intensities <- msm_estimate_matrix_long(msm::qmatrix.msm(fit))
    intensities[, followup_period := "All follow-up"]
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
    analysis = diagnostics$model[1], execution_status = if (returned) "completed" else "failed",
    failure_reason = if (returned) "" else diagnostics$error[1]))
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
  ifg56_q13_zero = "IFG 5.6 mmol/L | q13 fixed at zero"
)

content2_share_q13 <- function(covariates, exposure) {
  stopifnot("1-3" %in% names(covariates), exposure %in% all.vars(covariates[["1-3"]]))
  terms <- setdiff(all.vars(covariates[["1-3"]]), exposure)
  covariates[["1-3"]] <- if (length(terms)) stats::reformulate(terms, env = baseenv()) else ~ 1
  covariates
}

# Optional exploratory specifications are never selected by numerical criteria.
content2_ifg56_analysis <- function(worker, config) {
  extras <- if (isTRUE(config$kailuan$INCLUDE_Q13)) config$kailuan$IFG56_EXPLORATORY
  ids <- unique(c("ifg56", extras))
  stopifnot(all(ids[-1L] %in% names(q13_sensitivity_models)))
  setNames(lapply(ids, worker), ids)
}
content2_prefit_job <- function(path) {
  job <- readRDS(path)
  config <- load_analysis_config()
  log_folder <- file.path(config$paths$work_root, "run_logs")
  dir.create(log_folder, recursive = TRUE, showWarnings = FALSE)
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
      content2_failure_summary(answer$diagnostics) else ""
    if (inherits(answer, "error")) answer <- list()
    if (!is.null(output)) {
      summary <- if (!is.null(output$analysis_id)) data.table::data.table(
        analysis = output$label, persons = data.table::uniqueN(spec$panel$patientid),
        rows = nrow(spec$panel), persons_reaching_ckd = spec$panel[state == 4L, data.table::uniqueN(patientid)],
        full_prespecified_model_fitted = !is.null(answer$fit), failure_reason = reason)
      publish_content2_model(config, output, fit = answer$fit, diagnostics = answer$diagnostics,
        summary = summary, error = reason)
    }
    cat(sprintf("%s  %s  %.1f min  %s\n", format(Sys.time()), label,
      as.numeric(difftime(Sys.time(), started, units = "mins")), if (nzchar(reason)) reason else "fitted"),
      file = file.path(log_folder, paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")), append = TRUE)
    reason
  }
  reason <- run(job)
  reason
}
