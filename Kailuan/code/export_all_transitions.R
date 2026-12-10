# Read-only export of accepted Kailuan models using the existing site R library.
site_key <- "sld_61_single_renal_abnormality"
q_paths <- c(q12 = "Normoglycemia - IFG", q13 = "Normoglycemia - T2DM",
             q14 = "Normoglycemia - CKD", q15 = "Normoglycemia - Death",
             q21 = "IFG - Normoglycemia", q23 = "IFG - T2DM",
             q24 = "IFG - CKD", q25 = "IFG - Death",
             q34 = "T2DM - CKD", q35 = "T2DM - Death")

init_worker <- function(site_root) {
  .libPaths(c(file.path(site_root, "library_R453"), .libPaths()))
  data.table::setDTthreads(1L)
  # Use the reporting helpers without executing fitting/runtime setup in functions.R.
  required <- c("flatten_msm_tables", "single_model_hazards", "commit_output_file", "save_csv_utf8",
                "field_memory_failure")
  files <- file.path(site_root, "code", c("memory_retry.R", "functions.R"))
  definitions <- do.call(c, lapply(files[file.exists(files)], parse, keep.source = FALSE, encoding = "UTF-8"))
  for (definition in definitions) {
    if (is.call(definition) && identical(definition[[1L]], as.name("<-")) &&
        is.symbol(definition[[2L]]) && as.character(definition[[2L]]) %in% required &&
        is.call(definition[[3L]]) && identical(definition[[3L]][[1L]], as.name("function"))) {
      eval(definition, envir = globalenv())
      required <- setdiff(required, as.character(definition[[2L]]))
    }
  }
  if (length(required)) stop("Missing site reporting helpers: ", paste(required, collapse = ", "))
  as.character(utils::packageVersion("msm"))
}

read_report <- function(path) {
  if (!file.exists(path)) return(NULL)
  data.table::fread(path, encoding = "UTF-8", showProgress = FALSE)
}

result_plan <- function(cache, tables) {
  candidate_folder <- c("04" = "content2_markov", "04B" = "content2_binary_markov")
  default_sensitivities <- c("confirmed_protocol", "exclude_ckd_within_1y",
    "one_visit_lagged_liver_status", "adjustment_set_age_sex_sbp",
    "adjustment_set_protocol_full", "baseline_age_fixed", "alternative_time_structure",
    "strict_masld", "ifg56", "ifg56_q13_shared")
  job <- function(stage, kind, id, stem, formal = paste0(stem, ".rds"), reported = "",
                  stratum = "", label = "", reference_likelihood = NA_real_) {
    report <- read_report(file.path(tables, "by_model", paste0(stem, "_status.csv")))
    if (is.na(reported)) reported <- ""
    if (!nzchar(reported) && !is.null(report) && "execution_status" %in% names(report) && nrow(report)) {
      reported <- as.character(report$execution_status[[1L]])
    }
    if (is.na(reported)) reported <- ""
    files <- file.path(cache, "models", formal)
    if (stage %in% names(candidate_folder) && kind != "nested_reference")
      files <- c(files, file.path(cache, "scratch", candidate_folder[[stage]], "fit_candidates",
                                  paste0(stem, "_nlm_em5.joint.analytic_frechet.rds")))
    list(stage = stage, analysis_type = kind, analysis_id = id, stratum = stratum,
         group_label = label, stem = stem, files = files[file.exists(files)],
         status = reported, tables = tables, reference_likelihood = reference_likelihood)
  }

  plan <- list(job("04", "primary", "primary", "content2_primary", "content2_msm_fit.rds"),
               job("04B", "primary", "primary", "content2_binary_primary", "content2_binary_msm_fit.rds"),
               job("04", "prior_liver_status", "remission_vs_persistent",
                   "prior_liver_status", "content2_remission_vs_persistent_fit.rds"))
  model_names <- list.files(file.path(cache, "models"))
  content1_status <- read_report(file.path(tables, "content1_sensitivity_model_status.csv"))
  content1_job <- function(id, stem, formal, kind) {
    reported <- content1_status$execution_status[match(id, content1_status$analysis_id)]
    job("03", kind, id, stem, formal, reported = if (length(reported)) reported else "")
  }
  c1 <- list(content1_job("primary", "content1_primary", "content1_msm_fit.rds", "primary"))
  for (spec in c("time_homogeneous", "piecewise", "piecewise_null")) {
    stem <- paste0("content1_", spec)
    c1[[length(c1) + 1L]] <- content1_job(spec, stem, paste0(stem, "_fit.rds"), "time_structure")
  }
  sensitivity_files <- grep("^content1_sensitivity_.*_msm_fit[.]rds$", model_names, value = TRUE)
  content1_ids <- unique(c(setdiff(as.character(content1_status$analysis_id), "primary"),
                          sub("^content1_sensitivity_(.*)_msm_fit[.]rds$", "\\1", sensitivity_files)))
  for (id in content1_ids) {
    stem <- paste0("content1_sensitivity_", gsub("[^A-Za-z0-9_-]", "_", id))
    c1[[length(c1) + 1L]] <- content1_job(id, stem, paste0(stem, "_msm_fit.rds"), "sensitivity")
  }
  plan <- c(plan, Filter(function(j) length(j$files) || identical(j$status, "completed"), c1))
  for (stage in names(candidate_folder)) {
    prefix <- if (stage == "04B") "content2_binary_" else "content2_"
    sanity <- read_report(file.path(tables, paste0(prefix, "loglik_sanity_check.csv")))
    reference_likelihood <- sanity$no_covariate_reference_log_likelihood
    declared_reference <- length(reference_likelihood) > 0L && any(is.finite(reference_likelihood))
    nested <- job(stage, "nested_reference", "no_clinical_covariates",
                  paste0(prefix, "no_covariate_reference"),
                  reported = if (declared_reference) "completed" else "",
                  reference_likelihood = reference_likelihood)
    if (length(nested$files) || declared_reference) plan[[length(plan) + 1L]] <- nested
    sensitivity_stem <- if (stage == "04B") "content2_binary_sensitivity_" else "content2_dynamic_sensitivity_"
    sensitivities <- read_report(file.path(tables, paste0(prefix, "sensitivity_model_status.csv")))
    observed_ids <- if (!is.null(sensitivities)) as.character(sensitivities$analysis_id) else character()
    extra <- model_names[startsWith(model_names, sensitivity_stem) & endsWith(model_names, ".rds")]
    disk_ids <- substr(extra, nchar(sensitivity_stem) + 1L, nchar(extra) - 4L)
    for (id in unique(c(observed_ids, default_sensitivities, disk_ids))) {
      reported <- if (id %in% observed_ids) sensitivities$execution_status[match(id, observed_ids)] else ""
      plan[[length(plan) + 1L]] <- job(stage, "sensitivity", id,
                                      paste0(sensitivity_stem, id), reported = reported)
    }
    strata <- read_report(file.path(tables, paste0(prefix, "subgroup_status.csv")))
    if (is.null(strata)) {
      strata <- data.table::CJ(subgroup = c("age", "sex", "obesity", "hypertension"), group = 0:1)
      strata[, c("execution_status", "group_label") := list("", "")]
    }
    for (i in seq_len(nrow(strata))) {
      id <- paste(strata$subgroup[[i]], strata$group[[i]], sep = "_")
      plan[[length(plan) + 1L]] <- job(stage, "subgroup", id, paste0(prefix, "subgroup_", id),
        reported = as.character(strata$execution_status[[i]]), stratum = as.character(strata$subgroup[[i]]),
        label = as.character(strata$group_label[[i]]))
    }
  }
  plan
}

model_gate_passed <- function(fit) {
  gate <- attr(fit, "refit_diagnostics")
  inherits(fit, "msm") && isTRUE(fit$foundse) && isTRUE(is.finite(fit$minus2loglik)) &&
    all(vapply(c("gate_H", "gate_step", "gate_refine", "passed_gate"),
               function(field) isTRUE(gate[[field]]), logical(1L)))
}

check_against_report <- function(fit, hazards, job) {
  assert_close <- function(actual, expected) {
    length(actual) == length(expected) && all(is.finite(actual)) &&
      all(abs(actual - expected) <= 1e-8 * pmax(1, abs(expected)))
  }
  reference <- read_report(file.path(job$tables, "by_model", paste0(job$stem, "_optimizer_diagnostics.csv")))
  if (!is.null(reference) && "log_likelihood" %in% names(reference)) {
    if ("selected" %in% names(reference) && any(reference$selected %in% TRUE))
      reference <- reference[which(reference$selected %in% TRUE)]
    if ("passed_gate" %in% names(reference))
      reference <- reference[which(reference$passed_gate %in% TRUE)]
    liks <- reference$log_likelihood[is.finite(reference$log_likelihood)]
    if (length(liks) && !any(vapply(liks, function(ll) assert_close(-fit$minus2loglik / 2, ll), FALSE)))
      stop("Final fit log-likelihood differs from the published diagnostic.")
  }
  liks <- job$reference_likelihood[is.finite(job$reference_likelihood)]
  if (length(liks) && !any(vapply(liks, function(ll) assert_close(-fit$minus2loglik / 2, ll), FALSE)))
    stop("Nested reference log-likelihood differs from the published diagnostic.")
  if (job$analysis_type != "primary" || job$stage == "03") return(invisible(NULL))
  for (suffix in c("_ckd_intensity_ratios.csv", "_glycemic_intensity_ratios.csv")) {
    published <- read_report(file.path(job$tables, "by_model", paste0(job$stem, suffix)))
    if (is.null(published) || !all(c("covariate", "transition", "HR", "L", "U") %in% names(published))) next
    tested <- published[is.finite(HR) & is.finite(L) & is.finite(U)]
    position <- match(paste(tested$covariate, tested$transition), paste(hazards$covariate, hazards$transition))
    if (anyNA(position) ||
        any(!vapply(c("HR", "L", "U"), function(x) assert_close(hazards[[x]][position], tested[[x]]), FALSE)))
      stop("Main-model HR/CI differs from the published CKD/glycemic table.")
  }
}

endpoint_counts <- function(fit) {
  frame <- stats::model.frame(fit)
  required <- c("(state)", "(subject)", "(obstype)")
  if (is.null(frame) || !all(required %in% names(frame)))
    stop("Fit has no complete observed endpoint fields.")
  state <- as.character(frame[["(state)"]])
  subjects <- frame[["(subject)"]]
  type <- as.character(frame[["(obstype)"]])
  exact_death <- state %in% c("5", "S5", "Death") & type == "3"
  if (anyNA(exact_death) || any(exact_death != (state %in% c("5", "S5", "Death"))))
    stop("Stored death rows do not match the exact-death coding.")
  ckd <- state %in% c("4", "S4", "CKD")
  data.table::data.table(result_type = "observed_endpoint_count",
    term = c("participants", "observed_first_CKD", "observed_competing_death"),
    estimate = c(data.table::uniqueN(subjects, na.rm = TRUE),
                 data.table::uniqueN(subjects[ckd], na.rm = TRUE),
                 data.table::uniqueN(subjects[exact_death], na.rm = TRUE)),
    units = "persons")
}

intensity_layout <- function(fit) {
  im <- fit$qmodel$imatrix
  indices <- which(t(im > 0 & row(im) != col(im)), arr.ind = TRUE)[, 2:1, drop = FALSE]
  from <- rownames(fit$qmodel$qmatrix)[indices[, 1L]]
  to <- colnames(fit$qmodel$qmatrix)[indices[, 2L]]
  path <- names(q_paths)[match(paste(from, "-", to), q_paths)]
  if (!length(path) || anyNA(path) || length(path) != fit$qmodel$npars)
    stop("The saved Q has an unsupported transition layout.")
  list(indices = indices, path = path, from = from, to = to)
}

reference_intensities <- function(fit, layout) {
  q <- msm::qmatrix.msm(fit, covariates = 0, ci = "delta")
  indices <- layout$indices
  data.table::data.table(result_type = "reference_intensity", profile = "all_model_covariates_zero",
    path = layout$path, from_state = layout$from, to_state = layout$to, estimate = q$estimates[indices],
    lower_95 = q$L[indices], upper_95 = q$U[indices], units = "per_year")
}

intensity_parameters <- function(fit, layout) {
  labels <- fit$qcmodel$covlabels
  n_paths <- length(layout$path)
  slots <- seq_len(fit$qmodel$npars + fit$qcmodel$npars)
  if (length(slots) != n_paths * (length(labels) + 1L))
    stop("Cannot map the stored intensity parameter slots.")
  covariance <- fit$covmat[slots, slots, drop = FALSE]
  values <- fit$estimates[slots]
  if (!all(is.finite(values)) || !all(is.finite(covariance)) ||
      !isSymmetric(unname(covariance), tol = 1e-8) || any(diag(covariance) < 0))
    stop("The saved intensity parameters or covariance are invalid.")
  center <- if (isTRUE(fit$center)) fit$qcmodel$covmeans else rep(0, length(labels))
  if (length(center) != length(labels) || !all(is.finite(center)))
    stop("The saved covariate centering does not match the intensity model.")
  data.table::data.table(result_type = "intensity_parameter", parameter_index = slots,
    path = rep(layout$path, times = length(labels) + 1L),
    from_state = rep(layout$from, times = length(labels) + 1L),
    to_state = rep(layout$to, times = length(labels) + 1L),
    term = rep(c("log_baseline", labels), each = n_paths),
    parameter_center = rep(c(NA_real_, center), each = n_paths),
    estimate = as.numeric(values), units = "log_intensity_coefficient",
    covariance_lower_triangle = vapply(slots, function(i)
      paste(sprintf("%.17g", covariance[i, seq_len(i)]), collapse = "|"), character(1)))
}

saved_scaling <- function(job, h) {
  variables <- intersect(c("age", "sbp", "bmi", "tg", "hdl_c"), h$covariate)
  if (!length(variables)) return(NULL)
  prefix <- if (job$stage == "04B") "content2_binary_" else "content2_"
  source <- paste0(prefix, "covariate_scaling.csv")
  scaling <- read_report(file.path(job$tables, source))
  if (is.null(scaling)) scaling <- data.table::data.table(variable = character(), mean = numeric(), sd = numeric())
  if (!all(c("variable", "mean", "sd") %in% names(scaling)))
    stop("The published covariate scaling table has an unsupported format.")
  known <- scaling[variable %in% variables & is.finite(mean) & is.finite(sd) & sd > 0]
  if (anyDuplicated(known$variable)) stop("Published scaling is duplicated for a covariate.")
  missing <- setdiff(variables, known$variable)
  absent <- if (length(missing)) data.table::data.table(result_type = "export_status",
    status = "raw_covariate_scale_unavailable", term = missing, source = source,
    note = "The model-coded coefficient is available. No verified original-unit scale was published.") else NULL
  scale_rows <- known[, .(result_type = "covariate_scaling", term = variable, estimate = mean,
                           standardization_sd = sd, source)]
  data.table::rbindlist(list(scale_rows, absent), fill = TRUE)
}

export_fit <- function(job) {
  start <- proc.time()[["elapsed"]]
  status_line <- function(status, file = "", note = "", read_seconds = NA_real_) {
    data.table::data.table(result_type = "export_status", status = status, source = file,
      note = note, read_seconds = read_seconds, elapsed_seconds = proc.time()[["elapsed"]] - start)
  }
  if (nzchar(job$status) && job$status != "completed")
    return(status_line(job$status, note = "Status in current report."))
  if (!length(job$files)) return(status_line("no_cache", note = "Expected fitted model cache was not found."))
  problems <- character()
  for (file in job$files) {
    loading <- proc.time()[["elapsed"]]
    result <- tryCatch({
      fit <- readRDS(file)
      read_seconds <- proc.time()[["elapsed"]] - loading
      if (!model_gate_passed(fit)) stop("Saved model did not pass all acceptance checks.")
      layout <- intensity_layout(fit)
      h <- if (fit$qcmodel$ncovs > 0L) single_model_hazards(list(fit)) else
        data.table::data.table(covariate = character(), transition = character(), HR = numeric(),
                               L = numeric(), U = numeric(), panels_used = integer())
      check_against_report(fit, h, job)
      p <- names(q_paths)[match(h$transition, q_paths)]
      observed <- paste(h$covariate, p)
      expected <- as.vector(outer(as.character(fit$qcmodel$covlabels), layout$path, paste))
      if (anyNA(p) || anyDuplicated(observed))
        stop("Saved hazard table has unknown or duplicated paths.")
      if (!setequal(observed, expected))
        stop("At least one fitted path/covariate intensity ratio is absent.")
      states <- strsplit(h$transition, " - ", fixed = TRUE)
      from <- vapply(states, function(z) z[[1L]], character(1L))
      to <- vapply(states, function(z) z[[2L]], character(1L))
      fixed <- vapply(seq_len(nrow(h)), function(i) {
        flag <- fit$QmatricesFixed[[h$covariate[i]]]
        if (job$analysis_id == "ifg56_q13_shared" && p[i] == "q13" &&
            startsWith(h$covariate[i], "liver_status_")) return(TRUE)
        if (!is.matrix(flag) || !from[i] %in% rownames(flag) || !to[i] %in% colnames(flag))
          return(NA)
        isTRUE(as.logical(flag[from[i], to[i]]))
      }, logical(1L))
      coefficients <- NULL
      if (nrow(h)) {
        h[, `:=`(path = p, from_state = from, to_state = to, fixed = fixed,
                 status = ifelse(fixed %in% TRUE, "fixed", ifelse(panels_used > 0, "available", "no_finite_interval")))]
        coefficients <- h[, .(result_type = "HR", path, from_state, to_state, term = covariate,
                               estimate = HR, lower_95 = L, upper_95 = U,
                               units = ifelse(covariate == "age", "ratio_per_age_sd", "ratio"), fixed, status)]
      }
      get_extra <- function(call, type) tryCatch(force(call), error = function(e)
        status_line(paste0(type, "_unavailable"), basename(file), conditionMessage(e), read_seconds))
      result <- data.table::rbindlist(list(coefficients,
        get_extra(endpoint_counts(fit), "counts"),
        get_extra(reference_intensities(fit, layout), "reference_Q"),
        get_extra(intensity_parameters(fit, layout), "intensity_covariance"),
        get_extra(saved_scaling(job, h), "covariate_scaling"),
        status_line("exported", basename(file), "", read_seconds)), fill = TRUE)
      result[is.na(source), source := basename(file)]
      result
    }, error = function(e) e)
    if (exists("fit", inherits = FALSE)) rm(fit)
    invisible(gc())
    if (!inherits(result, "error")) return(result)
    problems <- c(problems, conditionMessage(result))
  }
  status_line("no_accepted_cache", paste(basename(job$files), collapse = " | "),
              paste(unique(problems), collapse = " | "))
}


report_records <- function(tables, put) {
  import <- function(filename, builder) {
    f <- read_report(file.path(tables, filename))
    if (is.null(f)) {
      put(data.table::data.table(result_type = "export_status", status = "report_table_missing",
                                 source = filename, note = "Published aggregate table was not found."))
    } else if (nrow(f)) {
      tryCatch({
        values <- builder(f)
        if (nrow(values)) put(values[, source := filename])
      }, error = function(e) {
        put(data.table::data.table(result_type = "export_status", status = "report_table_unavailable",
                                   source = filename, note = conditionMessage(e)))
      })
    }
  }
  import("content1_sensitivity_model_status.csv", function(x)
    x[, .(stage = "03", analysis_type = ifelse(analysis_id == "primary", "primary", "sensitivity"),
          analysis_id, result_type = "export_status", status = execution_status)])
  import("content1_observed_interval_transitions.csv", function(x)
    data.table::melt(x, id.vars = "from_state", variable.name = "to_state", value.name = "estimate")[
      , .(stage = "03", analysis_type = "primary", analysis_id = "primary",
           result_type = "observed_interval_count", from_state, to_state = as.character(to_state),
           estimate, units = "adjacent_observation_pairs")])
  import("content1_state_occupancy_by_starting_stage.csv", function(x)
    x[, .(stage = "03", analysis_type = "primary", analysis_id = "primary", result_type = "state_probability",
          from_state = starting_stage, to_state = occupied_state, years,
          estimate = state_occupancy_probability, lower_95 = bootstrap_lower,
          upper_95 = bootstrap_upper, boot_n = bootstrap_successful_replicates, units = "proportion")])
  import("content1_sensitivity_transition_intensities.csv", function(x)
    x[, .(stage = "03", analysis_type = ifelse(analysis_id == "primary", "primary", "sensitivity"),
      analysis_id, result_type = "intensity", path = transition, from_state, to_state,
      estimate, lower_95, upper_95, units = "per_year", profile = followup_period)])
  import("content1_period_effect_tests.csv", function(x)
    x[, .(stage = "03", analysis_type = "primary", analysis_id = "primary", result_type = "HR",
      path = transition, term = "followup_period", note = transition_name,
      estimate = HR, lower_95 = L, upper_95 = U, units = "ratio")])
  import("content1_pmatrix_bootstrap_intervals.csv", function(x)
    x[, .(stage = "03", analysis_type = "primary", analysis_id = "primary", result_type = "transition_probability",
      from_state = paste0("S", from_state), to_state = paste0("S", to_state),
      years, estimate = probability, lower_95 = bootstrap_lower, upper_95 = bootstrap_upper,
      boot_n = bootstrap_successful_replicates, units = "proportion")])
  import("content1_sensitivity_pmatrix_5y_long.csv", function(x) {
    if (!"years" %in% names(x)) x$years <- x$horizon_years
    x[analysis_id != "primary", .(stage = "03", analysis_type = "sensitivity", analysis_id,
      result_type = "transition_probability", from_state = as.character(from_state),
      to_state = as.character(to_state), years, estimate = probability, units = "proportion")]
  })
  for (report_stage in c("04", "04B")) {
    prefix <- if (report_stage == "04B") "content2_binary_" else "content2_"
    import(paste0(prefix, "standardized_state_occupancy.csv"), function(x)
      x[, .(stage = report_stage, analysis_type = "primary", analysis_id = "primary",
        result_type = "standardized_probability", from_state = starting_stage, to_state = occupied_state,
        years, profile = liver_status_scenario, estimate = state_occupancy_probability,
        lower_95 = bootstrap_lower, upper_95 = bootstrap_upper,
        boot_n = bootstrap_successful_replicates, units = "proportion")])
    import(paste0(prefix, "standardized_prediction_grid_and_path_sensitivities.csv"), function(x)
      x[, .(stage = report_stage, analysis_type = "prediction_sensitivity",
        analysis_id = as.character(analysis),
        result_type = "standardized_probability", from_state = starting_stage, to_state = "S4",
        years, profile = liver_status_scenario, estimate = standardized_ckd_probability,
        lower_95 = bootstrap_lower, upper_95 = bootstrap_upper,
        boot_n = bootstrap_successful_replicates, units = "proportion")])
    import(paste0(prefix, "absolute_risk_differences.csv"), function(x)
      x[, .(stage = report_stage, analysis_type = "primary", analysis_id = "primary",
        result_type = "standardized_risk_difference", from_state = starting_stage, to_state = "S4",
        years, profile = comparison, estimate = absolute_risk_difference,
        lower_95 = bootstrap_lower, upper_95 = bootstrap_upper,
        boot_n = bootstrap_successful_replicates, units = "proportion_difference")])
    import(paste0(prefix, "absolute_risk_prediction_grid_and_path_sensitivities.csv"), function(x)
      x[, .(stage = report_stage, analysis_type = "prediction_sensitivity", analysis_id = as.character(analysis),
        result_type = "standardized_risk_difference", from_state = starting_stage, to_state = "S4",
        years, profile = comparison, estimate = absolute_risk_difference,
        lower_95 = bootstrap_lower, upper_95 = bootstrap_upper,
        boot_n = bootstrap_successful_replicates, units = "proportion_difference")])
    import(paste0(prefix, "stage_heterogeneity_tests.csv"), function(x) {
      exposure_name <- if (report_stage == "04B") "liver_status_binary" else "liver_status_dynamic"
      x[, .(stage = report_stage, analysis_type = "primary", analysis_id = "primary",
            result_type = "stage_heterogeneity_test", term = as.character(get(exposure_name)),
            estimate = F, p_value, df1, df2, units = "F_statistic", note = test)]
    })
    import(paste0(prefix, "subgroup_comparisons.csv"), function(x)
      x[, .(stage = report_stage, analysis_type = "subgroup_comparison", analysis_id = subgroup,
             result_type = "subgroup_interaction_test", term = covariate, profile = comparison_scope,
             estimate = F, p_value, df1, df2, units = "F_statistic",
             status = execution_status, note = failure_reason)])
  }
}

accept_task <- function(j) length(j$files) > 0L && (!nzchar(j$status) || j$status == "completed")

choose_workers <- function(prompt, default = NA_integer_, input = NULL) {
  repeat {
    cat(prompt)
    flush.console()
    answer <- if (is.null(input)) readline() else readLines(input, n = 1L, warn = FALSE)
    if (!length(answer) || !nzchar(trimws(answer))) return(default)
    answer <- trimws(answer)
    if (answer %in% as.character(1:4)) return(as.integer(answer))
    cat("Enter a number from 1 to 4.\n")
  }
}

run_export <- function(site_root, workers = 4L, scenario = site_key, final_path = NULL,
                       expected_stages = c("04", "04B"), choose_on_error = FALSE, worker_input = NULL) {
  export_started <- proc.time()[["elapsed"]]
  root <- normalizePath(site_root, winslash = "/", mustWork = TRUE)
  work_root <- Sys.getenv("TONGREN_WORK_ROOT", unset = file.path(root, "process_cx8"))
  cache <- file.path(work_root, "results", scenario)
  if (!file.exists(file.path(root, "code", "functions.R")) || !dir.exists(cache))
    stop("Choose the Kailuan project folder containing code and the existing process_cx8 cache.")
  report_root <- Sys.getenv("TONGREN_RESULT_ROOT", unset = file.path(dirname(root), "result_cx8"))
  tables <- file.path(report_root, scenario, "tables")
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")
  ver <- init_worker(root)
  cat("R ", as.character(getRversion()), "; msm ", ver, "\n", sep = "")

  plan <- result_plan(cache, tables)
  total <- length(plan)
  runnable <- which(vapply(plan, accept_task, FALSE))
  size <- sum(vapply(plan[runnable], function(j) file.size(j$files[[1L]]), numeric(1L)), na.rm = TRUE)
  cat(sprintf("%d candidate RDS files (%.1f MiB before fallback); %d model records to audit.\n",
              length(runnable), size / 1024^2, total))
  output <- tempfile("CX8_full_transition_export_", tmpdir = root, fileext = ".csv")
  cat("CSV: ", output, "\n", sep = "")
  checked <- written <- 0L
  elapsed_total <- function() proc.time()[["elapsed"]] - export_started
  show_progress <- function(detail) {
    filled <- floor(20 * checked / total)
    cat(sprintf("[%s%s] %d/%d checked | %d exported | %s\n",
                strrep("=", filled), strrep("-", 20 - filled), checked, total, written, detail))
    flush.console()
  }
  numeric_columns <- c("years", "estimate", "lower_95", "upper_95", "boot_n", "read_seconds", "elapsed_seconds",
                       "parameter_index", "parameter_center", "standardization_sd", "p_value", "df1", "df2")
  metadata <- c("stage", "analysis_type", "analysis_id", "stratum", "group_label")
  columns <- c(metadata, "result_type", "path", "from_state", "to_state", "term", "profile",
               numeric_columns, "units", "fixed", "covariance_lower_triangle", "status", "source", "note")
  blocks <- list()

  put <- function(rows, job = NULL) {
    if (!nrow(rows)) return(invisible(NULL))
    data.table::setDT(rows)
    if (!is.null(job)) for (nm in metadata) data.table::set(rows, j = nm, value = job[[nm]])
    for (nm in setdiff(columns, names(rows)))
      data.table::set(rows, j = nm, value = if (nm %in% numeric_columns) NA_real_ else NA_character_)
    for (nm in intersect(numeric_columns, names(rows)))
      data.table::set(rows, j = nm, value = as.numeric(rows[[nm]]))
    complete <- c(blocks, list(rows[, columns, with = FALSE]))
    save_csv_utf8(data.table::rbindlist(complete), output)
    blocks <<- complete
    invisible(NULL)
  }
  show_progress("Reading available report tables")
  report_records(tables, put)

  on_result <- function(result, job) {
    put(result, job)
    status <- utils::tail(result$status[result$result_type == "export_status"], 1L)
    hr <- result[result_type == "HR"]
    death_exposure_count <- if (nrow(hr)) {
      sum(hr$to_state == "Death" & grepl("^liver_status_|^prior_liver_status_", hr$term))
    } else 0L
    elapsed <- utils::tail(result$elapsed_seconds[result$result_type == "export_status"], 1L)
    checked <<- checked + 1L
    written <<- written + as.integer(identical(status, "exported"))
    show_progress(sprintf("%s %s %s: %s | death exposure HR rows %d | %.1f s",
                          job$stage, job$analysis_type, job$analysis_id, status, death_exposure_count, elapsed))
    invisible(NULL)
  }

  done <- rep(FALSE, total)
  record_result <- function(result, index) {
    job <- plan[[index]]
    if (field_memory_failure(result$note)) {
      show_progress(paste("Memory allocation failed for", job$stem))
      return(FALSE)
    }
    on_result(result, job)
    done[index] <<- TRUE
    TRUE
  }

  export_parallel <- function(pending, count) {
    show_progress(sprintf("Starting %d export workers", count))
    pool <- parallel::makePSOCKcluster(count, setup_timeout = 25)
    on.exit(try(parallel::stopCluster(pool), silent = TRUE))
    parallel::clusterCall(pool, init_worker, root)
    parallel::clusterExport(pool, c("q_paths", "read_report", "model_gate_passed", "check_against_report",
      "endpoint_counts", "intensity_layout", "reference_intensities",
      "intensity_parameters", "saved_scaling", "export_fit"), envir = environment(export_fit))
    # Receive each job as soon as it completes. A single writer publishes the combined CSV.
    send <- getFromNamespace("sendCall", "parallel")
    receive <- getFromNamespace("recvOneResult", "parallel")
    connections <- lapply(pool, function(node) node$con)
    active <- 0L
    dispatch <- function(node) {
      index <- pending[[1L]]
      show_progress(paste("Reading", plan[[index]]$stem))
      send(pool[[node]], export_fit, list(plan[[index]]), tag = index)
      active <<- active + 1L
      pending <<- pending[-1L]
    }
    memory_limited <- FALSE
    for (node in seq_along(pool)) dispatch(node)
    while (active > 0L) {
      if (!any(socketSelect(connections, write = FALSE, timeout = 15))) {
        show_progress(sprintf("Waiting for %d model result(s) | total %.0f s", active, elapsed_total()))
        next
      }
      finished <- receive(pool)
      active <- active - 1L
      if (inherits(finished$value, "try-error")) stop(finished$value)
      accepted <- record_result(finished$value, finished$tag)
      if (!accepted) memory_limited <- TRUE
      if (!memory_limited && length(pending)) dispatch(finished$node)
    }
    !memory_limited
  }

  repeat {
    remaining <- runnable[!done[runnable]]
    if (!length(remaining)) break
    count <- min(workers, length(remaining))
    if (count > 1L) {
      complete <- tryCatch(export_parallel(remaining, count), error = function(e) {
        show_progress(paste("Export workers stopped.", conditionMessage(e)))
        FALSE
      })
    } else {
      complete <- TRUE
      for (index in remaining) {
        show_progress(paste("Reading", plan[[index]]$stem))
        complete <- record_result(export_fit(plan[[index]]), index)
        if (!complete) break
      }
    }
    if (complete) break
    cat("Current CSV: ", output, "\n", sep = "")
    workers <- if (choose_on_error) choose_workers(
      "Choose workers to retry the remaining models (1-4), or press Enter to keep the current CSV: ",
      input = worker_input) else NA_integer_
    if (is.na(workers)) stop("Export unfinished. Results already written are in the current CSV.")
  }
  for (index in setdiff(seq_along(plan), runnable)) on_result(export_fit(plan[[index]]), plan[[index]])
  published <- data.table::rbindlist(blocks)
  main <- published[analysis_type == "primary" & result_type == "export_status" & stage %in% c("04", "04B")]
  if (!all(expected_stages %in% main$stage[main$status %in% "exported"])) {
    cat("Partial CSV: ", output, "\n", sep = "")
    stop("At least one requested main-model cache did not export. See export_status rows.")
  }
  audit_stages <- c("03", expected_stages)
  declared <- Filter(function(j) j$stage %in% audit_stages && j$status == "completed", plan)
  status <- published[result_type == "export_status" & status == "exported"]
  exported <- paste(status$stage, status$analysis_type, status$analysis_id, sep = "/")
  declare_key <- function(j) paste(j$stage, j$analysis_type, j$analysis_id, sep = "/")
  missing <- setdiff(vapply(declared, declare_key, character(1L)), exported)
  if (length(missing)) {
    cat("Partial CSV: ", output, "\n", sep = "")
    stop("Some models marked completed lack verified exports: ", paste(missing, collapse = ", "))
  }
  incomplete <- published[result_type == "export_status" & stage %in% audit_stages &
    (status %in% c("counts_unavailable", "reference_Q_unavailable",
                   "intensity_covariance_unavailable", "covariate_scaling_unavailable") |
     (status == "raw_covariate_scale_unavailable" & analysis_type == "primary" & term == "age") |
     (status == "no_accepted_cache" & (stage == "03" | analysis_type == "nested_reference")))]
  if (nrow(incomplete)) {
    cat("Partial CSV: ", output, "\n", sep = "")
    stop("Saved model components need review: ",
         paste(unique(paste(incomplete$stage, incomplete$analysis_id, incomplete$status, sep = "/")), collapse = ", "))
  }
  put(data.table::data.table(result_type = "export_audit", status = "complete",
    note = "Verified main and declared models, reference Q, saved intensity covariance and primary age scale."))
  if (!is.null(final_path)) {
    dir.create(dirname(final_path), recursive = TRUE, showWarnings = FALSE)
    save_csv_utf8(data.table::rbindlist(blocks), final_path)
    unlink(output)
    output <- final_path
  }
  show_progress(sprintf("Finished | total %.1f s", elapsed_total()))
  cat("Export checks passed.\n")
  cat("Final CSV: ", output, "\n", sep = "")
  invisible(output)
}

argv <- commandArgs(trailingOnly = TRUE)
project <- if (length(argv)) argv[[1L]] else utils::choose.dir(caption = "Select the Kailuan project folder")
if (is.na(project) || !nzchar(project)) stop("No project folder selected.")
choose_at_start <- length(argv) >= 2L && identical(argv[[2L]], "choose")
choose_on_error <- choose_at_start || interactive()
worker_input <- if (choose_at_start && !interactive()) file("stdin", open = "r") else NULL
workers <- if (choose_at_start || (interactive() && length(argv) < 2L)) {
  choose_workers("Parallel workers (1-4, Enter = 4): ", default = 4L, input = worker_input)
} else if (length(argv) >= 2L) as.integer(argv[[2L]]) else 4L
if (is.na(workers) || !workers %in% 1:4) stop("Use 1 to 4 workers.")
scenario <- if (length(argv) >= 3L) argv[[3L]] else site_key
final_path <- if (length(argv) >= 4L) argv[[4L]] else NULL
expected_stages <- if (length(argv) >= 5L) strsplit(argv[[5L]], ",", fixed = TRUE)[[1L]] else c("04", "04B")
run_export(project, workers, scenario, final_path, expected_stages, choose_on_error, worker_input)
if (!is.null(worker_input)) close(worker_input)
