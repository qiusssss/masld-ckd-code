# Hash the executable dependencies of each scientific operation. Parsed code omits
# source paths, comments and line endings. Rendering uses separate stage receipts.
field_code_recipes <- function(code_dir) {
  files <- file.path(code_dir, c("functions.R", "em_initial.R", "matrix_refit.R", "fit_gate.R", "fast_score.R", "cohorts.R"))
  definitions <- list()
  for (file in files) for (expr in parse(file, keep.source = FALSE, encoding = "UTF-8")) {
    if (is.call(expr) && identical(expr[[1L]], quote(`<-`)) && is.symbol(expr[[2L]]))
      definitions[[as.character(expr[[2L]])]] <- expr[[3L]]
  }
  recipe <- function(roots) {
    stopifnot(all(roots %in% names(definitions)))
    # Execution and disk helpers do not enter the scientific likelihood.
    runtime <- c("field_parallel", "field_start_workers", "field_run_task",
      "field_worker_function", "analysis_lapply", "analysis_worker_count",
      "tongren_bounded_mclapply", "save_rds_atomic", "save_csv_utf8", "commit_output_file",
      "read_model_cache", "analysis_fingerprint", "object_md5", "field_code_recipes")
    pending <- roots
    selected <- character()
    while (length(pending)) {
      selected <- union(selected, pending)
      refs <- unique(unlist(lapply(definitions[pending], all.names)))
      pending <- setdiff(intersect(refs, names(definitions)), c(selected, runtime))
    }
    # Convert to text before serializing to avoid environments and source refs.
    object_md5(lapply(definitions[sort(selected)], deparse, width.cutoff = 500L))
  }
  list(cohort = recipe(c("prepare_project_cohorts", "load_exposure_visits", "build_content1_panel",
      "apply_content1_glycemia_state_definition", "apply_ckd_analysis_aliases",
      "prepare_content2_panel", "prepare_content2_binary_panel")),
    fit = recipe(c("make_qmatrix", "fit_content1_multistart", "fit_piecewise_compatible_null",
      "model_comparison", "fit_stage_model_multistart_shared", "fit_no_covariate_reference",
      "fit_content2_sensitivity_model", "msm.optim.fieldnlm", "run_content2_subgroups",
      "fit_stage_model", "em_start_for_panel")),
    prediction = recipe(c("content1_probability_bootstrap", "content2_standardized_ckd_probabilities",
      "tongren_boot_replicates")))
}

field_fit_options <- function(config) {
  config$model[c("initialization_methods", "optimizer_checks", "pci_confirmed",
    "pci_cutpoints_years",
    "loglik_multistart_tolerance", "longitudinal_missing_method")]
}

field_rmd_fit_recipe <- function(path) {
  # Model-only blocks in these reports are bounded with two standalone comments.
  # Model inputs assembled outside these blocks (panels, formulas, constraints,
  # time partitions, etc.) also have their own stage-specific fingerprints.
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  starts <- which(lines == "# BEGIN MODEL RECIPE")
  ends <- which(lines == "# END MODEL RECIPE")
  stopifnot(length(starts) == length(ends), length(starts) > 0L,
    all(starts < ends), all(head(ends, -1L) < tail(starts, -1L)))
  blocks <- Map(function(a, b) {
    e <- parse(text = lines[(a + 1L):(b - 1L)], keep.source = FALSE)
    vapply(e, function(x) paste(deparse(x, width.cutoff = 500L), collapse = "\n"), character(1))
  }, starts, ends)
  object_md5(blocks)
}

field_fit_recipe <- function(path, config, implementation) {
  object_md5(list(implementation = implementation, report_fit_code = field_rmd_fit_recipe(path),
    gradient = if (isTRUE(config$kailuan$USE_NUMERICAL_GRADIENT))
      list(mode = "numDeriv", score = deparse(body(field_numerical_score)),
           package = as.character(utils::packageVersion("numDeriv"))) else
      list(mode = "analytic_frechet", score = deparse(body(field_native_score())), expm = deparse(body(fast_score_expm)), plan = deparse(body(fast_score_plan))),
    model_options = field_fit_options(config), msm = as.character(utils::packageVersion("msm"))))
}

# Direct Rmd renders and the Windows launcher use the same cache contracts.
field_set_stage_recipes <- function(code_dir, stage) {
  Sys.setenv(KAILUAN_REPORT_STAGE = stage)
  cfg <- load_analysis_config(code_dir)
  recipes <- field_code_recipes(code_dir)
  key <- field_fit_recipe(file.path(code_dir, paste0(stage,"_report.Rmd")), cfg, recipes$fit)
  do.call(Sys.setenv, setNames(list(key), paste0("KAILUAN_FIT_VERSION_",stage)))
  Sys.setenv(KAILUAN_PREDICTION_VERSION = recipes$prediction)
}

field_report_versions <- function(code_dir, config, data_hash, stage_files) {
  recipes <- field_code_recipes(code_dir)
  stages <- names(stage_files)
  fit_stages <- intersect(stages, c("03", "04", "04B"))
  fit_keys <- vapply(fit_stages, function(stage) field_fit_recipe(
    file.path(code_dir, stage_files[[stage]]), config, recipes$fit), character(1))
  # Receipts govern HTML regeneration. They can safely include presentation code.
  shared <- file.path(code_dir, c("functions.R", "em_initial.R", "matrix_refit.R", "fit_gate.R", "fast_score.R", "analysis_config.R",
    "cache_keys.R", "cohorts.R", "kailuan_import.R", "report_style.css", "../bootstrap/render_stage.R"))
  report_keys <- vapply(stages, function(stage) analysis_fingerprint(
    c(file.path(code_dir, stage_files[[stage]]), shared),
    list(data = data_hash, endpoint = config$ckd_endpoint, glycemia = config$glycemia_state,
      split = config$model$pci_cutpoints_years, horizon = config$model$primary_times_years,
      B = config$model$bootstrap_repetitions, seed = config$seed, accept_se = gate_accept_se(), fit = fit_keys[stage],
      prediction = recipes$prediction), c("msm", "data.table")), character(1))
  list(fits = fit_keys, prediction = recipes$prediction, reports = report_keys)
}
