# Memory failures reported by msm's C code (2026-12-02).
#
# When the computer runs out of memory inside msm, R reports "'R_Calloc' could not allocate memory".
# field_memory_failure recognised only "cannot allocate" and similar wording, so on the Kailuan run
# 11 of 30 bootstrap attempts of 03 and several 04B fits were recorded as failures instead of being
# queued and tried again. This file, sourced last, widens the recognition, draws those bootstrap
# attempts again with their own seeds, and lets a content-1 candidate short of memory be retried.
# It is outside the fit and prediction recipes of cache_keys.R, so fitted models and successful
# bootstrap attempts stay valid.

if (!isTRUE(attr(field_memory_failure, "memory_retry_wrapped"))) {
  .memory_retry_base <- list(tongren_boot_replicates = tongren_boot_replicates)
}

field_memory_failure <- function(x) {
  text <- if (is.list(x)) rapply(x, as.character, classes = "character", how = "unlist") else as.character(x)
  any(grepl("cannot allocate|could not (re-)?allocate|bad_alloc|memory exhausted|无法分配|不能分配",
    as.character(text)))
}
attr(field_memory_failure, "memory_retry_wrapped") <- TRUE

field_draw_memory_failure <- function(draw) {
  !is.null(draw) && field_memory_failure(c(draw$error, draw$value_error))
}

# Number of attempts in a finished bootstrap result that ran out of memory; such a result is not reused.
field_bootstrap_memory_failures <- function(result) {
  audit <- if (is.list(result) && !is.null(result$audit)) result$audit else
    if (is.list(result) && !is.null(result$bootstrap_audit)) result$bootstrap_audit else NULL
  if (is.null(audit) || !nrow(audit)) return(0L)
  text <- c(if ("error" %in% names(audit)) as.character(audit$error), if ("value_error" %in% names(audit)) as.character(audit$value_error))
  sum(vapply(text, field_memory_failure, logical(1)))
}

# Clear attempts that ran out of memory from a checkpoint so that they are drawn again (same seed).
field_drop_memory_draws <- function(checkpoint_path) {
  if (is.null(checkpoint_path)) return(invisible(0L))
  dropped <- 0L
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (is.list(checkpoint$results)) {
      bad <- vapply(checkpoint$results, field_draw_memory_failure, logical(1))
      if (any(bad)) {
        checkpoint$results[bad] <- list(NULL)
        save_rds_atomic(checkpoint, checkpoint_path, compress = "gzip")
        dropped <- sum(bad)
      }
    }
  }
  done <- list.files(dirname(checkpoint_path), full.names = TRUE,
    pattern = paste0("^", gsub("([.])", "\\\\\\1", basename(checkpoint_path)), "[.].*[.]done[.]rds$"))
  for (f in done) if (field_draw_memory_failure(tryCatch(readRDS(f), error = function(e) NULL))) {
    unlink(f)
    dropped <- dropped + 1L
  }
  if (dropped) cat(sprintf("[bootstrap] %d attempts that ran out of memory are drawn again with their own seeds\n", dropped))
  invisible(dropped)
}

tongren_boot_replicates <- function(fit, statistic, B, cores, seed, run_one = NULL,
                                    checkpoint_path = NULL, fingerprint = NULL,
                                    batch_size = 30L) {
  field_drop_memory_draws(checkpoint_path)
  .memory_retry_base$tongren_boot_replicates(fit, statistic, B, cores, seed, run_one = run_one,
    checkpoint_path = checkpoint_path, fingerprint = fingerprint, batch_size = batch_size)
}

# A content-1 candidate records its fitting error instead of raising it; raise a memory failure so
# that the slot logic waits and tries again (from the saved iterate) instead of recording a failure.
run_content1_job <- function(job) {
  result <- job$run(job$index)
  text <- c(result$diagnostics$error, result$error)
  if (globalenv()$field_memory_failure(text)) stop(text[nzchar(text)][1L])
  result
}
environment(run_content1_job) <- baseenv()

# Content-2 models fitted side by side before a report (2026-12-03).
# 1. A model short of memory is no longer written off as an error: the memory failure is raised, so the
#    slot logic waits and tries again from the saved iterate, as for every other fit.
# 2. A model that does not pass is logged with the reason from its candidate diagnostics, not only
#    "did not pass the numerical gate".
field_gate_failure_text <- function(diagnostics) {
  keys <- intersect(c("failure_reason", "gate_note", "se_rebuild_note", "derivative_retry_reason",
    "largest_stored_standard_errors"), names(diagnostics))
  reasons <- unique(stats::na.omit(as.character(unlist(diagnostics[, keys, with = FALSE]))))
  reasons <- reasons[nzchar(reasons)]
  numbers <- intersect(c("newton_SE", "scaled_condition", "hessian_difference", "gradient_difference_SE",
    "se_msm_max_rel_difference"), names(diagnostics))
  shown <- vapply(numbers, function(k) paste0(k, "=", signif(suppressWarnings(as.numeric(diagnostics[[k]][1L])), 3)), character(1))
  paste0("did not pass the numerical gate",
    if (length(reasons)) paste0(": ", paste(reasons, collapse = " | ")) else "",
    if (length(shown)) paste0(" [", paste(shown, collapse = ", "), "]") else "")
}

content2_prefit_job <- function(path) {
  job <- readRDS(path)
  job$covariates <- lapply(job$covariates, function(f) stats::as.formula(f, env = baseenv()))
  config <- load_analysis_config()
  started <- Sys.time()
  answer <- tryCatch({
    z <- do.call(fit_stage_model_multistart_shared, c(job, list(config = config)))
    if (is.null(z$fit)) field_gate_failure_text(z$diagnostics) else ""
  }, error = function(e) {
    if (field_memory_failure(conditionMessage(e))) stop(e)
    conditionMessage(e)
  })
  try(cat(sprintf("%s  %s  %.1f min  %s\n", format(Sys.time()), basename(job$candidate_cache_prefix),
    as.numeric(difftime(Sys.time(), started, units = "mins")), if (nzchar(answer)) answer else "passed"),
    file = file.path("..", "process_cx8", "run_logs", paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")), append = TRUE), silent = TRUE)
  answer
}

# Planning a report's models runs each model call once without fitting. A call that fails before it is
# planned used to be skipped in silence (the 04 primary model on site); it is now logged. Such a model is
# fitted later, in the report itself.
field_plan_try <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    message_text <- conditionMessage(e)
    if (!identical(message_text, "planned"))
      try(cat(sprintf("%s  %s  not planned (fitted later in the report): %s\n", format(Sys.time()), label, message_text),
        file = file.path("..", "process_cx8", "run_logs", paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")),
        append = TRUE), silent = TRUE)
    invisible(NULL)
  })
}
