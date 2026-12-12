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
# A content-1 candidate records its fitting error instead of raising it; raise a memory failure so
# that the slot logic waits and tries again (from the saved iterate) instead of recording a failure.
run_content1_job <- function(job) {
  result <- job$run(job$index)
  text <- c(result$diagnostics$error, result$error)
  if (globalenv()$field_memory_failure(text)) stop(text[nzchar(text)][1L])
  result
}
environment(run_content1_job) <- baseenv()
# Planning a report's models runs each model call once without fitting. A call that fails before it is
# planned used to be skipped in silence (the 04 primary model on site); it is now logged. Such a model is
# fitted later, in the report itself.
field_plan_try <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    message_text <- conditionMessage(e)
    if (!identical(message_text, "planned"))
      try(cat(sprintf("%s  %s  not planned (fitted later in the report): %s\n", format(Sys.time()), label, message_text),
        file = file.path("..", "process_v2", "run_logs", paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")),
        append = TRUE), silent = TRUE)
    invisible(NULL)
  })
}
