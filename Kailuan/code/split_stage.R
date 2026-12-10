# Choose the time model (five cut points or homogeneous) and q13 before all other analyses.
# q13 is always compared under the chosen time model, 8 years included: the earlier q13 evidence was
# obtained with the previous death and loss-to-follow-up definitions.
# Each model is fitted once from the em5 start and passes its numerical audit in the same task, so the
# chosen fit enters the main analysis as it is. A candidate that fails is kept in the table and not used.
a <- commandArgs(trailingOnly = TRUE)
code_dir <- a[1]; log_file <- a[2]; result_file <- a[3]; budget <- a[4]
project_root <- dirname(code_dir)
run <- function() {
  setwd(code_dir)
  marker <- file.path(project_root, "process_cx8", ".active_stage_03.txt")
  token <- basename(result_file)
  Sys.setenv(KAILUAN_STAGE = "03", KAILUAN_REPORT_STAGE = "03", KL_STAGE_MARKER = marker, KL_STAGE_TOKEN = token, TONGREN_NCORES = budget)
  on.exit(unlink(marker, force = TRUE), add = TRUE)
  writeLines(c(paste0("pid=", Sys.getpid()), paste0("host=", Sys.getenv("COMPUTERNAME", Sys.info()[["nodename"]])),
    "stage=03", paste0("token=", token)), marker)
  options(encoding = "UTF-8", mc.cores = as.integer(budget), kailuan.workers = as.integer(budget))
  if (.Platform$OS.type == "windows") .libPaths(c(file.path(project_root, "library_R453"), .Library))
  suppressPackageStartupMessages(library(data.table))
  source("functions.R", local = .GlobalEnv, encoding = "UTF-8")
  setDTthreads(1L)
  options(width = 200L)
  con <- file(log_file, open = "wt", encoding = "UTF-8")
  sink(con, split = TRUE); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  config <- load_analysis_config(code_dir)
  settings <- config$kailuan
  default <- 8
  minimum <- as.integer(if (is.null(settings$SPLIT_MIN_EVENTS)) 10L else settings$SPLIT_MIN_EVENTS)
  panel <- readRDS(cohort_path(config, "content1"))
  cuts <- sort(unique(c(config$model$split_candidates, default)))
  cuts <- cuts[cuts < max(panel$time_years)]
  folder <- config$model$split_folder
  dir.create(folder, showWarnings = FALSE)
  file <- function(x) file.path(folder, x)
  key <- object_md5(list("split_v6", panel, cuts, minimum, config$definitions, gate_version(), gate_accept_se(),
    getOption("kailuan.gradient_mode"), as.character(utils::packageVersion("msm"))))
  if (all(file.exists(file(c("split_decision.csv", "q13_check.csv", "selected.txt", "key.txt", "summary.txt")))) && identical(readLines(file("key.txt"), warn = FALSE)[1L], key)) {
    cat(readLines(file("summary.txt"), warn = FALSE), sep = "\n")
    return(paste(readLines(file("selected.txt"), warn = FALSE)[1:2], collapse = " / q13 "))
  }
  unlink(file(c("selected.txt", "key.txt", "q13_check.csv", "summary.txt")))
  assign("RUN_SCRATCH_PATH", file.path(config$paths$cache_dir, "scratch", "content1_markov", ""), envir = .GlobalEnv)
  dir.create(RUN_SCRATCH_PATH, recursive = TRUE, showWarnings = FALSE)
  death <- config$definitions$supports_death
  raw <- file.path(config$paths$work_root, "raw_fits")
  q_free <- make_qmatrix(include_q13 = TRUE, include_death = death)
  starts <- field_initial_candidates(panel, q_free, config)
  if (inherits(starts$em5, "error")) stop(starts$em5)
  workers <- function(n) analysis_worker_count(config$model$sensitivity_parallel_cores, n,
    reserve_cores = config$model$parallel_reserve_cores, auto_max_cores = config$model$parallel_auto_max_cores)
  candidate <- function(k, q, s) prepare_content1_candidates(panel, q, k, config, if (is.null(k)) "Time-homogeneous Markov" else "Piecewise-constant Markov", s, fit_only = TRUE)
  saved <- function(k, q, s) tryCatch(content1_audited_fit(local({
    m <- content1_model_input(panel, q, k)
    keep <- intersect(c("patientid", "time_years", "state", "obstype", "timeperiod"), names(m$data))
    m$data <- as.data.table(m$data)[, keep, with = FALSE]
    m
  }), k, field_start_q(s, "em5"), raw), error = identity)
  p <- panel[state %in% 1:5, .(patientid, time_years, state)]
  setorder(p, patientid, time_years)
  p[, `:=`(to = shift(state, type = "lead"), t1 = shift(time_years, type = "lead")), by = patientid]
  p <- p[!is.na(to)]
  moves <- which(q_free > 0 & row(q_free) != col(q_free), arr.ind = TRUE)
  support <- rbindlist(lapply(cuts, function(k) {
    n <- vapply(seq_len(nrow(moves)), function(i) c(p[state == moves[i, 1] & to == moves[i, 2] & t1 <= k, .N],
      p[state == moves[i, 1] & to == moves[i, 2] & time_years >= k, .N]), integer(2))
    data.table(cut_years = k, fewest_transitions_before = min(n[1, ]), fewest_transitions_after = min(n[2, ]))
  }))
  support[, supported := pmin(fewest_transitions_before, fewest_transitions_after) >= minimum]
  # Decided from the data alone: a cut point with too few observed transitions is recorded and not fitted.
  skipped <- support[supported == FALSE, cut_years]
  if (length(skipped)) cat("Not fitted (fewer than ", minimum, " directly observed transitions of some type before or after): ", paste(skipped, collapse = ", "), " years\n", sep = "")
  if (!any(support$supported)) { save_csv_utf8(support, file("split_decision.csv")); stop("No cut point has enough directly observed transitions. See split_decision.csv, or enter the choice with USE_FILLED_CHOICE.") }
  jobs <- c(do.call(c, lapply(setdiff(cuts, skipped), candidate, q = q_free, s = starts)), candidate(NULL, q_free, starts))
  cat("Time models: ", paste(setdiff(cuts, skipped), collapse = ", "), " years and homogeneous; workers ", workers(length(jobs)), "; ", as.character(Sys.time()), "\n", sep = "")
  fits <- rbindlist(field_parallel(jobs, run_content1_job, workers(length(jobs))), fill = TRUE)
  if (length(skipped)) fits <- rbindlist(list(fits, data.table(model = "Piecewise-constant Markov", cut_years = skipped, error = "not fitted: too few directly observed transitions")), fill = TRUE)
  for (v in c("accepted", "AIC", "parameters", "max_abs_gradient", "error")) if (!v %in% names(fits)) fits[, (v) := NA]
  fits[is.na(accepted), accepted := FALSE]
  table <- merge(fits, support, by = "cut_years", all.x = TRUE)
  table[, usable := is.finite(log_likelihood) & accepted & (is.na(cut_years) | supported %in% TRUE)]
  base <- table[is.na(cut_years)]
  ok <- table[usable %in% TRUE & !is.na(cut_years)]
  if (!base$usable) { save_csv_utf8(table, file("split_decision.csv")); stop("The homogeneous model was not accepted. See split_decision.csv") }
  reason <- character()
  if (nrow(ok)) {
    best <- ok[which.max(log_likelihood)]
    cut <- best$cut_years
    reason <- "Highest log-likelihood among accepted and supported cut points (equal parameter count)."
    current <- ok[cut_years == default]
    if (nrow(current) && cut != default && current$AIC - best$AIC < 2) {
      cut <- default
      reason <- "8 years is within 2 AIC units of the best cut point and is kept."
    }
    if (length(cuts) > 1L && cut %in% range(cuts)) reason <- paste(reason, "NOTE: at the edge of the candidate range.")
    chosen <- ok[cut_years == cut]
    statistic <- max(0, 2 * (chosen$log_likelihood - base$log_likelihood))
    df <- chosen$parameters - base$parameters
    p_value <- pchisq(statistic, df, lower.tail = FALSE)
    homogeneous <- p_value >= 0.05
    reason <- paste0(reason, sprintf(" Versus homogeneous: LRT chi-square %.1f, df %d, p %.3g.", statistic, as.integer(df), p_value),
      if (homogeneous) " Homogeneous model chosen." else " Piecewise model chosen.")
  } else {
    save_csv_utf8(table, file("split_decision.csv"))
    stop("No cut point was accepted and supported; nothing was chosen. See split_decision.csv, or enter the choice with USE_FILLED_CHOICE.")
  }
  table[, `:=`(delta_AIC_vs_homogeneous = AIC - base$AIC, selected = if (homogeneous) is.na(cut_years) else cut_years %in% cut)]
  table[selected == TRUE, decision := reason]
  keep <- c("cut_years", "model", "log_likelihood", "parameters", "AIC", "delta_AIC_vs_homogeneous", "max_abs_gradient", "accepted",
    "fewest_transitions_before", "fewest_transitions_after", "supported", "usable", "selected", "decision", "error")
  table <- table[order(is.na(cut_years), cut_years), intersect(keep, names(table)), with = FALSE]
  save_csv_utf8(table, file("split_decision.csv"))
  shown <- table[, .(time_model = ifelse(is.na(cut_years), "homogeneous", paste(cut_years, "years")), log_likelihood = round(log_likelihood, 2), AIC = round(AIC, 2),
    delta_AIC = round(delta_AIC_vs_homogeneous, 2), accepted, before = fewest_transitions_before, after = fewest_transitions_after, selected)]
  text <- c(utils::capture.output(print(as.data.frame(shown), row.names = FALSE)), reason)
  # q13: compared under the chosen time model, whichever it is.
  k <- if (homogeneous) NULL else cut
  q_zero <- make_qmatrix(include_q13 = FALSE, include_death = death)
  s_zero <- field_initial_candidates(panel, q_zero, config)
  cat("q13 comparison under the chosen time model; ", as.character(Sys.time()), "\n", sep = "")
  z <- field_parallel(candidate(k, q_zero, s_zero), run_content1_job, 1L)[[1L]]
  zero <- if (nzchar(z$error)) simpleError(z$error) else saved(k, q_zero, s_zero)
  check <- content1_q13_compare(zero, saved(k, q_free, starts), k)
  save_csv_utf8(check$table, file("q13_check.csv"))
  if (is.na(check$include)) stop("The model with q13 fixed at zero was not accepted under the chosen time model, so q13 cannot be compared. See q13_check.csv, or enter the choice with USE_FILLED_CHOICE.")
  include <- check$include
  text <- c(text, "", utils::capture.output(print(as.data.frame(check$table[, .(q13, accepted, log_likelihood, AIC, delta_AIC, q13_period1, q13_period2, five_year_probability_max_change)]), row.names = FALSE)),
    paste("q13:", if (include) "estimated" else "fixed at zero"))
  value <- if (homogeneous) "homogeneous" else as.character(cut)
  writeLines(text, file("summary.txt"), useBytes = TRUE)
  writeLines(c(value, as.character(include), as.character(cut)), file("selected.txt"))
  writeLines(key, file("key.txt"))
  cat(text, sep = "\n")
  paste(value, "/ q13", include)
}
answer <- tryCatch(list(ok = TRUE, value = run()), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
saveRDS(answer, result_file)
if (!isTRUE(answer$ok)) { cat("ERROR: ", answer$error, "\n", sep = "", file = stderr()); quit(save = "no", status = 1L) }
