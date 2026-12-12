a <- commandArgs(trailingOnly = TRUE)
code_dir <- a[1]; log_file <- a[2]; result_file <- a[3]; budget <- a[4]
project_root <- dirname(code_dir)
run <- function() {
  setwd(code_dir)
  marker <- file.path(project_root, "process_v2", ".active_stage_03.txt")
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
  # [Q13] Use the same raw fits as 03. Neither model has a time term.
  panel <- readRDS(cohort_path(config, "content1"))
  folder <- config$model$q13_folder
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  estimate <- function(include) tryCatch({
    q <- make_qmatrix(include_q13 = include, include_death = TRUE)
    initial <- field_start_q(field_initial_candidates(panel, q, config), "em5")
    input <- content1_model_input(panel, q)
    input$data <- as.data.table(input$data)[, .(patientid, time_years, state, obstype)]
    content1_raw_fit(input, initial, file.path(config$paths$work_root, "raw_fits"))
  }, error = function(e) {
    if (field_memory_failure(conditionMessage(e))) stop(e)
    e
  })
  check <- content1_q13_compare(estimate(FALSE), estimate(TRUE))
  save_csv_utf8(check$table, file.path(folder, "q13_check.csv"))
  print(check$table)
  if (is.na(check$include)) stop("q13 comparison unavailable. See q13_check.csv")
  save_rds_atomic(check$include, file.path(folder, "selected.rds"))
  paste("Time-homogeneous / q13", check$include)
}
answer <- tryCatch(list(ok = TRUE, value = run()), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
saveRDS(answer, result_file)
if (!isTRUE(answer$ok)) { cat("ERROR: ", answer$error, "\n", sep = "", file = stderr()); quit(save = "no", status = 1L) }
