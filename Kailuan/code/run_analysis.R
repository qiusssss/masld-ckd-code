#!/usr/bin/env Rscript
# Windows-safe single entry: always visit stages from 01, reuse each stage's
# fingerprinted scientific caches, and retain all completed checkpoints.
run_context <- new.env(parent = emptyenv())
run_context$root <- NULL
run_context$may_write <- FALSE
run_context$stages_started <- FALSE
escape_progress <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub("'", "&#39;", x, fixed = TRUE)
}
progress_owner_meta <- function() paste0(
  "<meta name='kailuan-page-owner' content='runner'>",
  "<meta name='kailuan-run-token' content='", escape_progress(Sys.getenv("KAILUAN_RUN_TOKEN")), "'>")
write_early_progress <- function(state, detail = "") {
  if (!isTRUE(run_context$may_write) || is.null(run_context$root)) return(invisible(NULL))
  # A direct R invocation may start just after this process releases its lock.
  # Never replace a newer process_cx8's page while reporting an earlier failure.
  lock <- file.path(run_context$root, "process_cx8", ".analysis_lock")
  if (dir.exists(lock)) {
    owner <- tryCatch(readLines(file.path(lock, "owner.txt"), warn = FALSE), error = function(e) character())
    if (!paste0("pid=", Sys.getpid()) %in% owner) return(invisible(NULL))
  }
  heading <- switch(state, failed = "自动检查失败，分析已停止", completed = "自动检查已通过", "正在自动核验代码与数据接口")
  log <- Sys.getenv("KAILUAN_BOOTSTRAP_LOG")
  page <- paste0("<!doctype html><html lang='zh-CN'><meta charset='utf-8'><meta http-equiv='refresh' content='5'>",
    progress_owner_meta(), "<title>开滦分析进度</title><style>body{font:17px 'Segoe UI',sans-serif;max-width:1050px;margin:35px auto;padding:20px;color:#203344}",
    "pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f2f5f7;padding:18px}a{color:#175fbb}</style>",
    "<h1>开滦分析进度</h1><h2>", heading, "</h2><pre>", escape_progress(detail), "</pre>",
    if (nzchar(log)) paste0("<p><a href='", escape_progress(log), "'>打开详细运行日志</a></p>") else "",
    "<p>更新时间：", Sys.time(), "。此页面每5秒自动刷新。</p>",
    "<p>程序会检查数据并按模型依赖运行分析，无需手工检查或修改参数。出现错误时，请把本页和日志发给研究负责人。</p>",
    "<p>已经完成的数据与模型缓存保留；修复后仍双击 START_ANALYSIS.cmd。</p></html>")
  writeLines(enc2utf8(page), file.path(run_context$root, "PROGRESS.html"), useBytes = TRUE)
  invisible(NULL)
}
run_render_process <- function(job, slots) {
  result_file <- paste0(job$log, ".result.rds")
  status <- system2(job$rscript, args = c("--vanilla",
    shQuote(job$renderer), shQuote(job$code_dir), shQuote(job$report),
    shQuote(job$stage), shQuote(job$definition), shQuote(job$log),
    shQuote(result_file), as.character(slots), shQuote(job$exposure)),
    stdout = "", stderr = "")
  result <- if (file.exists(result_file))
    tryCatch(readRDS(result_file), error = function(e) NULL) else NULL
  unlink(result_file)
  if (as.integer(status) != 0L || !isTRUE(result$ok)) {
    detail <- if (!is.null(result$error)) result$error else paste("R stage process exit", status)
    return(list(ok = FALSE, error = detail))
  }
  if (!file.exists(result$html) || !isTRUE(file.info(result$html)$size > 0L))
    return(list(ok = FALSE, error = paste("Missing completed HTML", result$html)))
  result
}

# 03 (and the independent 02) start at once. As soon as 03 has saved its accepted main model, 04 and
# 04B can start beside it. Reserve actual slots for unfinished reports.
run_shared_reports <- function(first, later, later_stages, marker, workers, started, finished,
                               execute = run_render_process) {
  path <- file.path(run_context$root, "process_cx8", "slots", "report_reservations.rds")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  old_reservations <- Sys.getenv("KL_REPORT_RESERVATIONS")
  Sys.setenv(KL_REPORT_RESERVATIONS = path)
  on.exit({
    Sys.setenv(KL_REPORT_RESERVATIONS = old_reservations)
    unlink(path)
  }, add = TRUE)
  reservations <- list()
  if (any(vapply(first, function(job) job$stage == "03", logical(1)))) {
    reservations[["03"]] <- seq_len(max(1L, workers %/% 2L))
  }
  reserve <- function(stages) {
    available <- setdiff(seq_len(workers), unlist(reservations, use.names = FALSE))
    missing <- setdiff(stages, names(reservations))
    for (k in seq_len(min(length(available), length(missing)))) {
      reservations[[missing[k]]] <<- available[k]
    }
  }
  publish <- function() save_rds_atomic(reservations, path)
  reserve(later_stages)
  publish()

  n <- max(1L, min(workers, 3L)) + as.integer(any(vapply(first, function(job) job$stage == "02", logical(1))))
  launchers <- parallelly::makeClusterPSOCK(n, rscript_libs = .libPaths())
  on.exit(parallel::stopCluster(launchers), add = TRUE, after = FALSE)
  active <- vector("list", n)
  busy <- function() which(!vapply(active, is.null, logical(1)))
  start <- function(job, slots) {
    node <- which(vapply(active, is.null, logical(1)))[1L]
    started(job, slots)
    parallel:::sendCall(launchers[[node]], execute, list(job, as.integer(slots)), tag = node)
    active[[node]] <<- job
  }
  for (job in first) start(job, if (job$stage == "02") 1L else workers)
  pending <- list()
  prepared <- FALSE
  repeat {
    parent_running <- any(vapply(active, function(j) identical(j$stage, "03"), logical(1)))
    if (!prepared && (!parent_running || file.exists(marker))) {
      prepared <- TRUE
      jobs <- later()
      pending <- setNames(jobs, vapply(jobs, `[[`, character(1), "stage"))
      reservations[setdiff(intersect(names(reservations), later_stages), names(pending))] <- NULL
      reserve(names(pending))
      publish()
    }
    for (stage in intersect(names(pending), names(reservations))) {
      start(pending[[stage]], workers)
      pending[[stage]] <- NULL
    }
    if (!length(busy())) {
      stopifnot(prepared, !length(pending))
      break
    }
    at <- busy()
    if (!any(socketSelect(lapply(at, function(i) launchers[[i]]$con), write = FALSE, timeout = 1))) next
    received <- parallel:::recvOneResult(launchers[at])
    node <- at[received$node]
    result <- received$value
    if (!is.list(result) || is.null(result$ok)) result <- list(ok = FALSE, error = as.character(result)[1L])
    job <- active[[node]]
    active[node] <- list(NULL)
    reservations[[job$stage]] <- NULL
    reserve(names(pending))
    publish()
    finished(job, result)
  }
  invisible(NULL)
}

# Jobs here have already satisfied their report dependencies. The socket
# launchers only wait for Rscript. The budget counts simultaneous computations.
run_ready_reports <- function(jobs, workers, started, finished, execute = run_render_process) {
  if (!length(jobs)) return(invisible(NULL))
  n <- min(length(jobs), 2L, workers)
  if (n == 1L) {
    for (job in jobs) {
      slots <- if (job$stage == "02") 1L else workers
      started(job, slots)
      result <- tryCatch(execute(job, slots), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
      finished(job, result)
    }
    return(invisible(NULL))
  }
  launchers <- parallelly::makeClusterPSOCK(n, rscript_libs = .libPaths())
  on.exit(parallel::stopCluster(launchers), add = TRUE)
  free <- seq_len(n)
  active <- integer(n)
  allocated <- integer(n)
  next_job <- 1L
  while (next_job <= length(jobs) || any(active != 0L)) {
    while (next_job <= length(jobs) && length(free)) {
      node <- free[1L]
      available <- workers - sum(allocated)
      jobs_left <- jobs[next_job:length(jobs)]
      slots <- if (jobs_left[[1L]]$stage == "02") 1L else if (
        length(free) >= 2L && length(jobs_left) >= 2L
      ) {
        if (jobs_left[[2L]]$stage == "02") available - 1L else ceiling(available / 2)
      } else available
      stopifnot(slots >= 1L, slots <= available)
      job <- jobs[[next_job]]
      started(job, slots)
      parallel:::sendCall(launchers[[node]], execute, list(job, as.integer(slots)), tag = next_job)
      active[node] <- next_job
      allocated[node] <- slots
      free <- free[-1L]
      next_job <- next_job + 1L
    }
    received <- parallel:::recvOneResult(launchers)
    node <- received$node
    stopifnot(identical(active[node], as.integer(received$tag)))
    result <- received$value
    if (!is.list(result) || is.null(result$ok)) result <- list(ok = FALSE, error = as.character(result)[1L])
    finished(jobs[[active[node]]], result)
    active[node] <- allocated[node] <- 0L
    free <- c(free, node)
  }
  invisible(NULL)
}

main <- function() {
  script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_argument) != 1L) stop("Run START_ANALYSIS.cmd or Rscript code/run_analysis.R")
  script_path <- gsub("~+~", " ", sub("^--file=", "", script_argument), fixed = TRUE)
  code_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
  project_root <- dirname(code_dir)
  Sys.setenv(KAILUAN_DATA_ROOT = dirname(project_root))
  run_context$root <- project_root
  formal_result <- file.path(dirname(project_root), "result_cx8")
  relative_to_project <- function(paths) {
    paths <- normalizePath(paths, winslash="/", mustWork=TRUE)
    inside <- startsWith(paths, paste0(project_root, "/"))
    if (any(!inside & !startsWith(paths, paste0(formal_result, "/"))))
      stop("Unexpected artifact location.")
    ifelse(inside, substring(paths, nchar(project_root) + 2L),
           paste0("../result_cx8/", substring(paths, nchar(formal_result) + 2L)))
  }
  work_root <- normalizePath(file.path(project_root, "process_cx8"), winslash = "/", mustWork = FALSE)
  lock_dir <- file.path(work_root, ".analysis_lock")
  if (length(list.files(work_root, pattern = "^[.]active_(stage(_[[:alnum:]]+)?|setup)[.]txt$", all.files = TRUE))) {
    stop("A prior stage/setup marker exists. Run START_ANALYSIS.cmd; it checks active processes and safely recovers stale markers.")
  }
  dir.create(work_root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.create(lock_dir, showWarnings = FALSE)) {
    stop("An analysis lock already exists. Another run may be active. Run START_ANALYSIS.cmd to check and recover stale locks safely.")
  }
  on.exit(unlink(lock_dir, recursive = TRUE, force = TRUE), add = TRUE)
  writeLines(c(paste0("pid=", Sys.getpid()), paste0("started=", Sys.time()),
    paste0("host=", Sys.getenv("COMPUTERNAME", Sys.info()[["nodename"]]))), file.path(lock_dir, "owner.txt"))
  run_context$may_write <- TRUE
  write_early_progress("running", "环境准备完成，正在自动检查代码、依赖和分析配置。")
  setwd(code_dir)
  settings <- new.env(parent = baseenv())
  settings_path <- file.path(project_root, "KAILUAN_SETTINGS.R")
  if (!file.exists(settings_path)) stop("Missing KAILUAN_SETTINGS.R")
  sys.source(settings_path, envir = settings)
  workers <- as.integer(settings$WORKERS)
  if (length(workers) != 1L || is.na(workers) || workers < 1L || workers > 8L) {
    stop("WORKERS in KAILUAN_SETTINGS.R must be an integer from 1 to 8.")
  }
  # Set before packages load; numerical libraries must not multiply PSOCK workers.
  Sys.setenv(TONGREN_NCORES = as.character(workers), OMP_NUM_THREADS = "1",
             OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")
  options(mc.cores = workers, kailuan.workers = workers, encoding = "UTF-8")
  Sys.setenv(KL_SLOTS = as.character(workers), LANGUAGE = "en")
  Sys.unsetenv(c("KL_SLOT_HELD", "KL_REPORT_RESERVATIONS"))
  unlink(file.path(work_root, "slots"), recursive = TRUE)
  if (.Platform$OS.type == "windows") {
    bundle_library <- file.path(project_root, "library_R453")
    if (!dir.exists(bundle_library)) stop("Offline library is missing. Run START_ANALYSIS.cmd first.")
    .libPaths(c(bundle_library, .Library))
    pandoc_exe <- list.files(file.path(project_root, "runtime", "pandoc"),
                             pattern = "^pandoc[.]exe$", recursive = TRUE, full.names = TRUE)
    if (length(pandoc_exe)) Sys.setenv(RSTUDIO_PANDOC = dirname(pandoc_exe[1]))
  }
  source(file.path(code_dir, "functions.R"), local = .GlobalEnv, encoding = "UTF-8")
  arguments <- commandArgs(trailingOnly = TRUE)
  quick <- identical(arguments, "--verify")
  pilot <- identical(arguments, "--rehearse")
  figures_only <- identical(arguments, "--landmark")
  Sys.unsetenv(c("KAILUAN_SHORT_RUN","TONGREN_RESULT_ROOT","TONGREN_WORK_ROOT"))
  mode_label <- if (quick) "全量数据与断点预检" else if (pilot) "抽样演练（B=3）" else if (figures_only) "血糖轨迹作图" else if(!length(arguments)) "全量分析（B=30）" else "接口检查"
  source(file.path(project_root,"bootstrap","site_verify.R"),local=TRUE,encoding="UTF-8")
  # Windows may stop between moving the old RDS aside and installing the new one.
  recover_previous <- function(folder) {
    if(!dir.exists(folder)) return()
    backups <- list.files(folder,pattern="[.]klprevious$",full.names=TRUE,recursive=TRUE)
    for(bak in backups) {
      target <- sub("[.]klprevious$","",bak)
      if (file.exists(target)) { unlink(bak); next }
      if (!file.rename(bak,target)) stop("Cannot restore last complete output: ",bak)
    }
  }
  for(folder in c("process_cx8","vwork_cx8","vresult_cx8")) recover_previous(file.path(project_root,folder))
  result_scenarios <- list.dirs(formal_result, full.names=TRUE, recursive=FALSE)
  for(folder in result_scenarios[grepl("^(sld|masld_strict)_(56|61)_", basename(result_scenarios))])
    recover_previous(folder)
  if (any(arguments %in% c("-h", "--help"))) {
    cat("START_ANALYSIS.cmd             complete formal analysis\n",
        "START_ANALYSIS.cmd --landmark  descriptive trajectory figures only\n",
        "START_ANALYSIS.cmd --check     syntax, package and configuration checks\n",
        "START_ANALYSIS.cmd --preflight import and interface checks (stage 01 only)\n", sep = "")
    write_early_progress("completed", "当前为帮助模式，尚未运行分析。正式运行请直接双击 START_ANALYSIS.cmd。")
    return(invisible(NULL))
  }
  if (length(setdiff(arguments, c("--check", "--preflight","--verify","--rehearse","--landmark"))) || length(arguments) > 1L) {
    stop("Choose no option, --check, or --preflight.")
  }
  suppressPackageStartupMessages(library(data.table))
  source(file.path(code_dir,"kailuan_import.R"),local=TRUE,encoding="UTF-8")
  source(file.path(code_dir,"cohorts.R"),local=TRUE,encoding="UTF-8")
  stages <- c("02","03","04","04B")
  stage_files <- setNames(paste0(stages,"_report.Rmd"),stages)
  assert_packages(readLines(file.path(project_root,"offline_packages","direct_packages.txt"),warn=FALSE))
  for (name in stage_files) {
    tmp <- tempfile(fileext=".R")
    knitr::purl(file.path(code_dir,name),output=tmp,quiet=TRUE)
    parse(tmp,encoding="UTF-8")
    unlink(tmp)
  }
  flags <- c("RUN_IFG_56_SENSITIVITY","RUN_CONTENT1",
             "RUN_DYNAMIC","RUN_BINARY","RUN_BASELINE")
  for (name in flags) stopifnot(is.logical(settings[[name]]),length(settings[[name]])==1L,!is.na(settings[[name]]))
  definitions <- "single_fpg"
  exposures <- "sld"
  stopifnot(length(exposures)>0L,length(definitions)>0L)
  if ("--check" %in% arguments) {cat("CHECK PASSED\n");return(invisible(NULL))}
  if (!rmarkdown::pandoc_available()) stop("Pandoc is unavailable.")
  data.table::setDTthreads(1L)
  log_dir <- file.path(work_root,"run_logs")
  dir.create(log_dir,recursive=TRUE,showWarnings=FALSE)
  run_id <- substr(Sys.getenv("KAILUAN_RUN_TOKEN", basename(tempfile("run"))),1L,16L)
  Sys.setenv(TONGREN_WORK_ROOT=work_root,TONGREN_RESULT_ROOT=formal_result,
             TONGREN_GLYCEMIA_STATE=definitions[1],KAILUAN_EXPOSURE=exposures[1])
  cfg <- load_analysis_config(code_dir)
  record <- prepare_project_visits(cfg,code_dir)
  if (figures_only) {
    source(file.path(code_dir, "landmark.R"), local = TRUE, encoding = "UTF-8")
    visits <- apply_ckd_analysis_aliases(load_exposure_visits(cfg$paths$tongren_long_clean_rds, cfg), cfg)
    render_landmark_definitions(cfg, visits, function(definition) {
      scenario <- cfg
      scenario$glycemia_state$primary_key <- definition
      d <- apply_content1_glycemia_state_definition(visits, scenario)
      p <- build_content1_panel(d, scenario)
      setattr(p, "glycemia_state_definition_key", definition)
      setattr(p, "ckd_endpoint_key", scenario$ckd_endpoint$primary_key)
      p
    })
    write_early_progress("completed", paste("轨迹图、分组统计及流程表已导出至", cfg$paths$results_dir))
    cat("LANDMARK FIGURES READY: ", cfg$paths$results_dir, "\n", sep = "")
    return(invisible(NULL))
  }
  if (quick) site_disk_and_restart(project_root,log_dir)
  if (pilot) {
    full_path <- cfg$paths$tongren_long_clean_rds
    Sys.setenv(TONGREN_WORK_ROOT=file.path(project_root,"vwork_cx8"),TONGREN_RESULT_ROOT=file.path(project_root,"vresult_cx8"),
               KAILUAN_SHORT_RUN="1")
    site_prepare_sample(full_path,code_dir)
  }
  cfg <- load_analysis_config(code_dir)
  data_hash <- unname(tools::md5sum(cfg$paths$tongren_long_clean_rds))
  versions <- field_report_versions(code_dir, cfg, data_hash, stage_files)
  for (stage in names(versions$fits)) {
    name <- paste0("KAILUAN_FIT_VERSION_", stage)
    do.call(Sys.setenv, setNames(list(unname(versions$fits[[stage]])), name))
  }
  Sys.setenv(KAILUAN_PREDICTION_VERSION = versions$prediction)
  stage_versions <- versions$reports
  stage_versions[["03"]] <- object_md5(list(report = stage_versions[["03"]],
    landmark = analysis_fingerprint(file.path(code_dir, "landmark.R"), list(),
                                    c("survival", "ggplot2", "patchwork"))))
  manifest <- list()
  nodes <- list()
  selected <- c(if(settings$RUN_BASELINE) "02", if(settings$RUN_CONTENT1 || settings$RUN_DYNAMIC || settings$RUN_BINARY) "03",
    if(settings$RUN_DYNAMIC) "04", if(settings$RUN_BINARY) "04B")
  if (any(selected != "02") && !quick && !("--preflight" %in% arguments)) {
    Sys.setenv(TONGREN_GLYCEMIA_STATE=definitions[1],KAILUAN_EXPOSURE=exposures[1])
    if (isTRUE(settings$USE_FILLED_CHOICE)) {
      cat("Time model and q13 entered by the user; no comparison is run.\n")
    } else {
      # Six models (five cut points and homogeneous), then q13 under the chosen one; then everything else.
      write_early_progress("running","正在比较 6 个时间模型（仅 em5 初值），选定后审计 q13，再自动继续。")
      cfg <- load_analysis_config(code_dir)
      cfg$ckd_endpoint$sensitivity_keys <- intersect(cfg$ckd_endpoint$sensitivity_keys, "confirmed_protocol")
      invisible(prepare_project_cohorts(cfg,c(cfg$ckd_endpoint$primary_key,cfg$ckd_endpoint$sensitivity_keys),data_hash,code_dir))
      split_log <- file.path(log_dir, paste0(run_id, "_split.log"))
      split_result <- file.path(log_dir, paste0(run_id, "_split.result.rds"))
      unlink(split_result)
      status <- system2(file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"),
        c("--vanilla", shQuote(file.path(code_dir, "split_stage.R")), shQuote(code_dir), shQuote(split_log), shQuote(split_result), workers), stdout="", stderr="")
      answer <- if (file.exists(split_result)) readRDS(split_result) else list(ok=FALSE,error=paste("split process exit",status))
      unlink(split_result)
      if (!isTRUE(answer$ok)) stop("Time-model comparison failed: ", answer$error)
      cat("CHOSEN: ", answer$value, "\nTables: ", file.path(work_root, "split"), "\n", sep="")
    }
    cfg <- load_analysis_config(code_dir)
    versions <- field_report_versions(code_dir, cfg, data_hash, stage_files)
    for (stage in names(versions$fits))
      do.call(Sys.setenv, setNames(list(unname(versions$fits[[stage]])), paste0("KAILUAN_FIT_VERSION_", stage)))
    Sys.setenv(KAILUAN_PREDICTION_VERSION = versions$prediction)
    stage_versions <- versions$reports
    stage_versions[["03"]] <- object_md5(list(report = stage_versions[["03"]], structure = cfg$model$selected_structure,
      landmark = analysis_fingerprint(file.path(code_dir, "landmark.R"), list(), c("survival", "ggplot2", "patchwork"))))
  }
  for (exposure in exposures) for (def in definitions) {
    Sys.setenv(TONGREN_GLYCEMIA_STATE=def,KAILUAN_EXPOSURE=exposure)
    cfg <- load_analysis_config(code_dir)
    key <- cfg$analysis_scenario_key
    cfg$ckd_endpoint$sensitivity_keys <- intersect(cfg$ckd_endpoint$sensitivity_keys, "confirmed_protocol")
    manifest[[key]] <- prepare_project_cohorts(cfg,c(cfg$ckd_endpoint$primary_key,cfg$ckd_endpoint$sensitivity_keys),data_hash,code_dir)
    if ("ada_single_fpg" %in% cfg$glycemia_state$sensitivity_keys && any(selected != "02")) {
      sensitivity_cfg <- cfg
      sensitivity_cfg$glycemia_state$primary_key <- "ada_single_fpg"
      manifest[[paste0(key, "_ifg56_sensitivity")]] <- prepare_project_cohorts(
        sensitivity_cfg, cfg$ckd_endpoint$primary_key, data_hash, code_dir,
        kinds = c("content1", if (settings$RUN_DYNAMIC) "dynamic", if (settings$RUN_BINARY) "binary"))
    }
    kinds <- c(if (settings$RUN_DYNAMIC) "dynamic", if (settings$RUN_BINARY) "binary")
    if (length(kinds)) {
      strict_cfg <- cfg
      strict_cfg$exposure <- "masld_strict"
      manifest[[paste0(key, "_strict_sensitivity")]] <- prepare_project_cohorts(
        strict_cfg, cfg$ckd_endpoint$primary_key, data_hash, code_dir, kinds = kinds)
    }
    if(length(selected)) nodes[[key]] <- data.frame(key=paste(key,selected,sep="/"),exposure=exposure,definition=def,stage=selected)
  }
  save_csv_utf8(rbindlist(manifest),file.path(cfg$paths$work_root,"data","cohort_counts.csv"))
  if (quick || "--preflight" %in% arguments || !length(selected)) {
    write_early_progress("completed","项目分析数据集已保存，访视按轮次及各分析集人数见 process_cx8/data。")
    cat("PROJECT DATA READY. ",if(quick) "QUICK CHECK PASSED.", "\n")
    return(invisible(NULL))
  }
  nodes <- do.call(rbind,nodes)
  rownames(nodes) <- NULL
  nodes$worker_slots <- 0L
  nodes$status <- "waiting"; nodes$started <- ""; nodes$finished <- ""; nodes$html <- ""; nodes$error <- ""
  nodes$log <- paste0("process_cx8/run_logs/", run_id, "_", gsub("/", "__", nodes$key), ".log")
  tables_path <- file.path("..", basename(cfg$paths$reports_dir),
    sub("/[^/]+$", "", nodes$key), "tables", "by_model")
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  write_progress <- function() {
    write.csv(nodes, file.path(log_dir, paste0(run_id, "_stages.csv")), row.names = FALSE, fileEncoding = "UTF-8")
    save_csv_utf8(nodes, file.path(cfg$paths$work_root, "RUN_STATUS.csv"))
    save_csv_utf8(nodes, file.path(cfg$paths$reports_dir, "report_status.csv"))
    rows <- vapply(seq_len(nrow(nodes)), function(i) paste0("<tr><td>", i, "/", nrow(nodes),
      "</td><td>", escape(nodes$key[i]), "</td><td>", nodes$worker_slots[i], "</td><td class='", nodes$status[i], "'>", escape(nodes$status[i]),
      "</td><td>", escape(nodes$started[i]), "</td><td>", escape(nodes$finished[i]), "</td><td>",
      if (nzchar(nodes$html[i])) paste0("<a href='", utils::URLencode(nodes$html[i]), "'>HTML</a> ") else "",
      if (file.exists(file.path(project_root,nodes$log[i]))) paste0("<a href='", utils::URLencode(nodes$log[i]), "'>日志</a> ") else "",
      if (nodes$stage[i] != "02" && dir.exists(file.path(project_root, tables_path[i])))
        paste0("<a href='", utils::URLencode(tables_path[i]), "/'>逐模型表格</a> ") else "",
      escape(nodes$error[i]), "</td></tr>"), character(1))
    done <- sum(nodes$status == "completed")
    page <- paste0("<!doctype html><html lang='zh-CN'><meta charset='utf-8'><meta http-equiv='refresh' content='10'>",
      progress_owner_meta(), "<title>开滦分析进度</title><style>body{font:16px Arial,sans-serif;max-width:1200px;margin:32px auto;padding:12px;color:#203344}",
      "table{border-collapse:collapse;width:100%}td,th{padding:12px;text-align:left;border-bottom:1px solid #ddd}",
      ".running{color:#175fbb}.completed{color:#157044}.failed{color:#b32727}progress{width:100%;height:28px}</style>",
      "<h1>",mode_label,"</h1><p>已完成 ", done, " / ", nrow(nodes), " 个报告阶段；当前页面每 10 秒刷新。</p>",
      "<progress max='", nrow(nodes), "' value='", done, "'></progress><p>阶段进度不是预计耗时比例。模型和 Bootstrap 的详细进度请看运行窗口及 process_cx8/run_logs。</p>",
      "<p>本次运行：", run_id, "；并行上限：", workers, "；更新：", Sys.time(), "</p>",
      "<table><tr><th>顺序</th><th>阶段</th><th>计算工位</th><th>状态</th><th>开始</th><th>完成</th><th>报告/日志/错误</th></tr>",
      paste(rows, collapse = ""), "</table><p>completed=完成；running=运行中；waiting=待运行；failed=失败；blocked=前置模型未完成；not_estimable=样本或数值诊断不支持估计。",
      "每次启动从 01 顺序检查；完成的科学计算由各模块按指纹复用缓存。本版运行断点保存在 process_cx8。</p></html>")
    writeLines(enc2utf8(page), file.path(project_root, "PROGRESS.html"), useBytes = TRUE)
  }
  dir.create(cfg$paths$reports_dir,recursive=TRUE,showWarnings=FALSE)
  write_progress()
  run_context$stages_started <- TRUE
  cat("Progress page: ", file.path(project_root, "PROGRESS.html"), "\n", sep = "")
  if (.Platform$OS.type == "windows" && Sys.getenv("KAILUAN_PROGRESS_OPENED") != "1") {
    tryCatch(utils::browseURL(file.path(project_root, "PROGRESS.html")), error = function(e) {
      cat("Open PROGRESS.html manually to view progress.\n")
    })
  }
  primary_marker <- function(current) file.path(current$paths$cache_dir, "scratch", "content1_markov", "primary.ready")
  stage_config <- function(index) {
    Sys.setenv(TONGREN_GLYCEMIA_STATE = nodes$definition[index], KAILUAN_EXPOSURE = nodes$exposure[index])
    load_analysis_config(code_dir)
  }
  prepare_job <- function(index) {
    stage <- nodes$stage[index]
    current <- stage_config(index)
    same <- nodes$definition == nodes$definition[index] & nodes$exposure == nodes$exposure[index]
    parent <- nodes$status[same & nodes$stage == "03"]
    ready <- identical(parent, "completed") || (identical(parent, "running") && file.exists(primary_marker(current)))
    if (stage %in% c("04", "04B") && !ready) {
      nodes$status[index] <<- "blocked"
      nodes$error[index] <<- "03 incomplete"
      return(NULL)
    }
    available <- manifest[[current$analysis_scenario_key]]
    kind <- switch(stage, "02" = "content1", "03" = "content1", "04" = "dynamic", "04B" = "binary")
    if (!available[CKD == current$ckd_endpoint$primary_key & dataset == kind, any(persons > 0)]) {
      nodes$status[index] <<- "not_estimable"
      nodes$error[index] <<- "No eligible participants for this analysis."
      return(NULL)
    }
    ensure_result_dirs(current)
    if (stage != "02") dir.create(file.path(current$paths$results_dir, "tables", "by_model"), showWarnings = FALSE)
    receipt <- file.path(current$paths$cache_dir, paste0("stage_", stage, ".rds"))
    key <- stage_versions[[stage]]
    if (stage %in% c("04", "04B")) {
      handoff <- content1_handoff_paths(current)
      if (!all(file.exists(handoff))) stop("Missing completed 03 handoff for ", nodes$key[index])
      key <- object_md5(list(report = key, handoff = unname(tools::md5sum(handoff))))
    }
    old <- if (file.exists(receipt)) tryCatch(readRDS(receipt), error = function(e) NULL)
    if (!is.null(old) && identical(key, old$key) && length(old$files)) {
      paths <- file.path(project_root, old$files)
      if (all(file.exists(paths)) && identical(unname(tools::md5sum(paths)), old$md5)) {
        nodes$status[index] <<- "completed"
        nodes$started[index] <<- nodes$finished[index] <<- as.character(Sys.time())
        nodes$html[index] <<- old$html
        cat("Reused stage ", nodes$key[index], "\n", sep = "")
        return(NULL)
      }
    }
    list(index = index, key = key, receipt = receipt,
      stage = stage, definition = nodes$definition[index], exposure = nodes$exposure[index],
      report = stage_files[[stage]], code_dir = code_dir,
      renderer = file.path(project_root, "bootstrap", "render_stage.R"),
      rscript = file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"),
      log = file.path(project_root, nodes$log[index]))
  }
  start_job <- function(job, slots) {
    index <- job$index
    nodes$status[index] <<- "running"
    nodes$started[index] <<- as.character(Sys.time())
    nodes$worker_slots[index] <<- slots
    write_progress()
    cat(sprintf("[%d/%d] %s | %d calculation slots | %s\n", index, nrow(nodes),
      nodes$key[index], slots, Sys.time()), "Detailed stage log: ", job$log, "\n", sep = "")
  }
  finish_job <- function(job, result) {
    index <- job$index
    stage <- job$stage
    current <- stage_config(index)
    outcome <- tryCatch({
      if (!isTRUE(result$ok)) stop(result$error, call. = FALSE)
      prefix <- switch(stage, "02" = "^table1_", "03" = "^content1_",
        "04" = "^content2_(?!binary_)", "04B" = "^content2_binary_")
      folders <- c(file.path(current$paths$results_dir, c("tables", "figures")),
        file.path(current$paths$cache_dir, "models"))
      candidates <- unlist(lapply(folders, list.files, full.names = TRUE, recursive = TRUE), use.names = FALSE)
      owned <- candidates[grepl(prefix, basename(candidates), perl = TRUE) &
        !grepl("/scratch/", candidates, fixed = TRUE) & !grepl("[.](partial|done)[.]rds$", candidates)]
      owned <- owned[!grepl("exams_from_2016|exclude_before_2016|confirmed_egfr_only", basename(owned))]
      if (stage %in% c("04", "04B")) owned <- owned[
        !grepl("urine_package_missing_relaxed_baseline|assay_period_2021_2022", basename(owned))]
      artifacts <- unique(c(result$html, owned, if (stage == "03") unname(content1_handoff_paths(current))))
      html <- relative_to_project(result$html)
      save_rds_atomic(list(key = job$key, html = html, files = relative_to_project(artifacts),
        md5 = unname(tools::md5sum(artifacts))), job$receipt)
      html
    }, error = identity)
    nodes$finished[index] <<- as.character(Sys.time())
    if (inherits(outcome, "error")) {
      nodes$error[index] <<- conditionMessage(outcome)
      nodes$status[index] <<- if (grepl("joint numerical acceptance gate|Content-2 model selection failed",
        nodes$error[index])) "not_estimable" else "failed"
    } else {
      nodes$status[index] <<- "completed"
      nodes$html[index] <<- outcome
    }
    write_progress()
  }
  # Start 03 with the full budget. Its two dependent reports then share the
  # budget; an independent baseline can use the next available slot.
  groups <- split(seq_len(nrow(nodes)), interaction(nodes$definition, nodes$exposure, drop = TRUE))
  for (ids in groups) {
    by_stage <- setNames(ids, nodes$stage[ids])
    if (all(c("03") %in% names(by_stage)) && any(c("04", "04B") %in% names(by_stage))) {
      marker <- primary_marker(stage_config(by_stage[["03"]]))
      unlink(marker)
      first <- Filter(Negate(is.null), lapply(unname(by_stage[intersect(c("03", "02"), names(by_stage))]), prepare_job))
      write_progress()
      later_stages <- intersect(c("04", "04B"), names(by_stage))
      run_shared_reports(first, function() Filter(Negate(is.null), lapply(unname(by_stage[later_stages]), prepare_job)),
        later_stages, marker, workers, start_job, finish_job)
      write_progress()
      next
    }
    for (wave in list("03", c("04", "04B", "02"))) {
      ordered <- unname(by_stage[intersect(wave, names(by_stage))])
      jobs <- Filter(Negate(is.null), lapply(ordered, prepare_job))
      write_progress()
      run_ready_reports(jobs, workers, start_job, finish_job)
    }
  }

  diagnostics <- list()
  for(i in which(nodes$status=="completed")) {
    Sys.setenv(TONGREN_GLYCEMIA_STATE=nodes$definition[i],KAILUAN_EXPOSURE=nodes$exposure[i])
    cfg <- load_analysis_config(code_dir)
    files <- switch(nodes$stage[i],"03"="content1_sensitivity_model_status.csv",
      "04"=c("content2_sensitivity_model_status.csv","content2_subgroup_status.csv"),
      "04B"=c("content2_binary_sensitivity_model_status.csv","content2_binary_subgroup_status.csv"),character())
    for(f in files) {
      part <- fread(file.path(cfg$paths$results_dir,"tables",f))
      stopifnot("execution_status" %in% names(part))
      part[, stage := nodes$key[i]]
      diagnostics[[length(diagnostics)+1L]] <- part
    }
  }
  if(!length(diagnostics)) save_csv_utf8(data.table(stage=character(),execution_status=character()),file.path(cfg$paths$reports_dir,"model_status.csv"))
  if(length(diagnostics)) {
    tab <- rbindlist(diagnostics,fill=TRUE)
    save_csv_utf8(tab,file.path(cfg$paths$reports_dir,"model_status.csv"))
    cat("Model status counts:\n");print(tab[,.N,by=execution_status])
  }
  if(any(nodes$status!="completed")) stop("Unfinished stages: ",paste(nodes$key[nodes$status!="completed"],collapse=", "),". See ",file.path(cfg$paths$work_root,"RUN_STATUS.csv"),".")
  cat("REPORT STAGES COMPLETE. See RUN_STATUS.csv and model_status.csv.\n")
  # BEGIN FULL TRANSITION EXPORT
  export_runner <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  export_script <- file.path(code_dir, "export_all_transitions.R")
  for (ids in groups) {
    export_stages <- intersect(c("04", "04B"), nodes$stage[ids])
    if (!length(export_stages)) next
    current <- stage_config(ids[[1L]])
    full_table <- file.path(current$paths$results_dir, "tables", "full_transition_results.csv")
    export_args <- c("--vanilla", shQuote(export_script), shQuote(project_root), as.character(min(workers, 4L)),
                     shQuote(current$analysis_scenario_key), shQuote(full_table), paste(export_stages, collapse = ","))
    cat("Exporting full transition results for ", current$analysis_scenario_key, "\n", sep = "")
    export_status <- system2(export_runner, export_args)
    if (!identical(as.integer(export_status), 0L))
      stop("Full transition export is incomplete for ", current$analysis_scenario_key,
           ". Completed report caches are available.")
  }
  # END FULL TRANSITION EXPORT
}
tryCatch(main(), error = function(error) {
  if (!isTRUE(run_context$stages_started)) {
    tryCatch(write_early_progress("failed", conditionMessage(error)), error = function(page_error) {
      cat("Could not write PROGRESS.html: ", conditionMessage(page_error), "\n", file = stderr())
    })
  }
  cat("\nERROR: ", conditionMessage(error), "\n", sep = "", file = stderr())
  quit(save = "no", status = 1L)
})
