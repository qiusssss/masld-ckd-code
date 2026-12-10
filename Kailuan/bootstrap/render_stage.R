# Internal child process called by run_analysis.R; not a second user entry point.
a <- commandArgs(trailingOnly = TRUE)
if (!length(a) %in% c(6L, 8L)) stop("Invalid stage renderer arguments.")
code_dir <- a[1]; input <- a[2]; stage <- a[3]; definition <- a[4]
log_file <- a[5]; result_file <- a[6]
project_root <- dirname(code_dir)
stopifnot(stage %in% c("02", "03", "04", "04B"))
if (length(a) == 8L) {
  budget <- as.integer(a[7L])
  stopifnot(length(budget) == 1L, !is.na(budget), budget %in% 1:8)
  Sys.setenv(TONGREN_NCORES = as.character(budget), KAILUAN_EXPOSURE = a[8L])
  options(mc.cores = budget, kailuan.workers = budget)
}
Sys.setenv(KAILUAN_STAGE = stage, KAILUAN_REPORT_STAGE = stage)
run_stage <- function() {
  setwd(code_dir)
  # Kept outside the parent's lock: survives the controller dying while this
  # stage is still writing a cache, and is removed only by this child on exit.
  active_marker <- file.path(project_root, "process_cx8", paste0(".active_stage_", stage, ".txt"))
  Sys.setenv(KL_STAGE_MARKER = active_marker)
  stage_token <- basename(result_file)
  Sys.setenv(KL_STAGE_TOKEN = stage_token)
  on.exit(unlink(active_marker, force = TRUE), add = TRUE)
  writeLines(c(paste0("pid=", Sys.getpid()),
    paste0("host=", Sys.getenv("COMPUTERNAME", Sys.info()[["nodename"]])),
    paste0("stage=", stage), paste0("token=", stage_token)), active_marker)
  options(encoding = "UTF-8")
  Sys.setenv(TONGREN_GLYCEMIA_STATE = definition)
  if (.Platform$OS.type == "windows") {
    .libPaths(c(file.path(project_root, "library_R453"), .Library))
  }
  source(file.path(code_dir, "functions.R"), local = .GlobalEnv, encoding = "UTF-8")
  data.table::setDTthreads(1L)
  connection <- file(log_file, open = "wt", encoding = "UTF-8")
  sink(connection, split = TRUE); sink(connection, type = "message")
  on.exit({ sink(type = "message"); sink(); close(connection) }, add = TRUE)
  config <- load_analysis_config(code_dir)
  target <- tongren_report_target(config, stage)
  dir.create(target$output_dir, recursive = TRUE, showWarnings = FALSE)
  # Replace the fixed report only after the new render succeeds.
  render_dir <- file.path(config$paths$work_root, "render", stage)
  if (dir.exists(render_dir)) unlink(render_dir, recursive=TRUE)
  dir.create(render_dir,recursive=TRUE,showWarnings=FALSE)
  on.exit(unlink(render_dir,recursive=TRUE),add=TRUE)
  cat("Started: ", as.character(Sys.time()), " | stage ", stage, " | ", definition, "\n", sep = "")
  # rmarkdown derives its figure/support directory from output_file. Keep the
  # render name short even when the final archived report has a dated name.
  # self_contained=TRUE embeds those resources before the final rename.
  pending_name <- paste0("stage-", stage, ".pending.html")
  rendered <- rmarkdown::render(input = file.path(code_dir, input),
    output_dir = render_dir, output_file = pending_name, knit_root_dir = code_dir,
    envir = new.env(parent = globalenv()), clean = TRUE, quiet = FALSE, encoding = "UTF-8",
    output_options = list(mathjax = NULL, pandoc_args = "--mathml", self_contained = TRUE))
  if (length(rendered) != 1L || !file.exists(rendered) || file.info(rendered)$size <= 0L) {
    stop("Stage ", stage, " did not produce a non-empty HTML file.")
  }
  if (basename(config$paths$reports_dir)=="vresult_cx8") {
    html <- readLines(rendered,warn=FALSE,encoding="UTF-8")
    where <- grep("<body[^>]*>",html)
    if(length(where)!=1L) stop("Cannot mark rehearsal HTML unambiguously.")
    html[where] <- sub("(<body[^>]*>)","\\1<div style='background:#fff1ca;padding:14px;text-align:center;font-weight:bold'>现场演练报告 · 阶段01使用全量输入，其余阶段最多3000人，Bootstrap 3次 · 研究结果以正式报告为准</div>",html[where])
    writeLines(enc2utf8(html),rendered,useBytes=TRUE)
  }
  output_path <- file.path(target$output_dir, target$output_file)
  commit_output_file(rendered,output_path)
  list(ok = TRUE, html = normalizePath(output_path, winslash = "/", mustWork = TRUE))
}
result <- tryCatch(run_stage(), error = function(error) list(ok = FALSE, error = conditionMessage(error)))
saveRDS(result, result_file)
if (!isTRUE(result$ok)) {
  cat("ERROR: ", result$error, "\n", file = stderr(), sep = "")
  cat("\nERROR: ", result$error, "\n", file = log_file, append = TRUE, sep = "")
  quit(save = "no", status = 1L)
}
