# Sourced by the single locked controller. Reports contain aggregate counts.
site_disk_and_restart <- function(root,log_dir) {
  dirs <- c(file.path(dirname(root),"result_v2"), file.path(root,c("process_v2/shared","process_v2/derived","process_v2/results","vwork_v2","vresult_v2")))
  for(dir in dirs){
    dir.create(dir,recursive=TRUE,showWarnings=FALSE)
    f <- tempfile("site-io-",tmpdir=dir,fileext=".rds")
    save_rds_atomic(1L,f); save_rds_atomic(2L,f)
    stopifnot(identical(readRDS(f),2L)); unlink(f)
  }
  trial <- tempfile("restart-",tmpdir=log_dir)
  if(!dir.create(trial)) stop("Cannot create recovery test folder")
  exe <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  child <- function(phase) system2(exe,c("--vanilla",shQuote(file.path(root,"bootstrap","check_restart.R")),
                                shQuote(root),shQuote(trial),phase))
  if(child("interrupt")!=23L) stop("Checkpoint child did not reach the intentional stop. See runner log.")
  if(child("resume")!=0L) stop("Fresh R process failed the checkpoint resume check.")
  unlink(trial,recursive=TRUE)
}
site_prepare_sample <- function(full_path,code_dir){
  cfg <- load_analysis_config(code_dir)
  dest <- cfg$paths$tongren_long_clean_rds
  if(identical(normalizePath(full_path,winslash="/"),normalizePath(dest,winslash="/",mustWork=FALSE))) stop("Rehearsal needs its own data directory")
  d <- data.table::as.data.table(readRDS(full_path))
  ids <- sort(unique(d$patientid)); set.seed(20261120L)
  selected <- if(length(ids)>3000L) sample(ids,3000L) else ids
  sample_data <- d[patientid %in% selected]
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  save_rds_atomic(sample_data,dest,compress=FALSE)
  cat("Rehearsal: complete histories for",length(selected),"persons,",nrow(sample_data),"visits; B=3 per analysis.\n")
}
