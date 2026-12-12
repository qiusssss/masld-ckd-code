# Deterministic regression cases; run with Rscript tests/test_bootstrap_optimizer.R.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE)
setwd(file.path(dirname(normalizePath(script)), "..", "code"))
library(data.table)
root <- tempfile()
dir.create(root)
Sys.setenv(KL_STAGE_MARKER=file.path(root,"owner"),KL_STAGE_TOKEN="test")
writeLines(c(paste0("pid=",Sys.getpid()),"token=test"),Sys.getenv("KL_STAGE_MARKER"))
Sys.setenv(TONGREN_WORK_ROOT=root, TONGREN_RESULT_ROOT=root,TONGREN_NCORES="2")
source("functions.R")
config <- load_analysis_config()
ensure_result_dirs(config)
RUN_SCRATCH_PATH <- file.path(root,"scratch")
death <- config$definitions$supports_death
q <- make_qmatrix(death,death)
q[q>0] <- if (death) c(.15,.23,.035,.12,.06,.08,.12,.035,.05,.065) else c(.22,.22,.16,.09,.11,.16)
set.seed(72)
generator <- q
diag(generator) <- -rowSums(q)
pm <- lapply(c(0.8,1,1.5), function(t) expm::expm(generator*t))
panel <- rbindlist(lapply(seq_len(450),function(id) {
  v <- integer(11); t <- numeric(11); v[1] <- sample(1:3,1)
  for (i in 2:11) {
    gap <- sample.int(3,1)
    t[i] <- t[i-1] + c(.8,1,1.5)[gap]
    v[i] <- sample.int(nrow(q),1,prob=pm[[gap]][v[i-1],])
    if (v[i]>=4) break
  }
  data.table(patientid=id,time_years=t[1:i],state=v[1:i],obstype=ifelse(v[1:i]==5,3L,1L),age=sample(-2:2,1))
}))
panel[seq_len(.N) %% 29L == 0L & time_years > 0 & state<4, state:=90L+state]
run03 <- function() fit_content1_multistart(panel,q,config,"Time-homogeneous Markov")
r <- run03()
print(r$diagnostics)
stopifnot(all(run03()$diagnostics$reused_candidate),is.null(r$fit$pci),sum(r$diagnostics$selected)==1L)
path <- file.path(root,"b.rds")
boot <- function() content1_probability_bootstrap(r$fit,c(0,5),2,2,193,path,"smoke")
b <- boot()
stopifnot(all(b$audit$success), identical(b,boot()),
          all(c("optimizer_code","msm_found_se","msm_warnings") %in% names(b$audit)),
          all(!is.na(b$audit$optimizer_code)))
ck <- file.path(root,"c2")
res2 <- fit_stage_model_multistart_shared(panel,q,"age",config,candidate_cache_prefix=ck,fingerprint="test")
print(res2$diagnostics)
stopifnot(inherits(res2$fit,"msm"),is.null(res2$fit$pci))
b2 <- tongren_boot_replicates(res2$fit,function(m) as.numeric(logLik(m)),2L,2L,77,checkpoint_path=file.path(root,"bc2.rds"),fingerprint="c2")
stopifnot(length(b2)==2L)

# An optimizer warning is recorded without initiating another fit.
calls <- 0L
example <- suppressWarnings(run_nlm_fit(function(limit) {
  calls <<- calls + 1L
  warning("simulated warning")
  m <- res2$fit
  m$opt$code <- 5L
  m$foundse <- FALSE
  m$covmat <- NULL
  m
}))
status <- msm_numerical_diagnostics(example)
stopifnot(calls == 1L, status$optimizer_code == 5L, !status$msm_found_se,
          status$msm_warnings == "simulated warning")
h <- single_model_hazards(list(example))
stopifnot(all(is.finite(h$HR)), all(is.na(h$L)), all(is.na(h$U)))
# Developer regression on synthetic data only, outside model fitting.
for (m in list(r$fit, res2$fit)) {
  pars <- m$paramdata$inits
  a <- c(list(pars), field_msm_args(m))
  g <- as.numeric(do.call(fast_score, a))
  native <- as.numeric(do.call(field_msm_score, a))
  cat("Max score difference on synthetic panel", max(abs(g - native)), "\n")
  stopifnot(isTRUE(fast_score_cache$plan$ok), isTRUE(all.equal(g, native)))
}
cat("SMOKE PASSED\n")
