# Private child. Exercise a real model refit and the production checkpoint code.
args <- commandArgs(TRUE)
root <- args[1]; trial <- args[2]; phase <- args[3]
if(.Platform$OS.type=="windows") .libPaths(c(file.path(root,"library_R453"),.Library))
suppressPackageStartupMessages(library(msm))
source(file.path(root,"code","functions.R"),encoding="UTF-8")
model_path <- file.path(trial,"test_model.rds")
checkpoint <- file.path(trial,"test_batches.rds")
if(phase=="interrupt"){
  # A simple known model separates executable/IO failure from cohort sparsity.
  s <- msm::cav
  s$endpoint <- 1L+(s$state==4L)
  fit <- msm::msm(endpoint~years, subject=PTNUM, data=s,
                  qmatrix=matrix(c(0,.1,0,0),2,2,byrow=TRUE), deathexact=2, opt.method="nlm")
  save_rds_atomic(fit,model_path)
  normal_save <- save_rds_atomic
  save_rds_atomic <- function(object,file,...) {
    normal_save(object,file,...)
    if(identical(file,checkpoint)) quit("no",status=23L)
  }
} else {
  fit <- read_model_cache(model_path)
  first <- readRDS(checkpoint)
  stopifnot(inherits(fit,"msm"),isTRUE(first$results[[1]]$success),
            is.null(first$results[[2]]),is.null(first$results[[3]]))
}
stat <- function(m) as.numeric(msm::pmatrix.msm(m,t=5,ci="none")[1,2])
draws <- tongren_boot_replicates(fit,stat,3L,1L,703L,
  checkpoint_path=checkpoint,fingerprint="site-io-refit-v1",batch_size=1L)
stopifnot(phase=="resume",length(draws)==3L,identical(first$results[[1]],readRDS(checkpoint)$results[[1]]),
          all(unlist(draws)>0 & unlist(draws)<1))
# Warm replay must perform zero worker calls.
warm_calls <- 0L
warm <- tongren_boot_replicates(fit,function(m){warm_calls <<- warm_calls+1L; stat(m)},3L,1L,703L,
  checkpoint_path=checkpoint,fingerprint="site-io-refit-v1",batch_size=1L)
stopifnot(warm_calls==0L,identical(warm,draws))
# An incompatible scientific key must never silently reuse those draws.
fresh_calls <- 0L
fresh <- tongren_boot_replicates(fit,function(m){fresh_calls <<- fresh_calls+1L; stat(m)},3L,1L,703L,
  checkpoint_path=checkpoint,fingerprint="changed-test-key",batch_size=1L)
stopifnot(fresh_calls==3L,isTRUE(all.equal(unlist(fresh),unlist(draws))))
cat("CROSS-PROCESS RESTART PASSED\n")
