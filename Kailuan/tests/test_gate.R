# Run: Rscript Kailuan/tests/test_gate.R (requires msm >= 1.9, data.table, numDeriv).
args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grepl("^--file=",args)])
root <- normalizePath(file.path(dirname(script),".."),winslash="/")
suppressPackageStartupMessages(library(msm))
suppressPackageStartupMessages(library(data.table))
for(f in c("functions.R","em_initial.R","matrix_refit.R","fit_gate.R")) {
  expressions <- parse(file.path(root,"code",f),encoding="UTF-8")
  for(e in expressions) if(is.call(e) && identical(e[[1]],quote(`<-`)) && is.symbol(e[[2]]))
    eval(e,globalenv())
}
field_configure_score(FALSE)
Q <- rbind(c(0,.1,0,0),c(0,0,.1,0),c(0,0,0,.1),c(0,0,0,0))
m <- msm(state~months,subject=ptnum,data=msm::psor,qmatrix=Q,center=FALSE,
 opt.method="nlm",stepmax=1,gradtol=1e-8,steptol=1e-8,iterlim=10000)
check <- function(name, value) {stopifnot(isTRUE(value)); cat("PASS:",name,"\n")}
check("analytic model, restart and independent BFGS", gate_single(m,"nlm")$passed_gate)
bad <- m; bad$opt$code <- 4L
check("iteration-limit termination rejected",!gate_local(bad,"nlm")$gate_refine)
bad$opt$code <- 5L
check("step-limit termination rejected",!gate_local(bad,"nlm")$gate_refine)
check("indefinite curvature rejected",inherits(try(gate_geometry(diag(c(1,-1)),c(0,0)),silent=TRUE),"try-error"))
geo <- gate_geometry(diag(c(2,8)),c(.02,.04))
check("correct -2logL scaling",max(abs(geo$se-c(1,.5)))<1e-12 && abs(geo$step_se-.01)<1e-12)
mc <- msm(state~months,subject=ptnum,data=msm::psor,qmatrix=Q,covariates=~hieffusn,
 constraint=list(hieffusn=c(1,1,1)),center=FALSE,opt.method="optim",method="BFGS",
 control=list(maxit=10000,reltol=1e-12))
x <- gate_local(mc,"BFGS")
check("shared coefficients use free parameters",x$gate_H && x$gate_step && x$gate_refine)
fixed <- msm(state~months,subject=ptnum,data=msm::psor,qmatrix=Q,fixedpars=1,
 center=FALSE,opt.method="optim",method="BFGS",control=list(maxit=10000,reltol=1e-12))
check("nonzero fixed value retained",gate_single(fixed,"BFGS")$passed_gate)
old <- m; attr(old,"refit_diagnostics") <- list(gate_H=TRUE,gate_step=TRUE,
 gate_refine=TRUE,gate_cross=TRUE,passed_gate=TRUE)
check("old acceptance version rejected",!msm_fit_passes_gate(old))
cat("ALL TESTS PASSED\n")
