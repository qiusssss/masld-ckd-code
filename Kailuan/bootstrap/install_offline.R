#!/usr/bin/env Rscript
# Only uses bundled Windows ZIP files. Never downloads or compiles packages.
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
root <- dirname(dirname(normalizePath(script, winslash = "/", mustWork = TRUE)))
# msm 1.8.2 returns wrong analytic gradients when Q has repeated eigenvalues (two absorbing
# states) and observation gaps are long (msm issue #136, fixed in msm 1.9). Compare the analytic
# score with central differences of the likelihood on a small simulated panel (seconds).
check_msm_derivatives <- function() {
  set.seed(20261130)
  n <- 600L
  gap <- rep(c(1, 5, 12, 20, 30), length.out = n)
  stay <- exp(-0.4 * gap)
  to <- vapply(seq_len(n), function(i) sample(1:3, 1L,
    prob = c(stay[i], 0.375 * (1 - stay[i]), 0.625 * (1 - stay[i]))), integer(1))
  d <- data.frame(id = rep(seq_len(n), each = 2L), time = c(rbind(0, gap)),
                  state = c(rbind(1L, to)))
  q <- rbind(c(0, 0.15, 0.25), c(0, 0, 0), c(0, 0, 0))
  m <- suppressWarnings(msm::msm(state ~ time, subject = id, data = d, qmatrix = q,
                                 hessian = FALSE, control = list(maxit = 0)))
  p <- m$paramdata
  x <- p$inits
  args <- list(msmdata = m$data, qmodel = m$qmodel, qcmodel = m$qcmodel,
               cmodel = m$cmodel, hmodel = m$hmodel, paramdata = p)
  lik <- function(par) as.numeric(do.call(getFromNamespace("lik.msm", "msm"), c(list(par), args)))
  analytic <- as.numeric(do.call(getFromNamespace("grad.msm", "msm"), c(list(x), args)))
  h <- 1e-6
  numeric <- vapply(seq_along(x), function(k) {
    e <- replace(0 * x, k, h); (lik(x + e) - lik(x - e)) / (2 * h) }, numeric(1))
  error <- max(abs(analytic - numeric))
  if (!is.finite(error) || error > 1e-3 * max(1, abs(numeric)))
    stop(sprintf("msm analytic derivatives fail the long-gap check (max error %.3g). Install msm >= 1.9.", error))
  cat(sprintf("MSM DERIVATIVE CHECK PASSED: max |analytic - numerical| = %.2e (gaps up to 30 years).\n", error))
  invisible(error)
}

main <- function() {
  verify_only <- identical(args, "--verify-only")
  if (length(args) && !verify_only) stop("Unknown offline installer argument.")
  if (!verify_only) {
    if (.Platform$OS.type != "windows" || !grepl("x86_64", R.version$arch)) stop("This library is for 64-bit Windows R only.")
    if (getRversion() != "4.5.3") stop("Use the bundled R 4.5.3 by starting START_ANALYSIS.cmd.")
    setup_marker <- file.path(root, "process_cx8", ".active_setup.txt")
    dir.create(dirname(setup_marker), recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(setup_marker, force = TRUE), add = TRUE)
    writeLines(c(paste0("pid=", Sys.getpid()),
      paste0("host=", Sys.getenv("COMPUTERNAME", Sys.info()[["nodename"]]))), setup_marker)
  }
  package_dir <- file.path(root, "offline_packages")
  manifest <- read.csv(file.path(package_dir, "manifest.csv"), stringsAsFactors = FALSE)
  required <- c("Package", "Version", "File", "SHA256", "MD5", "Bytes")
  if (!all(required %in% names(manifest)) || anyDuplicated(manifest$Package)) stop("Invalid package manifest.")
  paths <- file.path(package_dir, manifest$File)
  if (!all(file.exists(paths))) stop("Missing packages: ", paste(manifest$File[!file.exists(paths)], collapse = ", "))
  hashes <- unname(tools::md5sum(paths))
  if (anyNA(hashes) || !identical(hashes, manifest$MD5)) stop("Package checksum mismatch. Recopy the complete bundle.")
  if (any(file.info(paths)$size != manifest$Bytes)) stop("Package size mismatch.")
  if (verify_only) {
    cat("OFFLINE ARCHIVE CHECK PASSED: ", nrow(manifest), " Windows ZIP files, matching sizes and MD5.\n", sep = "")
    return(invisible(NULL))
  }
  lib <- file.path(root, "library_R453")
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .Library))
  probe <- file.path(lib, ".write_test")
  if (!file.create(probe)) stop("Library is not writable: ", lib)
  unlink(probe)
  # An interrupted binary extraction can leave a lock. The launcher mutex
  # guarantees only one bundle installer runs at a time.
  locks <- list.files(lib, pattern = "^00LOCK", full.names = TRUE)
  if (length(locks)) unlink(locks, recursive = TRUE, force = TRUE)
  installed <- installed.packages(lib.loc = lib, noCache = TRUE)
  matched <- manifest$Package %in% rownames(installed)
  matched[matched] <- installed[manifest$Package[matched], "Version"] == manifest$Version[matched]
  # Version strings alone cannot detect power-loss damage after DESCRIPTION
  # was extracted. Validate installed binary contents before loading any DLL.
  for (index in which(matched)) {
    intact <- tryCatch(tools::checkMD5sums(dir = file.path(lib, manifest$Package[index])),
                       error = function(e) FALSE)
    if (!isTRUE(intact)) {
      cat("Repairing incomplete/corrupt installed package: ", manifest$Package[index], "\n", sep = "")
      matched[index] <- FALSE
    }
  }
  wanted <- which(!matched)
  if (length(wanted)) {
    cat("Installing ", length(wanted), " fixed-version Windows binary packages from local ZIP files...\n", sep = "")
    # Binary extraction has no compilation and does not require installation order.
    install.packages(paths[wanted], lib = lib, repos = NULL, type = "win.binary", quiet = FALSE)
  } else cat("All pinned package versions are already installed.\n")
  installed <- installed.packages(lib.loc = lib, noCache = TRUE)
  missing <- setdiff(manifest$Package, rownames(installed))
  if (length(missing)) stop("Offline installation incomplete: ", paste(missing, collapse = ", "))
  wrong <- manifest$Package[installed[manifest$Package, "Version"] != manifest$Version]
  if (length(wrong)) stop("Package version mismatch: ", paste(wrong, collapse = ", "))
  direct <- readLines(file.path(package_dir, "direct_packages.txt"), warn = FALSE)
  failed <- direct[!vapply(direct, requireNamespace, logical(1), quietly = TRUE)]
  if (length(failed)) stop("Packages fail to load: ", paste(failed, collapse = ", "))
  if (!rmarkdown::pandoc_available()) stop("Bundled Pandoc is unavailable.")
  expected_msm <- manifest$Version[manifest$Package == "msm"]
  if (as.character(packageVersion("msm")) != expected_msm || packageVersion("msm") < "1.9")
    stop("Unexpected msm version: need msm >= 1.9 as registered in offline_packages/manifest.csv.")
  check_msm_derivatives()
  # Exercise compiled CSV I/O and HTML generation before lengthy model fitting.
  trial <- tempfile("kailuan-offline-check-")
  dir.create(trial); on.exit(unlink(trial, recursive = TRUE), add = TRUE)
  csv <- file.path(trial, "roundtrip.csv")
  data.table::fwrite(data.frame(pid=c("001","02"), value=c(5.2,6.1)), csv)
  imported <- data.table::fread(csv, colClasses=c(pid="character"))
  stopifnot(identical(imported$pid,c("001","02")), identical(imported$value,c(5.2,6.1)))
  rmd <- file.path(trial, "check.Rmd")
  writeLines(c("---", "title: Offline environment check", "output: html_document", "---", "", "```{r}", "stopifnot(requireNamespace('msm')); plot(1:3)", "```"), rmd)
  rendered <- rmarkdown::render(rmd, quiet = TRUE, envir = new.env(parent = globalenv()),
    output_options = list(mathjax = NULL, pandoc_args = "--mathml", self_contained = TRUE))
  if (!file.exists(rendered) || file.info(rendered)$size == 0L) stop("Offline HTML smoke check failed.")
  cat("OFFLINE ENVIRONMENT PASSED: 64-bit R 4.5.3; all pinned packages; msm ", expected_msm,
      " with long-gap analytic derivative check; data.table CSV I/O; Pandoc HTML.\n", sep = "")
  log_dir <- file.path(root, "process_cx8", "run_logs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(data.frame(Package = manifest$Package, Version = installed[manifest$Package, "Version"]),
            file.path(log_dir, "installed_package_versions.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(log_dir, "offline_environment_session.txt"))
}
tryCatch(main(), error = function(e) {
  cat("ERROR: ", conditionMessage(e), "\n", file = stderr(), sep = "")
  quit(save = "no", status = 1L)
})
