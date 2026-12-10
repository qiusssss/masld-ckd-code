# Reuse finished bootstrap attempts when the requested number B changes. Attempt i always uses
# set.seed(seed + i), so attempts 1..min(old, new) are the same whatever B is.
# An older checkpoint is imported only if its stored key is reproduced exactly with its own B.
boot_extend_checkpoint <- function(fit, path_for, fingerprint_for, B, seed) {
  B <- as.integer(B)
  key <- function(b) object_md5(list(version = gate_version(), bootstrap_gate = gate_bootstrap_version(),
    optimizer = fit$call$opt.method, estimates = fit$estimates,
    gradient_mode = getOption("kailuan.gradient_mode"),
    model_prediction = fingerprint_for(b), B = b, seed = seed))
  target <- path_for(B)
  results <- vector("list", B)
  if (file.exists(target)) {
    saved <- readRDS(target)
    if (identical(saved$fingerprint, key(B)) && length(saved$results) == B) results <- saved$results
  }
  stem <- sub(paste0(B, "_batches[.]rds$"), "", basename(target))
  files <- list.files(dirname(target))
  files <- files[startsWith(files, stem) & grepl("_batches[.]rds", files)]
  older <- suppressWarnings(as.integer(sub("_batches[.]rds.*$", "", substring(files, nchar(stem) + 1L))))
  older <- sort(setdiff(older[!is.na(older) & older >= 2L], B))
  imported <- 0L
  for (b in older) {
    old_key <- key(b)
    old_path <- path_for(b)
    saved <- if (file.exists(old_path)) readRDS(old_path) else NULL
    draws <- if (identical(saved$fingerprint, old_key)) saved$results else NULL
    for (i in seq_len(min(b, B))) {
      if (!is.null(results[[i]])) next
      draw <- if (i <= length(draws)) draws[[i]]
      # Attempts finished by a worker but not yet committed to the batch file.
      finished <- paste0(old_path, ".", old_key, ".", i, ".done.rds")
      if (is.null(draw) && file.exists(finished)) draw <- readRDS(finished)
      if (is.null(draw) || !identical(as.integer(draw$index), i) || !isTRUE(draw$seed == seed + i)) next
      results[i] <- list(draw)
      imported <- imported + 1L
    }
  }
  if (imported > 0L) {
    save_rds_atomic(list(fingerprint = key(B), results = results), target, compress = "gzip")
    cat(sprintf("[bootstrap] reused %d earlier attempts for B=%d\n", imported, B))
  }
  invisible(imported)
}
