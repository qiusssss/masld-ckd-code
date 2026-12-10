# No project packages or user profiles are needed for runtime discovery.
ok <- .Platform$OS.type == "windows" && getRversion() == "4.5.3" &&
  .Machine$sizeof.pointer == 8L && grepl("x86_64", R.version$arch) &&
  all(vapply(c("stats", "graphics", "grDevices", "utils", "tools", "methods"),
             requireNamespace, logical(1), quietly = TRUE))
if (isTRUE(ok)) cat("KAILUAN_COMPATIBLE_R_4.5.3_X64\n")
quit(save = "no", status = if (isTRUE(ok)) 0L else 3L)
