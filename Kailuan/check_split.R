# 在独立 R 窗口运行。本脚本只读 03 面板，在控制台显示 7、8、10 年的随访支持。
check_split <- function(path) {
  p <- as.data.frame(readRDS(path))
  stopifnot(all(c("patientid", "time_years", "state", "exam_date") %in% names(p)), nrow(p) > 0)
  p <- p[order(p$patientid, p$time_years), c("patientid", "time_years", "state", "exam_date")]
  last <- p$time_years[!duplicated(p$patientid, fromLast = TRUE)]
  stopifnot(all(is.finite(last)), all(last >= 0))
  exams <- p$exam_date[p$state != 5L]
  cat("分析面板的非死亡访视日期范围", format(min(exams)), "至", format(max(exams)), "\n")
  cat("总人数", length(last), "；个人随访年数 P25 / P50 / P75 / 最大值\n")
  print(round(quantile(last, c(.25, .5, .75, 1)), 2))
  known <- p[p$state %in% 1:3, ]
  known <- known[!duplicated(known$patientid, fromLast = TRUE), ]
  ckd <- p[p$state == 4L, ]
  ckd <- ckd[!duplicated(ckd$patientid), ]
  left <- known$time_years[match(ckd$patientid, known$patientid)]
  stopifnot(all(is.finite(left)), all(left < ckd$time_years))
  death <- p$time_years[p$state == 5L]
  cat("03 面板 CKD 首次观察人数", nrow(ckd), "死亡人数", length(death), "\n")
  counts <- lapply(c(7, 8, 10), function(t) {
    after <- p$time_years > t & p$state != 5L
    data.frame(切点年 = t, 切点后仍有随访人数 = sum(last > t),
      切点前人年 = round(sum(pmin(last, t))), 切点后人年 = round(sum(pmax(last - t, 0))),
      切点后有非死亡访视人数 = length(unique(p$patientid[after])),
      切点后首次观察CKD = sum(ckd$time_years > t),
      其中发生区间跨切点 = sum(left < t & ckd$time_years > t), 切点后死亡 = sum(death > t))
  })
  print(do.call(rbind, counts), row.names = FALSE)
  invisible(NULL)
}

project_dir <- local({
  # source() and Rscript can start from a different drive or working directory.
  sourced <- vapply(sys.frames(), function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L) path else ""
  }, character(1))
  args <- grep("^--file=", commandArgs(), value = TRUE)
  paths <- c(rev(sourced), gsub("~+~", " ", sub("^--file=", "", args), fixed = TRUE))
  paths <- paths[basename(paths) == "check_split.R"]
  if (!length(paths)) stop('请用 source("脚本的实际完整路径/check_split.R", encoding = "UTF-8") 运行整个文件。')
  path <- paths[[1L]]
  if (!file.exists(path)) path <- basename(path)  # source(..., chdir = TRUE)
  dirname(normalizePath(path, winslash = "/", mustWork = TRUE))
})
data_root <- file.path(project_dir, "process_cx8", "data", "sld")
definitions <- c("IFG 5.6" = "ada_single_fpg", "IFG 6.1" = "single_fpg")
panels <- file.path(data_root, definitions, "single_renal_abnormality", "content1.rds")
available <- which(file.exists(panels))
if (!length(available)) stop("请先运行新版 VERIFY_FIRST.cmd 生成 03 面板。")
for (i in available) {
  cat("\n", names(definitions)[i], "\n", sep = "")
  check_split(panels[i])
}
