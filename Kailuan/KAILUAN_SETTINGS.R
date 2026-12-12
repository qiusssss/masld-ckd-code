# 开滦离线分析开关。保存后双击 START_ANALYSIS.cmd。
DATA_FILE <- "C:/path/to/06_visits_analysis.csv"
# 超声 SLD 为主暴露。严格 MASLD 只在 04 和 04B 各拟合一项敏感性模型。
RUN_IFG_56_SENSITIVITY <- TRUE
RUN_CONTENT1 <- TRUE
RUN_DYNAMIC <- TRUE
RUN_BINARY <- TRUE
RUN_BASELINE <- TRUE
CKD_ENDPOINT <- "single_renal_abnormality"
RISK_YEARS <- c(5, 10)
WORKERS <- 6L    # most models computed at the same time over all reports; 4 to 6
USE_NUMERICAL_GRADIENT <- FALSE
# 2026-12-01
FOLLOWUP_END <- "2023-12-31"
DEATH_GRACE_YEARS <- 2

# NULL 会在 03 的齐性模型下比较 q13 自由估计和固定为零。TRUE / FALSE 可直接指定。
Q13_OVERRIDE <- NULL
# 只有主结构开放 q13 时可另行指定探索模型。保留常规 5.6 分析及其独立图表。
# 例如 c("ifg56_q13_shared", "ifg56_q13_zero")
IFG56_EXPLORATORY <- character()
