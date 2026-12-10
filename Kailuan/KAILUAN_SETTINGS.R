# 开滦离线分析开关。保存后双击 START_ANALYSIS.cmd。
DATA_FILE <- "C:/path/to/06_visits_analysis.csv"
# 超声 SLD 为主暴露。严格 MASLD 只在 04 和 04B 各拟合一项敏感性模型。
RUN_IFG_56_SENSITIVITY <- TRUE
RUN_CONTENT1 <- TRUE
RUN_DYNAMIC <- TRUE
RUN_BINARY <- TRUE
RUN_BASELINE <- TRUE
CKD_ENDPOINT <- "single_renal_abnormality"
SPLIT_YEAR <- 8
RISK_YEARS <- c(5, 10)
WORKERS <- 6L    # most models computed at the same time over all reports; 4 to 6
USE_NUMERICAL_GRADIENT <- FALSE
# 2026-12-01
FOLLOWUP_END <- "2023-12-31"
DEATH_GRACE_YEARS <- 2
SPLIT_CANDIDATES <- c(4, 6, 8, 10, 12)
SPLIT_MIN_EVENTS <- 10L
# FALSE: compare six time models, then q13 under the chosen one (8 years included), then run everything.
# TRUE: skip both comparisons and use the two values below. q13 is then NOT audited.
USE_FILLED_CHOICE <- FALSE
FILLED_TIME_MODEL <- 8        # a number of years, or "homogeneous"
FILLED_Q13 <- TRUE            # TRUE: q13 estimated everywhere; FALSE: zero everywhere
