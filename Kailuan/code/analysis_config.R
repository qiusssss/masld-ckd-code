# 已验证的原模型配置模板；下方“开滦迁移覆盖层”集中覆盖队列、输入与资源。
# KAILUAN_SETTINGS.R为合作方唯一配置入口；历史字段名保留以维持函数接口。
RESULT_ROOT <- normalizePath(Sys.getenv(
  "TONGREN_RESULT_ROOT", unset = file.path(dirname(PROJECT_ROOT), "result_cx8")
), winslash = "/", mustWork = FALSE)
WORK_ROOT <- normalizePath(Sys.getenv(
  "TONGREN_WORK_ROOT", unset = file.path(PROJECT_ROOT, "process_cx8")
), winslash = "/", mustWork = FALSE)
CONFIG <- list(
  cohort = "tongren",
  cohort_role = "external_validation",
  seed = 20260902L,
  execution = list(mode = "full", run_sensitivities = TRUE, run_bootstrap = TRUE),
  paths = list(
    output_root = RESULT_ROOT,
    work_root = WORK_ROOT,
    shared_derived_dir = file.path(WORK_ROOT, "derived"),
    shared_results_dir = file.path(WORK_ROOT, "results"),
    derived_dir = file.path(WORK_ROOT, "derived"),
    results_dir = file.path(WORK_ROOT, "results"),
    reports_dir = RESULT_ROOT
  ),
  definitions = list(
    adult_age_min = 18,
    # 6.1 为主分析阈值，5.6 为阈值敏感性。
    fpg_ifg_primary_low = 6.1,
    fpg_t2dm_low = 7.0,
    hsi_cutoff = 36,
    egfr_equation = "CKD_EPI_2021",
    ckd_egfr_cutoff = 60,
    ckd_min_confirmation_days = 90L,
    ckd_onset_assignment = "first_abnormal",
    ckd_require_consecutive_valid_renal_assessments = TRUE,
    ckd_require_complete_confirmation_window = TRUE,
    # 主分析只合并同一自然日的重复记录，避免把不同日期的检测拼成“人工访视”。
    # 旧版 14 日合并仅保留为显式敏感性候选，不再用于主分析。
    episode_merge_days = 0L,
    episode_merge_days_sensitivity = 14L,
    # 尿蛋白原始编码无单位字典时采用保守映射。只有明确的 2+/3+/4+
    # 记为 >=2+；可能代表 1.0 g/L 的数值 token 暂列为不确定，不猜测等级。
    urine_protein_positive_tokens = c(
      "2+", "阳性3.00", "3+", "3", "阳性>=3.00", "4+", "3.0", "≥3.0"
    ),
    urine_protein_negative_tokens = c(
      "阴性", "neg", "+-", "1+", "阳性0.30", "0.3", "Trace", "-", "trace", "+"
    ),
    urine_protein_missing_tokens = c("体检者放弃", "尿少", ""),
    urine_protein_ambiguous_tokens = c("阳性1.00", "1", "1.0"),
    # 既往史中的模糊“血糖高/血糖升高”不再永久编码为 T2DM；妊娠糖尿病
    # 与 1 型糖尿病也不作为 T2DM 代理。明确糖尿病记录仍作为队列特异代理。
    t2dm_history_positive_pattern = "糖尿病",
    t2dm_history_exclusion_pattern = "妊娠糖尿病|1型糖尿病|Ⅰ型糖尿病|I型糖尿病",
    vague_hyperglycemia_pattern = "血糖高|血糖升高|高血糖",
    # HSI/liver status 是暴露：主分析仅用实测人体测量，不插补暴露。
    anthropometry_for_primary_hsi = "observed_only",
    supports_death = FALSE,
    supports_full_liver_status_etiologic_exclusions = FALSE,
    supports_medication = FALSE
  ),
  # -------------------------------------------------------------------------
  # 手动选择主肾结局：只修改 primary_key。01 已保存全部候选结局，切换后
  # 从 03 开始重新运行即可；未被选中的定义自动作为研究内容二敏感性分析。
  # 未被选中的其余定义会在研究内容二中自动作为 CKD 定义敏感性分析。
  #
  # confirmed_protocol（关键敏感性）:
  #   连续两次（间隔>=90天）eGFR<60 或尿蛋白>=2+；最贴近申请书文字。
  # confirmed_strict_urine:
  #   连续两次 eGFR<60 或较严格尿蛋白（约>=3+）；处理“2+”与
  #   “>300 mg/dL”并非严格等价的问题。
  # confirmed_egfr_only:
  #   连续两次 eGFR<60；完全不使用尿蛋白。
  # single_renal_abnormality（主分析；事件数不足时经导师同意采用）:
  #   任一次 eGFR<60 或尿蛋白>=2+。同仁体检通常间隔至少一年，无法直接
  #   观察异常后90天内是否持续；按当前研究口径直接称 CKD，不加“单次肾异常”。
  #
  # 原始表虽有 A109尿微量白蛋白和 A110尿微白肌酐，但仅约9%和12%记录
  # 非缺失，且源文件没有可靠单位元数据；为保护样本量且避免误设阈值，
  # 不把它们纳入可选结局，也不对肾结局进行插补。
  ckd_endpoint = list(
    # reference_primary_key 始终保留正式主分析口径；primary_key 可被独立情景覆盖。
    reference_primary_key = "single_renal_abnormality",
    primary_key = "single_renal_abnormality",
    options = list(
      confirmed_protocol = list(
        label = "Confirmed CKD: two abnormalities >=90 days; eGFR<60 or dipstick>=2+",
        event_column = "ckd_confirmed",
        absorbed_column = "ckd_absorbed",
        observed_column = "ckd_state_observed",
        single_visit_column = "ckd_single_visit",
        requires_two_abnormal_assessments = TRUE
      ),
      confirmed_strict_urine = list(
        label = "Confirmed CKD: two abnormalities >=90 days; eGFR<60 or urine about >=3+",
        event_column = "ckd_confirmed_strict_urine",
        absorbed_column = "ckd_absorbed_strict_urine",
        observed_column = "ckd_state_observed_strict_urine",
        single_visit_column = "ckd_single_visit_strict_urine",
        requires_two_abnormal_assessments = TRUE
      ),
      confirmed_egfr_only = list(
        label = "Confirmed CKD: two eGFR<60 values >=90 days apart",
        event_column = "ckd_confirmed_egfr_only",
        absorbed_column = "ckd_absorbed_egfr_only",
        observed_column = "ckd_state_observed_egfr_only",
        single_visit_column = "ckd_single_visit_egfr_only",
        requires_two_abnormal_assessments = TRUE
      ),
      single_renal_abnormality = list(
        label = "CKD: any observed eGFR<60 or dipstick>=2+",
        event_column = "ckd_single_abnormal",
        absorbed_column = "ckd_absorbed_single_abnormal",
        observed_column = "ckd_state_observed_single_abnormal",
        single_visit_column = "ckd_single_abnormal",
        requires_two_abnormal_assessments = FALSE
      ),
      single_renal_abnormality_broad = list(
        label = paste(
          "Exploratory broad CKD definition including unresolved urine tokens:",
          "any eGFR<60, explicit dipstick>=2+, or 阳性1.00/1/1.0"
        ),
        event_column = "ckd_single_abnormal_broad",
        absorbed_column = "ckd_absorbed_single_abnormal_broad",
        observed_column = "ckd_state_observed_single_abnormal_broad",
        single_visit_column = "ckd_single_abnormal_broad",
        requires_two_abnormal_assessments = FALSE
      )
    ),
    sensitivity_keys = c(
      "confirmed_protocol", "confirmed_egfr_only"
    )
  ),
  # -------------------------------------------------------------------------
  # 6.1 mmol/L 为主分析，5.6 mmol/L 在 03、04 和 04B 中各拟合一次阈值敏感性。
  # 执行范围由 main_keys/sensitivity_keys 与 functions.R 统一控制。
  # 确认型IFG不进入03/04/04B的执行清单。
  # 01 已保存所需原始字段，切换 IFG 阈值时无需重跑 01。
  #
  # ada_single_fpg:
  #   阈值敏感性；任一次 5.6<=FPG<7.0 mmol/L 即为 IFG，q13 固定为 0。
  # single_fpg:
  #   主分析；任一次 6.1<=FPG<7.0 mmol/L 即为 IFG。
  #   该定义下 q13 的 MLE 为数值边界解，故按预设数据支持规则固定 q13=0。
  # confirmed_prediabetes:
  #   测量误差敏感性；ADA 阈值 IFG 须在连续两次可判定的糖代谢访视中出现，
  #   中间 FPG 缺失访视不打断序列。孤立一次 IFG 值归为正常血糖。
  glycemia_state = list(
    # primary_key 只是当前运行选择器，名称为向后兼容而保留；分析角色由
    # main_keys/sensitivity_keys 决定，不以哪个 key 是默认值决定。
    reference_primary_key = "single_fpg",
    primary_key = "single_fpg",
    main_keys = "single_fpg",
    options = list(
      ada_single_fpg = list(
        label = "Sensitivity: ADA single-visit IFG: FPG 5.6-6.9 mmol/L",
        include_q13 = FALSE,
        analytic_role = "Sensitivity analysis",
        single_visit_ifg_low = 5.6,
        q13_reason = paste(
          "q13 fixed at zero for the prespecified single-visit ADA definition;",
          "transition support and numerical diagnostics must be reported"
        )
      ),
      single_fpg = list(
        label = "Primary: China-guideline single-visit IFG: FPG 6.1-6.9 mmol/L",
        include_q13 = FALSE,
        analytic_role = "Primary analysis",
        single_visit_ifg_low = 6.1,
        q13_reason = paste(
          "Direct S1-to-S3 intensity fixed at zero because its MLE is at the",
          "numerical boundary and removal does not change the maximized likelihood"
        )
      ),
      confirmed_prediabetes = list(
        label = paste(
          "Confirmed IFG measurement-error sensitivity definition:",
          "ADA FPG 5.6-6.9 mmol/L at two consecutive evaluable glycemic visits"
        ),
        include_q13 = TRUE,
        requires_confirmation = TRUE,
        parent_main_key = "ada_single_fpg",
        analytic_role = "Confirmed IFG sensitivity at the matched 5.6 mmol/L cutoff",
        single_visit_ifg_low = 5.6,
        q13_reason = "Direct S1-to-S3 intensity retained because this definition has strong data support"
      ),
      confirmed_prediabetes_6_1 = list(
        label = "Confirmed IFG sensitivity: FPG 6.1-6.9 mmol/L at two consecutive evaluable glycemic visits",
        include_q13 = TRUE,
        requires_confirmation = TRUE,
        parent_main_key = "single_fpg",
        analytic_role = "Confirmed IFG sensitivity at the matched 6.1 mmol/L cutoff",
        single_visit_ifg_low = 6.1,
        q13_reason = paste(
          "Use the existing confirmed-IFG transition specification including q13;",
          "report data support and numerical diagnostics separately at 6.1"
        )
      )
    ),
    sensitivity_keys = character()
  ),
  model = list(
    # 任何改变区间删失、phase 映射、预测或调整系统的修订必须升级。
    # 该版本进入所有主要指纹，防止旧 03/03S/04/04B 缓存被复用。
    scientific_cache_version = "2026-09-18_age_sex_no_mi_bmi14_40_v3",
    # 同仁最长随访不足 10 年，主结果只报告 5 年；10 年仅可在单独外推敏感性中运行。
    primary_times_years = 5,
    extrapolation_times_years = 10,
    pci_confirmed = TRUE,
    pci_cutpoints_years = 5,
    standardization_population = "common_first_eligible_interval_per_person",
    standardized_prediction_rule = paste(
      "same target population for S1/S2/S3; set starting state and an explicit",
      "ultrasound-based liver status path; update known age trajectory as age0+t"
    ),
    standardized_liver_status_scenarios = c("stable_no", "incident", "remission", "persistent"),
    # Prediction assumptions only; fitted Q, covariate formulae and gates are unchanged.
    prediction_version = "2026-09-18_single_panel_bootstrap_occupancy_v3",
    liver_status_prediction_rules = c("fixed_reassessment", "observed_first_interval"),
    liver_status_reassessment_years = 1,
    liver_status_reassessment_sensitivity_years = numeric(),
    # 时变年龄与预测保持一致：主分析按年更新，仅季度网格验证近似。
    standardization_age_step_years = 1,
    standardization_age_sensitivity_steps_years = 0.25,
    longitudinal_missing_method = "observed_age_sex_no_imputation",
    # 所有模型使用合作方交付的同一份数据。暴露首次不可判定时截尾。
    rebuild_source_rds = FALSE,
    refit_content1_models = FALSE,
    refit_content2_models = FALSE,
    # 以下标记仅保留为历史元数据兼容；新 runner 不读取，也不写持久缓存。
    render_cache_enabled = FALSE,
    replicate_cache_enabled = TRUE,
    multistart_q_scales = c(0.5, 1, 2), # legacy phase models only
    initialization_methods = "em5",
    # 旧 phase 例程使用 nlm。正式 Markov 候选另含 EM 直接启动的 BFGS。
    optimizer_checks = "nlm",
    loglik_multistart_tolerance = 0.01,
    pearson_timegroups = 5L,
    pearson_intervalgroups = 5L,
    # 直接观察骨架 Pearson 只作描述，不作完整模型总体 GOF。
    # 03的5年概率及状态占有使用30次受试者重抽样、模型重拟合bootstrap。
    content1_probability_bootstrap_repetitions = 30L,
    bootstrap_repetitions = 30L,
    # "auto" 同时考虑物理核心数、系统负载和实际任务数。自动模式默认最多
    # 使用 16 核；TONGREN_NCORES（正整数）是显式人工覆盖，可超过该自动上限。
    sensitivity_parallel_cores = "auto",
    # AST 在 2016 年前的年度漂移最突出。敏感性分析先截断原始访视，再重新
    # 选择每人的基线和构建风险区间，不能在成品面板上简单删行。
    calendar_sensitivity_start_date = "2016-01-01",
    # 2021—2022 指示变量按每次检测日期定义。由于缺少检验平台/批次元数据，
    # 仅作为检测时期敏感性，不进入主调整集。
    assay_period_sensitivity_start_year = 2021L,
    parallel_reserve_cores = 2L,
    parallel_auto_max_cores = 16L,
    allow_ten_year_extrapolation_tongren = FALSE,
    # semi-Markov 采用诊断驱动的逐步顺序：先分别给 S1/S2/S3 增加 phase，
    # 再比较联合 phase，最后才考虑同时加入 5 年随访时间分段。
    semi_markov_phase_candidates = list(1L, 2L, 3L, c(1L, 2L, 3L)),
    semi_markov_add_pci_only_after_unsegmented_pass = TRUE,
    # 基线已处于 S1/S2/S3 者的入组前停留时间未知。等概率 phase
    # 混合作主分析，其余入组分布/地标策略全部作敏感性。
    semi_markov_baseline_strategies = c(
      "prevalent_equal_phase_mixture", "prevalent_early_phase_weighted",
      "prevalent_late_phase_weighted", "study_entry_phase1_reset",
      "baseline_s1_landmark"
    ),
    semi_markov_primary_baseline_strategy = "prevalent_equal_phase_mixture",
    refit_semi_markov_models = FALSE
  ),
  # 研究内容三配置已随 05 脚本存档，不属于当前活动分析。
  baseline = list(
    fisher_simulations = 20000L
  ),
  # 主分析及亚组：年龄、性别逐转移估计，不进行多重插补。
  content2_primary_covariates = c("age", "sex_male"),
  content2_primary_adjustment_set = "age_sex",
  content2_subgroups = list(age_cutoff = 50, bmi_obesity_cutoff = 23,
    sbp_cutoff = 140, dbp_cutoff = 90),
  # 扩展调整集沿用已完成插补的现场导出。
  # 年龄和性别不允许缺失或MI；其他协变量的系数跨转移共享。
  content2_adjustment_sets = list(
    age_sex = c("age", "sex_male"),
    age_sex_sbp = c("age", "sex_male", "sbp"),
    protocol_full = c("age", "sex_male", "bmi", "sbp", "tg", "hdl_c")
  ),
  # 扩展候选集用于敏感性和变量可用性说明。
  content2_covariates = c(
    "age", "sex_male", "bmi", "waist", "sbp", "dbp", "tg", "hdl_c",
    "ldl_c", "alt", "ast", "ggt", "hypertension", "assay_period_late"
  )
)

# 开滦迁移覆盖层：上方原模型参数保留，只改数据/资源/本次明确要求。
# 使用同一CONFIG及历史tongren接口名，避免下游缓存、面板交接接口漂移。
settings_env <- new.env(parent = baseenv())
sys.source(file.path(PROJECT_ROOT, "KAILUAN_SETTINGS.R"), envir = settings_env)
settings <- as.list(settings_env)
if (length(settings$SPLIT_YEAR) != 1L || !is.numeric(settings$SPLIT_YEAR) || !is.finite(settings$SPLIT_YEAR) ||
    settings$SPLIT_YEAR <= 0) stop("SPLIT_YEAR must be one positive number.")
if (!is.numeric(settings$RISK_YEARS) || !length(settings$RISK_YEARS) ||
    any(!is.finite(settings$RISK_YEARS) | settings$RISK_YEARS <= 0)) {
  stop("RISK_YEARS must contain positive years.")
}
if (length(settings$WORKERS) != 1L || !is.finite(settings$WORKERS) ||
    settings$WORKERS < 1 || settings$WORKERS > 8 ||
    settings$WORKERS != as.integer(settings$WORKERS)) {
  stop("WORKERS must be an integer from 1 to 8.")
}
if (!settings$CKD_ENDPOINT %in% names(CONFIG$ckd_endpoint$options)) {
  stop("Unknown CKD_ENDPOINT in KAILUAN_SETTINGS.R.")
}
CONFIG$cohort <- "kailuan"
CONFIG$cohort_role <- "primary_cohort"
CONFIG$kailuan <- settings
CONFIG$kailuan$data_file <- settings$DATA_FILE
CONFIG$exposure <- Sys.getenv("KAILUAN_EXPOSURE", "sld")
stopifnot(CONFIG$exposure %in% c("sld", "masld_strict"))
CONFIG$paths$tongren_long_clean_rds <- file.path(WORK_ROOT, "data", "visits.rds")
CONFIG$definitions$supports_death <- TRUE
CONFIG$definitions$followup_end <- as.Date(if (is.null(settings$FOLLOWUP_END)) "2023-12-31" else settings$FOLLOWUP_END)
CONFIG$definitions$death_grace_years <- if (is.null(settings$DEATH_GRACE_YEARS)) 2 else as.numeric(settings$DEATH_GRACE_YEARS)
CONFIG$definitions$supports_medication <- TRUE
CONFIG$ckd_endpoint$primary_key <- settings$CKD_ENDPOINT
CONFIG$ckd_endpoint$reference_primary_key <- settings$CKD_ENDPOINT
CONFIG$ckd_endpoint$sensitivity_keys <- setdiff(unique(c(
  "single_renal_abnormality", "confirmed_protocol", "confirmed_egfr_only"
)), settings$CKD_ENDPOINT)
CONFIG$glycemia_state$sensitivity_keys <- if (settings$RUN_IFG_56_SENSITIVITY) "ada_single_fpg" else character()
# Time model and q13: entered by the user, or chosen by code/split_stage.R, or provisional before that.
choice_file <- file.path(WORK_ROOT, "split", "selected.txt")
choice_filled <- if (is.null(settings$USE_FILLED_CHOICE)) FALSE else settings$USE_FILLED_CHOICE
if (!is.logical(choice_filled) || length(choice_filled) != 1L || is.na(choice_filled)) stop("USE_FILLED_CHOICE must be TRUE or FALSE.")
choice <- if (choice_filled) list(time = settings$FILLED_TIME_MODEL, q13 = settings$FILLED_Q13, other = settings$SPLIT_YEAR) else
  if (file.exists(choice_file)) { x <- readLines(choice_file, warn = FALSE); list(time = x[1L], q13 = identical(x[2L], "TRUE"), other = as.numeric(x[3L])) } else
  list(time = settings$SPLIT_YEAR, q13 = TRUE, other = settings$SPLIT_YEAR)
if (length(choice$time) != 1L || is.na(choice$time)) stop("FILLED_TIME_MODEL must be a number of years or \"homogeneous\".")
choice_homogeneous <- identical(tolower(as.character(choice$time)), "homogeneous")
choice_cut <- suppressWarnings(as.numeric(if (choice_homogeneous) choice$other else choice$time))
if (!is.finite(choice_cut) || choice_cut <= 0) stop("FILLED_TIME_MODEL must be a positive number of years or \"homogeneous\".")
include_q13 <- choice$q13
if (!is.logical(include_q13) || length(include_q13) != 1L || is.na(include_q13)) stop("FILLED_Q13 must be TRUE or FALSE.")
CONFIG$kailuan$INCLUDE_Q13 <- include_q13
CONFIG$model$choice_filled <- choice_filled
# The cut point of the main model, or of the piecewise sensitivity when the main model is homogeneous.
CONFIG$model$selected_structure <- if (choice_homogeneous) "Time-homogeneous" else "Piecewise-constant"
# One switch: every definition, sensitivity and report uses the same q13 rule.
for (key in c("single_fpg", "ada_single_fpg")) {
  CONFIG$glycemia_state$options[[key]]$include_q13 <- include_q13
  CONFIG$glycemia_state$options[[key]]$q13_reason <- paste(
    if (include_q13) "Direct S1-to-S3 intensity q13 is estimated;" else "q13 fixed at zero;",
    "report Kailuan transition support separately"
  )
}
CONFIG$model$scientific_cache_version <- paste("field_20261124_cx8", CONFIG$exposure, Sys.getenv(paste0("KAILUAN_FIT_VERSION_", Sys.getenv("KAILUAN_REPORT_STAGE", "03"))), sep = "_")
CONFIG$model$prediction_version <- paste("kailuan_competing_risk_v1", Sys.getenv("KAILUAN_PREDICTION_VERSION"), sep = "_")
CONFIG$model$primary_times_years <- sort(unique(settings$RISK_YEARS))
CONFIG$model$extrapolation_times_years <- numeric()
CONFIG$model$split_candidates <- if (is.null(settings$SPLIT_CANDIDATES)) c(6, 8, 10, 12, 14) else as.numeric(settings$SPLIT_CANDIDATES)
CONFIG$model$split_folder <- file.path(WORK_ROOT, "split")
CONFIG$model$pci_cutpoints_years <- choice_cut
CONFIG$model$pci_confirmed <- TRUE
CONFIG$model$clean_complete_data <- TRUE
CONFIG$model$longitudinal_missing_method <- "partner_complete_data_no_imputation"
CONFIG$model$sensitivity_parallel_cores <- as.integer(settings$WORKERS)
CONFIG$model$parallel_auto_max_cores <- as.integer(settings$WORKERS)
CONFIG$model$parallel_reserve_cores <- 4L
CONFIG$model$standardized_prediction_rule <- paste(
  "same target population for S1/S2/S3; set starting state and explicit",
  "ultrasound-derived or partner-defined liver status path; update age as age0+t;",
  "S5 is exact-time death competing with incident CKD"
)

# 主线由启动程序选择 6.1 mmol/L，5.6 面板由同一程序为阈值敏感性生成。
# TONGREN_GLYCEMIA_STATE=single_fpg Rscript -e 'rmarkdown::render(...)'
requested_glycemia_state <- Sys.getenv("TONGREN_GLYCEMIA_STATE", unset = "")
if (nzchar(requested_glycemia_state)) {
  if (!requested_glycemia_state %in% names(CONFIG$glycemia_state$options)) {
    stop(
      "TONGREN_GLYCEMIA_STATE must be one of: ",
      paste(names(CONFIG$glycemia_state$options), collapse = ", ")
    )
  }
  CONFIG$glycemia_state$primary_key <- requested_glycemia_state
}

# 分析产物必须按完整定义 key 隔离。ada_single_fpg 和
# confirmed_prediabetes 都使用 5.6 mmol/L，因而绝不能再只用数值切点命名。
# CKD 主结局也进入 key，以免日后切换主结局时复用错误模型。
sanitize_analysis_key <- function(value) {
  gsub("[^A-Za-z0-9_.-]", "_", as.character(value))
}
CONFIG$analysis_scenario_key <- paste(CONFIG$exposure,
  if (CONFIG$glycemia_state$primary_key == "single_fpg") "61" else "56",
  CONFIG$ckd_endpoint$primary_key, sep = "_")
# Results with q13 fixed at zero are kept apart.
if (!include_q13) CONFIG$analysis_scenario_key <- paste0(CONFIG$analysis_scenario_key, "_q13zero")
CONFIG$paths$derived_dir <- file.path(WORK_ROOT, "derived", CONFIG$analysis_scenario_key)
CONFIG$paths$cache_dir <- file.path(WORK_ROOT, "results", CONFIG$analysis_scenario_key)
CONFIG$paths$results_dir <- file.path(RESULT_ROOT, CONFIG$analysis_scenario_key)
if (identical(Sys.getenv("KAILUAN_SHORT_RUN"), "1")) {
  stopifnot(basename(WORK_ROOT) == "vwork_cx8")
  CONFIG$model$content1_probability_bootstrap_repetitions <- 3L
  CONFIG$model$bootstrap_repetitions <- 3L
}
