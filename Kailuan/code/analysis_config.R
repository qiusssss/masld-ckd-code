# 开滦参数。历史 TONGREN_* 环境变量保留以兼容现场启动器。
settings_env <- new.env(parent = baseenv())
sys.source(file.path(PROJECT_ROOT, "KAILUAN_SETTINGS.R"), envir = settings_env)
settings <- as.list(settings_env)
if (!is.numeric(settings$RISK_YEARS) || !length(settings$RISK_YEARS) ||
    any(!is.finite(settings$RISK_YEARS) | settings$RISK_YEARS <= 0)) {
  stop("RISK_YEARS must contain positive years.")
}
if (length(settings$WORKERS) != 1L || !is.finite(settings$WORKERS) ||
    settings$WORKERS < 1 || settings$WORKERS > 8 ||
    settings$WORKERS != as.integer(settings$WORKERS)) {
  stop("WORKERS must be an integer from 1 to 8.")
}
RESULT_ROOT <- normalizePath(Sys.getenv(
  "TONGREN_RESULT_ROOT", unset = file.path(dirname(PROJECT_ROOT), "result_v2")
), winslash = "/", mustWork = FALSE)
WORK_ROOT <- normalizePath(Sys.getenv(
  "TONGREN_WORK_ROOT", unset = file.path(PROJECT_ROOT, "process_v2")
), winslash = "/", mustWork = FALSE)
CONFIG <- list(
  cohort = "kailuan",
  cohort_role = "primary_cohort",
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
    # 下列 HSI 字段仅为兼容同仁接口，开滦暴露来自现场导出。
    anthropometry_for_primary_hsi = "observed_only",
    supports_death = TRUE,
    supports_full_liver_status_etiologic_exclusions = FALSE,
    supports_medication = TRUE
  ),
  # -------------------------------------------------------------------------
  # 候选终点字典。主终点从 KAILUAN_SETTINGS.R 读取，各报告另列执行范围。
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
  # 主分析 6.1，阈值敏感性 5.6。两者共用下方 [Q13] 的选择。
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
        q13_reason = "See [Q13]"
      ),
      single_fpg = list(
        label = "Primary: China-guideline single-visit IFG: FPG 6.1-6.9 mmol/L",
        include_q13 = FALSE,
        analytic_role = "Primary analysis",
        single_visit_ifg_low = 6.1,
        q13_reason = "See [Q13]"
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
    primary_times_years = sort(unique(settings$RISK_YEARS)),
    extrapolation_times_years = numeric(),
    standardization_population = "common_first_eligible_interval_per_person",
    standardized_liver_status_scenarios = c("stable_no", "incident", "remission", "persistent"),
    liver_status_prediction_rules = c("fixed_reassessment", "observed_first_interval"),
    liver_status_reassessment_years = 1,
    liver_status_reassessment_sensitivity_years = numeric(),
    # 时变年龄与预测保持一致：主分析按年更新，仅季度网格验证近似。
    standardization_age_step_years = 1,
    standardization_age_sensitivity_steps_years = 0.25,
    longitudinal_missing_method = "partner_complete_data_no_imputation",
    # 所有模型使用合作方交付的同一份数据。暴露首次不可判定时截尾。
    rebuild_source_rds = FALSE,
    refit_content1_models = FALSE,
    refit_content2_models = FALSE,
    # 以下标记仅保留为历史元数据兼容；新 runner 不读取，也不写持久缓存。
    render_cache_enabled = FALSE,
    replicate_cache_enabled = TRUE,
    initialization_methods = "em5",
    optimizer_checks = "nlm",
    pearson_timegroups = 5L,
    pearson_intervalgroups = 5L,
    # 直接观察骨架 Pearson 只作描述，不作完整模型总体 GOF。
    # 03的5年概率及状态占有使用30次受试者重抽样、模型重拟合bootstrap。
    content1_probability_bootstrap_repetitions = 30L,
    bootstrap_repetitions = 30L,
    sensitivity_parallel_cores = as.integer(settings$WORKERS),
    # AST 在 2016 年前的年度漂移最突出。敏感性分析先截断原始访视，再重新
    # 选择每人的基线和构建风险区间，不能在成品面板上简单删行。
    calendar_sensitivity_start_date = "2016-01-01",
    # 2021—2022 指示变量按每次检测日期定义。由于缺少检验平台/批次元数据，
    # 仅作为检测时期敏感性，不进入主调整集。
    assay_period_sensitivity_start_year = 2021L,
    parallel_reserve_cores = 4L,
    parallel_auto_max_cores = as.integer(settings$WORKERS),
    allow_ten_year_extrapolation_tongren = FALSE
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

if (!settings$CKD_ENDPOINT %in% names(CONFIG$ckd_endpoint$options)) {
  stop("Unknown CKD_ENDPOINT in KAILUAN_SETTINGS.R.")
}
CONFIG$kailuan <- settings
CONFIG$kailuan$data_file <- settings$DATA_FILE
CONFIG$exposure <- Sys.getenv("KAILUAN_EXPOSURE", "sld")
stopifnot(CONFIG$exposure %in% c("sld", "masld_strict"))
CONFIG$paths$tongren_long_clean_rds <- file.path(WORK_ROOT, "data", "visits.rds")
CONFIG$definitions$followup_end <- as.Date(if (is.null(settings$FOLLOWUP_END)) "2023-12-31" else settings$FOLLOWUP_END)
CONFIG$definitions$death_grace_years <- if (is.null(settings$DEATH_GRACE_YEARS)) 2 else as.numeric(settings$DEATH_GRACE_YEARS)
CONFIG$ckd_endpoint$primary_key <- settings$CKD_ENDPOINT
CONFIG$ckd_endpoint$reference_primary_key <- settings$CKD_ENDPOINT
CONFIG$ckd_endpoint$sensitivity_keys <- setdiff(unique(c(
  "single_renal_abnormality", "confirmed_protocol", "confirmed_egfr_only"
)), settings$CKD_ENDPOINT)
CONFIG$glycemia_state$sensitivity_keys <- if (settings$RUN_IFG_56_SENSITIVITY) "ada_single_fpg" else character()
# [Q13] 自动比较只改变 S1 → S3 是否开放。
q13_folder <- file.path(WORK_ROOT, "q13")
choice_file <- file.path(q13_folder, "selected.rds")
choice_filled <- !is.null(settings$Q13_OVERRIDE)
include_q13 <- if (choice_filled) settings$Q13_OVERRIDE else if (file.exists(choice_file))
  readRDS(choice_file) else TRUE
CONFIG$model$q13_folder <- q13_folder
if (!is.logical(include_q13) || length(include_q13) != 1L || is.na(include_q13)) stop("Q13_OVERRIDE must be TRUE or FALSE.")
CONFIG$kailuan$INCLUDE_Q13 <- include_q13
CONFIG$model$choice_filled <- choice_filled
CONFIG$model$selected_structure <- "Time-homogeneous"
# One switch: every definition, sensitivity and report uses the same q13 rule.
for (key in c("single_fpg", "ada_single_fpg")) {
  CONFIG$glycemia_state$options[[key]]$include_q13 <- include_q13
  CONFIG$glycemia_state$options[[key]]$q13_reason <- paste(
    if (include_q13) "Direct S1-to-S3 intensity q13 is estimated;" else "q13 fixed at zero;",
    "report Kailuan transition support separately"
  )
}
CONFIG$model$scientific_cache_version <- paste("homogeneous_v2", CONFIG$exposure, Sys.getenv(paste0("KAILUAN_FIT_VERSION_", Sys.getenv("KAILUAN_REPORT_STAGE", "03"))), sep = "_")
CONFIG$model$prediction_version <- paste("kailuan_competing_risk_v2", Sys.getenv("KAILUAN_PREDICTION_VERSION"), sep = "_")
CONFIG$model$clean_complete_data <- TRUE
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
  stopifnot(basename(WORK_ROOT) == "vwork_v2")
  CONFIG$model$content1_probability_bootstrap_repetitions <- 3L
  CONFIG$model$bootstrap_repetitions <- 3L
}
