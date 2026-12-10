egfr_ckd_epi_2009 <- function(creatinine_umol_l, age, sex) {
  scr <- creatinine_umol_l / 88.4
  female <- sex == "Female"
  k <- ifelse(female, 0.7, 0.9)
  alpha <- ifelse(female, -0.329, -0.411)
  141 * pmin(scr / k, 1)^alpha * pmax(scr / k, 1)^-1.209 *
    0.993^age * ifelse(female, 1.018, 1)
}

egfr_ckd_epi_2021 <- function(creatinine_umol_l, age, sex) {
  scr <- creatinine_umol_l / 88.4
  female <- sex == "Female"
  k <- ifelse(female, 0.7, 0.9)
  alpha <- ifelse(female, -0.241, -0.302)
  142 * pmin(scr / k, 1)^alpha * pmax(scr / k, 1)^-1.200 *
    0.9938^age * ifelse(female, 1.012, 1)
}

derive_confirmed_ckd <- function(data, assignment, min_confirmation_days = 90L) {
  data.table::setorder(data, patientid, exam_date)
  data[, `:=`(ckd_confirmed = FALSE, .ckd_source_row = .I)]
  data[, ckd_confirmation_window_complete :=
    as.integer(max(exam_date) - exam_date) >= min_confirmation_days, by = patientid]
  data[, ckd_unconfirmed_due_to_insufficient_window :=
    ckd_single_visit %in% TRUE & !ckd_confirmation_window_complete]
  # Stable source-row indices also retain the old definition if a future
  # prepared file has unknown renal assessments; subsetting must not shift rows.
  valid_pairs <- data[!is.na(ckd_single_visit), {
    next_abnormal <- data.table::shift(ckd_single_visit, type = "lead")
    next_date <- data.table::shift(exam_date, type = "lead")
    pair_start <- ckd_single_visit %in% TRUE & next_abnormal %in% TRUE &
      as.integer(next_date - exam_date) >= min_confirmation_days
    if (assignment == "first_abnormal") {
      .(row_id = .ckd_source_row[pair_start])
    } else if (assignment == "confirming_visit") {
      .(row_id = data.table::shift(.ckd_source_row, type = "lead")[pair_start])
    } else stop("Unknown ckd_onset_assignment: ", assignment)
  }, by = patientid]
  if (nrow(valid_pairs)) data[valid_pairs$row_id, ckd_confirmed := TRUE]
  data[, .ckd_source_row := NULL]
  data
}

derive_exposure_change <- function(current, previous) {
  data.table::fcase(
    previous == FALSE & current == FALSE, "Stable no liver status",
    previous == FALSE & current == TRUE, "Incident liver status",
    previous == TRUE & current == FALSE, "liver status remission",
    previous == TRUE & current == TRUE, "Persistent liver status", default = NA_character_
  )
}

kailuan_derive_ckd <- function(data, config) {
  threshold <- config$definitions$ckd_egfr_cutoff
  data[, urine_protein_ge2 := U_pro %in% c(5, 6)]
  data[is.na(U_pro), urine_protein_ge2 := NA]
  data[, urine_protein_ge2_strict := U_pro == 6]
  # Kailuan has an explicit codebook: ++ is known below +++, not an ambiguous
  # numeric Tongren token. The old broad endpoint is a compatibility alias.
  data[, urine_protein_ge2_broad := urine_protein_ge2]
  abnormal <- function(egfr, urine) data.table::fcase(
    egfr < threshold | urine %in% TRUE, TRUE,
    egfr >= threshold & urine %in% FALSE, FALSE, default = NA
  )
  data[, ckd_single_abnormal := abnormal(egfr, urine_protein_ge2)]
  data[, ckd_single_abnormal_broad := ckd_single_abnormal]
  data[, ckd_single_visit_strict_urine := abnormal(egfr, urine_protein_ge2_strict)]
  data[, ckd_single_visit_egfr_only := egfr < threshold]
  definitions <- list(
    list(single = "ckd_single_abnormal", confirmed = "ckd_confirmed", absorbed = "ckd_absorbed", observed = "ckd_state_observed"),
    list(single = "ckd_single_visit_strict_urine", confirmed = "ckd_confirmed_strict_urine", absorbed = "ckd_absorbed_strict_urine", observed = "ckd_state_observed_strict_urine"),
    list(single = "ckd_single_visit_egfr_only", confirmed = "ckd_confirmed_egfr_only", absorbed = "ckd_absorbed_egfr_only", observed = "ckd_state_observed_egfr_only")
  )
  # Run protocol last so its confirmation-window flags remain the public flags.
  for (definition in definitions[c(2, 3, 1)]) {
    data[, ckd_single_visit := get(definition$single)]
    data <- derive_confirmed_ckd(data, config$definitions$ckd_onset_assignment,
      config$definitions$ckd_min_confirmation_days)
    if (definition$confirmed != "ckd_confirmed") data[, (definition$confirmed) := ckd_confirmed]
    data[, (definition$absorbed) := cummax(ckd_confirmed %in% TRUE), by = patientid]
    data[, (definition$observed) := get(definition$absorbed) %in% TRUE | ckd_single_visit %in% FALSE]
  }
  data[, ckd_absorbed_single_abnormal := cummax(ckd_single_abnormal %in% TRUE), by = patientid]
  data[, ckd_absorbed_single_abnormal_broad := ckd_absorbed_single_abnormal]
  data[, ckd_state_observed_single_abnormal := ckd_absorbed_single_abnormal %in% TRUE | ckd_single_abnormal %in% FALSE]
  data[, ckd_state_observed_single_abnormal_broad := ckd_state_observed_single_abnormal]
  data[, ckd_state_observed_egfr_normal_if_urine_missing := ckd_state_observed |
    (!ckd_absorbed & egfr >= threshold & is.na(urine_protein_ge2))]
  apply_ckd_analysis_aliases(data, config)
}

# CSV 由已跑通的 SQL 版导出，按字符读取 pid 和日期，仅选用研究字段。
field_columns <- c("pid","exam_date","death_t","gender","age","bmi","WC","sbp","dbp",
  "FBG","TG","TC","LDL","HDL","CR","alt","U_pro","fl","h_db","t_db","HB_D","hl_d",
  "HCV","hbsag","wave")
field_date <- function(x, name) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA")] <- NA_character_
  d <- as.Date(gsub("/", "-", x, fixed=TRUE), format="%Y-%m-%d")
  if (any(!is.na(x) & (is.na(d) | !grepl("^[0-9]{4}[-/][0-9]{1,2}[-/][0-9]{1,2}$",x))))
    stop(name, " contains a nonempty invalid date.")
  d
}
read_field_visits <- function(path, observed_only) {
  header <- names(fread(path,nrows=0L,check.names=FALSE))
  target <- c(field_columns, if (observed_only) "alcq_raw" else c("alcohol_g_day","alc"))
  optional <- intersect(tolower(c("imputation","alc_imp")),tolower(header))
  target <- c(target,optional)
  idx <- match(tolower(target),tolower(header))
  if (anyNA(idx)) stop("导出表缺列 ",paste(target[is.na(idx)],collapse=", "))
  if (anyDuplicated(tolower(header))) stop("Duplicate column names in CSV.")
  x <- fread(path, select=header[idx], colClasses=list(character=header[idx[1:3]]),
             na.strings=c("","NA"),showProgress=interactive())
  setnames(x,header[idx],target)
  for (v in optional) if (uniqueN(x[[v]]) != 1L || anyNA(x[[v]])) stop("Multiple or missing data versions in ",v)
  x[, pid := trimws(pid)]
  x[, exam_date := field_date(exam_date,"exam_date")]
  x[, death_t := field_date(death_t,"death_t")]
  n <- nrow(x)
  x <- x[!is.na(pid) & nzchar(pid)]
  missing_pid <- n - nrow(x)
  if (anyNA(x$exam_date)) stop("Missing exam_date in a linked visit.")
  death <- unique(x[!is.na(death_t),.(pid,death_t)])
  if (anyDuplicated(death$pid)) stop("Conflicting death dates within pid.")
  x[death,on="pid", death_t := i.death_t]
  same_day <- x[exam_date == death_t,.N]
  after <- x[exam_date > death_t,.N]
  x <- x[is.na(death_t) | exam_date < death_t]
  amount <- if (observed_only) "alcq_raw" else "alcohol_g_day"
  numeric_fields <- c(setdiff(field_columns,c("pid","exam_date","death_t")),amount,if (!observed_only) "alc")
  for (v in numeric_fields) {
    a <- x[[v]]
    b <- suppressWarnings(as.numeric(as.character(a)))
    if (any(!is.na(a) & !is.finite(b))) stop("Non-numeric value in ",v)
    set(x,j=v,value=b)
  }
  for (v in setdiff(field_columns,c("death_t","pid"))) if (anyNA(x[[v]]))
    stop("已插补的分析字段仍有缺失 ",v," (",sum(is.na(x[[v]])),")")
  for (v in c("gender","h_db","t_db","HB_D","hl_d","HCV","hbsag"))
    if (any(!x[[v]] %in% 0:1)) stop("Expected 0/1 in ",v,"; observed ",paste(sort(unique(x[[v]])),collapse=", "))
  if (any(!x$fl %in% 0:4) || any(!x$U_pro %in% 1:6)) stop("Check fl (0:4) and U_pro (1:6) coding.")
  if (any(x$CR <= 0) || any(x[[amount]] < 0,na.rm=TRUE)) stop("Check nonpositive creatinine or negative alcohol.")
  x[, grams := get(amount)]
  x[, excess := as.integer(grams >= fifelse(gender==1,30,20))]
  if (!observed_only && !identical(as.numeric(x$excess),x$alc)) stop("alc disagrees with grams/day or missingness.")
  # 第8轮酒精量为空。严格暴露仅在有定量数据的访视判定。
  x[, sld := fl > 0]
  x[, metabolic_n := as.integer(bmi>=24 | WC>=fifelse(gender==1,90,85)) +
    as.integer(sbp>=130 | dbp>=85 | HB_D==1) + as.integer(FBG>=6.1 | h_db==1) +
    as.integer(TG>=1.7 | hl_d==1) + as.integer(HDL<=fifelse(gender==1,1,1.3) | hl_d==1)]
  # 两个比较组使用相同病因限制。摄入超限、量未知或病毒标志阳性不能产生新风险区间。
  x[, strict_eligible := !is.na(grams) & excess==0 & HCV==0 & hbsag==0]
  x[, masld_strict := fifelse(strict_eligible, sld & metabolic_n>=1, NA)]
  # Compare duplicates only on the fields retained for this project.
  x <- x[,.(patientid=pid,exam_date,death_date=death_t,age,sex_male=as.integer(gender),
    sex=fifelse(gender==1,"Male","Female"),bmi,waist=WC,sbp,dbp,fpg=FBG,tg=TG,
    total_cholesterol=TC,ldl_c=LDL,hdl_c=HDL,creatinine=CR,alt,U_pro,wave,
    sld,masld_strict,strict_eligible,alcohol_g_day=grams,excess,metabolic_n,hcv=HCV,hbsag,
    diabetes_history_proxy=h_db==1,glucose_treatment=t_db==1)]
  original_n <- nrow(x)
  x <- unique(x)
  identical_dups <- original_n - nrow(x)
  key <- c("patientid","exam_date")
  clash <- duplicated(x,by=key) | duplicated(x,by=key,fromLast=TRUE)
  # An unresolved person-day cannot define an ordered exposure or renal state.
  # Quarantine the entire conflicted history to avoid constructing false event-free intervals.
  conflict_ids <- unique(x$patientid[clash])
  if (length(conflict_ids)) x <- x[!patientid %chin% conflict_ids]
  if (!nrow(x)) stop("No linked, eligible visit dates remain.")
  setorder(x,patientid,exam_date)
  list(data=x, audit=data.table(item=c("source_rows","unresolved_pid_rows","on_death_day_visits",
    "post_death_visits","exact_project_duplicates","conflicting_person_days_people","retained_visits","retained_people"),
    count=c(n,missing_pid,same_day,after,identical_dups,length(conflict_ids),nrow(x),uniqueN(x$patientid))))
}
prepare_project_visits <- function(config,code_dir) {
  path <- config$kailuan$DATA_FILE
  dest <- config$paths$tongren_long_clean_rds
  folder <- dirname(dest)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  receipt <- file.path(folder,"source.rds")
  record <- if (file.exists(receipt)) readRDS(receipt) else NULL
  observed <- basename(path) == "04_visits_merged.csv"
  recipe <- analysis_fingerprint(file.path(code_dir,"kailuan_import.R"),
    list(renal_alias=paste(deparse(body(apply_ckd_analysis_aliases)), collapse=" "), egfr=config$definitions$egfr_equation, threshold=config$definitions$ckd_egfr_cutoff,
         days=config$definitions$ckd_min_confirmation_days,onset=config$definitions$ckd_onset_assignment,
         period=config$model$assay_period_sensitivity_start_year), "data.table")
  available <- file.exists(path)
  if (!available) stop("需要本次 CX 合并的新 06 文件 ", path)
  checksum <- unname(tools::md5sum(path))
  if (!is.null(record) && identical(record$source_name,basename(path)) &&
      identical(record$source_md5,checksum) && identical(record$recipe,recipe) &&
      file.exists(dest) && identical(record$data_md5,unname(tools::md5sum(dest)))) {
    message("新 06 文件校验一致，沿用本项目的 visits.rds")
    return(record)
  }
  input <- read_field_visits(path,observed)
  x <- input$data
  x[, egfr := egfr_ckd_epi_2021(creatinine,age,sex)]
  x[, t2dm := cummax(fpg>=7 | diabetes_history_proxy | glucose_treatment) == 1L,by=patientid]
  x[, glycemia_state := fcase(t2dm,"T2DM",fpg>=5.6,"IFG",default="Normoglycemia")]
  x[, exam_year := as.integer(format(exam_date,"%Y"))]
  x[, assay_period_late := as.integer(exam_year >= config$model$assay_period_sensitivity_start_year)]
  x[, hypertension := sbp>=140 | dbp>=90]
  x[, urine_protein_raw := c("-","trace","+-","+","2+","3+")[U_pro]]
  x[, c("ast","ggt","hsi") := NA_real_]
  x <- kailuan_derive_ckd(x,config)
  x[, time_years := as.numeric(exam_date-min(exam_date))/365.25,by=patientid]
  save_rds_atomic(x,dest,compress=FALSE)
  save_csv_utf8(input$audit,file.path(folder,"import_flow.csv"))
  save_csv_utf8(x[,.(visits=.N,people=uniqueN(patientid),first=min(exam_date),last=max(exam_date),
    alcohol_missing=sum(is.na(alcohol_g_day)),SLD=sum(sld),strict_MASLD=sum(masld_strict %in% TRUE),
    strict_excess=sum(excess %in% 1),viral_marker_positive=sum(hcv==1 | hbsag==1),
    strict_eligible=sum(strict_eligible),strict_unclassified=sum(is.na(masld_strict))),by=wave][order(wave)],file.path(folder,"waves.csv"))
  record <- list(recipe=recipe,source_name=basename(path),source_md5=checksum,data_md5=unname(tools::md5sum(dest)),
                 observed_only=observed)
  save_rds_atomic(record,receipt)
  record
}
