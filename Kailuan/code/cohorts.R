# 模型与数据准备共用以下定义。长表中的 sld 与 masld_strict 始终分别保留。
load_exposure_visits <- function(path,config) {
  x <- as.data.table(readRDS(path))
  x[, liver_status := get(config$exposure)]
  x[, previous_liver_status := shift(liver_status),by=patientid]
  x[, liver_status_dynamic := fcase(!previous_liver_status & !liver_status,"Stable no liver status",
    !previous_liver_status & liver_status,"Incident liver status",
    previous_liver_status & !liver_status,"liver status remission",
    previous_liver_status & liver_status,"Persistent liver status",default=NA_character_)]
  x
}
prepare_project_cohorts <- function(config,keys,source_key,code_dir,
                                    kinds = c("content1", "binary", "dynamic")) {
  visit <- NULL
  panel_code <- field_code_recipes(code_dir)$cohort
  rows <- list()
  for (ep in keys) {
    cfg <- config
    cfg$ckd_endpoint$primary_key <- ep
    code_key <- object_md5(list(code = panel_code, source = source_key,
      exposure = cfg$exposure, kind = kinds, glycemia = selected_glycemia_state_definition(cfg),
      endpoint = selected_ckd_endpoint(cfg), definitions = cfg$definitions,
      primary_covariates = cfg$content2_primary_covariates,
      data_table_version = as.character(utils::packageVersion("data.table"))))
    paths <- setNames(vapply(kinds,function(kind) cohort_path(cfg,kind),""),kinds)
    folder <- dirname(paths[1])
    dir.create(folder,recursive=TRUE,showWarnings=FALSE)
    done <- file.path(folder,"complete.rds")
    old <- if (file.exists(done)) readRDS(done) else NULL
    if (!is.null(old) && identical(old$key,code_key) && all(file.exists(paths)) &&
        identical(old$md5,unname(tools::md5sum(paths)))) {
      rows[[ep]] <- old$rows
      next
    }
    if (is.null(visit)) visit <- apply_content1_glycemia_state_definition(
      load_exposure_visits(config$paths$tongren_long_clean_rds,config),config)
    d <- apply_ckd_analysis_aliases(visit,cfg)
    p <- build_content1_panel(d,cfg)
    attr(p,"ckd_endpoint_key") <- ep
    attr(p,"ckd_endpoint_label") <- selected_ckd_endpoint(cfg)$label
    attr(p,"glycemia_state_definition_key") <- cfg$glycemia_state$primary_key
    attr(p,"glycemia_state_definition_label") <- selected_glycemia_state_definition(cfg)$label
    one <- function(x,name) {
      data.table::setattr(x, "glycemia_state_definition_key", cfg$glycemia_state$primary_key)
      data.table::setattr(x, "ckd_endpoint_key", ep)
      save_rds_atomic(x,paths[[name]],compress="gzip")
      data.table(exposure=cfg$exposure,IFG=cfg$glycemia_state$primary_key,CKD=ep,dataset=name,
        persons=uniqueN(x$patientid),rows=nrow(x),CKD_first=sum(x$state==4L),death_first=sum(x$state==5L),
        first=if(nrow(x)) min(x$exam_date) else as.Date(NA),last=if(nrow(x)) max(x$exam_date) else as.Date(NA))
    }
    rows[[ep]] <- rbindlist(lapply(kinds, function(kind) {
      prepared <- switch(kind, content1 = p, binary = prepare_content2_binary_panel(p, cfg),
                         dynamic = prepare_content2_panel(p, cfg))
      one(prepared, kind)
    }))
    save_rds_atomic(list(key=code_key,md5=unname(tools::md5sum(paths)),rows=rows[[ep]]),done)
    message("Saved ",cfg$exposure," / ",cfg$glycemia_state$primary_key," / ",ep)
  }
  rbindlist(rows)
}
