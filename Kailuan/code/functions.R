# ---- Shared helpers ----
find_project_root <- function(start = getwd()) {
  current <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(current, "analysis_config.R")) &&
        file.exists(file.path(current, "functions.R"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Cannot locate the code directory containing analysis_config.R and functions.R.")
    }
    current <- parent
  }
}

source(file.path(find_project_root(), "cache_keys.R"), local = TRUE, encoding = "UTF-8")

load_analysis_config <- function(root = find_project_root()) {
  env <- new.env(parent = baseenv())
  env$CODE_DIR <- normalizePath(root, winslash = "/", mustWork = TRUE)
  env$PROJECT_ROOT <- normalizePath(
    file.path(env$CODE_DIR, ".."), winslash = "/", mustWork = TRUE
  )
  config_path <- file.path(env$CODE_DIR, "analysis_config.R")
  if (!file.exists(config_path)) stop("Analysis configuration not found: ", config_path)
  sys.source(config_path, envir = env)
  env$CONFIG
}

selected_glycemia_state_definition <- function(config) {
  registry <- config$glycemia_state$options
  key <- config$glycemia_state$primary_key
  if (is.null(registry) || !length(registry)) {
    stop("Glycemia-state definition registry is empty in analysis_config.R.")
  }
  require_choice(key, names(registry), "glycemia_state$primary_key")
  specification <- registry[[key]]
  if (!is.logical(specification$include_q13) ||
      length(specification$include_q13) != 1L ||
      is.na(specification$include_q13)) {
    stop(
      "Glycemia-state option '", key,
      "' must define exactly one logical include_q13 value."
    )
  }
  if (!is.numeric(specification$single_visit_ifg_low) ||
      length(specification$single_visit_ifg_low) != 1L ||
      !is.finite(specification$single_visit_ifg_low)) {
    stop(
      "Glycemia-state option '", key,
      "' must define one finite single_visit_ifg_low value."
    )
  }
  specification$key <- key
  is_co_primary <- key %in% config$glycemia_state$main_keys
  specification$report_role <- if (is_co_primary) {
    "Primary analysis"
  } else {
    "Sensitivity analysis"
  }
  specification$report_short_role <- if (is_co_primary) {
    "Primary\nanalysis"
  } else {
    "IFG threshold\nsensitivity"
  }
  specification
}

# Match confirmation to the selected co-primary threshold; never label it as a third main analysis.
tongren_confirmation_sensitivity_keys <- function(config) {
  key <- config$glycemia_state$primary_key
  if (!key %in% config$glycemia_state$main_keys) return(character())
  keys <- config$glycemia_state$sensitivity_keys
  keys[vapply(config$glycemia_state$options[keys], function(item) {
    identical(item$parent_main_key, key)
  }, logical(1))]
}

# Wrap every fallback too, so a newly added sensitivity cannot escape the label policy.
wrap_plot_labels <- function(x, width = 18L) {
  names_x <- names(x)
  out <- vapply(as.character(x), function(label) {
    paste(strwrap(gsub("[\r\n]+", " ", label), width = width), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  names(out) <- names_x
  out
}

selected_q13_inclusion <- function(config) {
  selected_glycemia_state_definition(config)$include_q13
}

# The glycaemia definition determines the executable analysis scope.  Keep this
# decision in one place so direct Rmd knitting, the serial runner and the Linux
# parallel launcher cannot silently disagree about which reports exist.
tongren_analysis_stage_plan <- function(config) {
  key <- selected_glycemia_state_definition(config)$key
  co_primary_stages <- c("01", "03", "04", "04B", "02")
  if (key %in% config$glycemia_state$main_keys) {
    co_primary_stages
  } else if (key %in% config$glycemia_state$sensitivity_keys) {
    stop("5.6 mmol/L is embedded in the 6.1 mmol/L reports. Select single_fpg.")
  } else {
    stop(
      "Glycemia-state definition '", key,
      "' is in neither main_keys nor sensitivity_keys."
    )
  }
}

assert_tongren_stages_allowed <- function(config, stages) {
  stages <- as.character(stages)
  allowed <- tongren_analysis_stage_plan(config)
  disallowed <- setdiff(stages, allowed)
  if (length(disallowed)) {
    specification <- selected_glycemia_state_definition(config)
    stop(
      "Stage(s) ", paste(disallowed, collapse = ", "),
      " are not defined for glycaemia scenario '", specification$key,
      "'. Allowed stages: ", paste(allowed, collapse = ", "), "."
    )
  }
  invisible(TRUE)
}

analysis_scenario_key <- function(config) {
  config$analysis_scenario_key
}

# HTML, tables and figures share the result directory. Models stay in the working directory.
tongren_report_target <- function(config, stage) {
  assert_tongren_stages_allowed(config, stage)
  reports_root <- config$paths$reports_dir
  scenario_key <- analysis_scenario_key(config)
  report_layout <- list(
    "01" = c("数据导入核验", "01_开滦数据导入与接口核验.html"),
    "02" = c("基线特征", paste0("02_基线特征-", scenario_key, ".html")),
    "03" = c("内容一-Markov", paste0("03_内容一-", scenario_key, ".html")),
    "04" = c(
      "内容二-四分类-Markov",
      paste0("04_内容二-四分类-", scenario_key, ".html")
    ),
    "04B" = c(
      "内容二-二分类-Markov",
      paste0("04B_内容二-二分类-", scenario_key, ".html")
    ),
    "03S" = c("03S-semi-Markov", paste0("03S_内容一-", scenario_key, ".html")),
    "04S" = c("04S-semi-Markov审计", paste0("04S_内容二审计-", scenario_key, ".html"))
  )
  selected <- report_layout[[stage]]
  if (is.null(selected)) {
    stop("No final HTML layout is registered for stage: ", stage)
  }
  list(
    output_dir = file.path(reports_root, scenario_key, selected[[1]]),
    output_file = selected[[2]]
  )
}

# Apply the selected Tongren glycaemia definition in one shared place so that
# content 1 and outcome-specific content 2 sensitivity panels cannot drift.
apply_tongren_glycemia_state_definition <- function(data, config) {
  specification <- selected_glycemia_state_definition(config)
  output <- data.table::copy(data)
  require_columns(
    output, c("patientid", "fpg", "glycemia_state"),
    "Kailuan glycemia-state definition"
  )
  # Accept the legacy label in a previously generated clean RDS, but write IFG
  # everywhere from this point onward. T2DM history/carry-forward remains fixed.
  output[glycemia_state == "Prediabetes", glycemia_state := "IFG"]
  output[, glycemia_state_single_fpg := data.table::fcase(
    glycemia_state == "T2DM", "T2DM",
    !is.na(fpg) & fpg >= specification$single_visit_ifg_low & fpg < 7.0, "IFG",
    !is.na(fpg), "Normoglycemia",
    default = NA_character_
  )]

  if (!isTRUE(specification$requires_confirmation)) {
    output[, glycemia_state := glycemia_state_single_fpg]
    data.table::setattr(output, "glycemia_state_definition_key", specification$key)
    data.table::setattr(output, "glycemia_state_definition_label", specification$label)
    return(output)
  }

  # Confirmation is assessed across consecutive evaluable glycaemic visits;
  # intervening visits with missing glycaemia neither confirm nor break a run.
  output[, .glycemia_row_id := .I]
  confirmed_rows <- output[!is.na(glycemia_state_single_fpg), {
    is_ifg <- glycemia_state_single_fpg == "IFG"
    adjacent_ifg <-
      data.table::shift(is_ifg, fill = FALSE) |
      data.table::shift(is_ifg, type = "lead", fill = FALSE)
    .(row_id = .glycemia_row_id[is_ifg & adjacent_ifg])
  }, by = patientid]$row_id
  output[, glycemia_state := data.table::fcase(
    glycemia_state_single_fpg == "T2DM", "T2DM",
    glycemia_state_single_fpg %in% c("Normoglycemia", "IFG"),
      "Normoglycemia",
    default = NA_character_
  )]
  if (length(confirmed_rows)) output[confirmed_rows, glycemia_state := "IFG"]
  output[, .glycemia_row_id := NULL]
  data.table::setattr(output, "glycemia_state_definition_key", specification$key)
  data.table::setattr(output, "glycemia_state_definition_label", specification$label)
  output
}

filter_calendar_sensitivity_visits <- function(data, start_date) {
  require_columns(data, "exam_date", "calendar-period sensitivity data")
  start_date <- as.Date(start_date)
  if (length(start_date) != 1L || is.na(start_date)) {
    stop("calendar sensitivity start_date must be one valid date.")
  }
  output <- data.table::copy(data)[!is.na(exam_date) & exam_date >= start_date]

  data.table::setattr(output, "calendar_sensitivity_start_date", as.character(start_date))
  output
}

analysis_worker_count <- function(
  configured = "auto", tasks = Inf, reserve_cores = 1L,
  auto_max_cores = Inf, environment_variable = "TONGREN_NCORES"
) {
  logical_cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
  physical_cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (!is.finite(logical_cores) || logical_cores < 1L) logical_cores <- 1L
  task_limit <- if (length(tasks) == 1L && is.finite(tasks) && tasks >= 1) {
    as.integer(tasks)
  } else {
    as.integer(logical_cores)
  }
  if (!is.finite(physical_cores) || physical_cores < 1L) {
    physical_cores <- logical_cores
  }
  quota_cores <- if (requireNamespace("parallelly", quietly = TRUE)) {
    suppressWarnings(parallelly::availableCores())
  } else {
    logical_cores
  }
  quota_cores <- max(1L, as.integer(quota_cores[1]))
  env_value <- Sys.getenv(environment_variable, unset = "")
  requested <- if (nzchar(env_value)) env_value else configured
  if (length(requested) == 1L && !is.na(requested) &&
      !identical(tolower(as.character(requested)), "auto")) {
    requested <- suppressWarnings(as.integer(requested))
    if (!is.finite(requested) || requested < 1L) {
      stop(environment_variable, " / configured core count must be a positive integer or 'auto'.")
    }
    return(max(1L, min(requested, logical_cores, quota_cores, task_limit)))
  }
  auto_max_cores <- suppressWarnings(as.numeric(auto_max_cores))
  if (length(auto_max_cores) != 1L || is.na(auto_max_cores) || auto_max_cores < 1) {
    stop("auto_max_cores must be a positive number or Inf.")
  }
  load_average <- tryCatch({
    if (file.exists("/proc/loadavg")) {
      as.numeric(strsplit(readLines("/proc/loadavg", n = 1L), "[[:space:]]+")[[1]][1])
    } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
      raw_load <- system2("sysctl", c("-n", "vm.loadavg"), stdout = TRUE, stderr = FALSE)
      values <- regmatches(raw_load, gregexpr("[0-9]+[.][0-9]+", raw_load))[[1]]
      as.numeric(values[1])
    } else {
      NA_real_
    }
  }, error = function(error) NA_real_)
  idle_capacity <- if (is.finite(load_average)) {
    max(1L, floor(logical_cores - load_average))
  } else {
    logical_cores
  }
  safe_capacity <- max(1L, min(
    quota_cores,
    max(1L, physical_cores - as.integer(reserve_cores)),
    idle_capacity,
    auto_max_cores,
    task_limit
  ))
  as.integer(safe_capacity)
}

analysis_lapply <- function(X, FUN, workers = 1L, ...) {
  workers <- min(as.integer(workers), length(X))
  if (.Platform$OS.type != "unix" || workers <= 1L) {
    return(lapply(X, FUN, ...))
  }
  output <- parallel::mclapply(
    X, FUN, ..., mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE,
    mc.allow.recursive = TRUE
  )
  failed <- vapply(output, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("Parallel analysis worker failed: ", as.character(output[[which(failed)[1]]]))
  }
  output
}

analysis_flag <- function(environment_variable, default = TRUE) {
  stopifnot(length(environment_variable) == 1L, nzchar(environment_variable))
  value <- trimws(tolower(Sys.getenv(environment_variable, unset = "")))
  if (!nzchar(value)) return(isTRUE(default))
  if (value %in% c("true", "1", "yes", "on")) return(TRUE)
  if (value %in% c("false", "0", "no", "off")) return(FALSE)
  stop(
    environment_variable,
    " must be one of true/false, 1/0, yes/no, or on/off."
  )
}

configure_report_run <- function(config, analysis_id, input_files = character()) {
  if (!requireNamespace("knitr", quietly = TRUE)) stop("knitr is required.")
  safe_id <- gsub("[^A-Za-z0-9_-]", "_", analysis_id)
  scratch_path <- file.path(config$paths$cache_dir, "scratch", safe_id, "")
  dir.create(scratch_path, recursive = TRUE, showWarnings = FALSE)
  knitr::opts_chunk$set(
    cache = FALSE, autodep = FALSE, cache.lazy = FALSE
  )
  scratch_path
}

selected_ckd_endpoint <- function(config) {
  registry <- config$ckd_endpoint$options
  key <- config$ckd_endpoint$primary_key
  if (is.null(registry) || !length(registry)) {
    stop("CKD endpoint registry is empty in analysis_config.R.")
  }
  require_choice(key, names(registry), "ckd_endpoint$primary_key")
  specification <- registry[[key]]
  specification$key <- key
  specification
}

apply_ckd_analysis_aliases <- function(data, config) {
  specification <- selected_ckd_endpoint(config)
  source_columns <- unlist(specification[c(
    "event_column", "absorbed_column", "observed_column", "single_visit_column"
  )], use.names = FALSE)
  require_columns(data, source_columns, paste0("CKD endpoint '", specification$key, "'"))
  output <- data.table::copy(data)
  output[, `:=`(
    ckd_analysis_event = get(specification$event_column) %in% TRUE,
    ckd_analysis_absorbed = get(specification$absorbed_column) %in% TRUE,
    ckd_analysis_state_observed = get(specification$observed_column) %in% TRUE,
    ckd_analysis_single_visit = get(specification$single_visit_column)
  )]
  data.table::setattr(output, "ckd_endpoint_key", specification$key)
  data.table::setattr(output, "ckd_endpoint_label", specification$label)
  output
}

ckd_endpoint_registry_table <- function(config) {
  selected <- selected_ckd_endpoint(config)
  data.table::rbindlist(lapply(names(config$ckd_endpoint$options), function(key) {
    item <- config$ckd_endpoint$options[[key]]
    data.table::data.table(
      endpoint_key = key,
      definition = item$label,
      analytic_role = if (identical(key, selected$key)) "Primary" else if (
        key %in% config$ckd_endpoint$sensitivity_keys
      ) "Sensitivity" else "Historical definition; not run",
      requires_two_abnormal_assessments = isTRUE(
        item$requires_two_abnormal_assessments
      )
    )
  }))
}

assert_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Missing required R packages: ", paste(missing, collapse = ", "),
      ". Install them before running; scripts never install packages automatically."
    )
  }
  invisible(TRUE)
}

require_columns <- function(data, columns, context = "data") {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(context, " is missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

# During the HSI terminology correction, previously saved derived RDS files may
# still carry the three-letter legacy prefix. Rename those columns in memory so
# the formal 02--05 code can cold-start from the existing 01 product; a future
# 01 render writes the corrected names directly. Numerical values are untouched.
normalize_hsi_column_names <- function(data) {
  output <- data.table::copy(data)
  legacy_prefix <- intToUtf8(c(102L, 115L, 105L))
  legacy_names <- names(output)[grepl(legacy_prefix, names(output), fixed = TRUE)]
  if (!length(legacy_names)) return(output)
  corrected_names <- gsub(legacy_prefix, "hsi", legacy_names, fixed = TRUE)
  collisions <- corrected_names[
    corrected_names %in% setdiff(names(output), legacy_names)
  ]
  if (length(collisions)) {
    stop(
      "Cannot normalize legacy HSI column names because corrected columns already exist: ",
      paste(unique(collisions), collapse = ", ")
    )
  }
  data.table::setnames(output, legacy_names, corrected_names)
  output
}

require_confirmed_value <- function(value, label) {
  unresolved <- length(value) == 0 || all(is.na(value)) ||
    (is.character(value) && all(!nzchar(value)))
  if (unresolved) stop("Technical decision not confirmed: ", label)
  invisible(TRUE)
}

require_choice <- function(value, choices, label) {
  require_confirmed_value(value, label)
  if (length(value) != 1 || !value %in% choices) {
    stop(label, " must be one of: ", paste(choices, collapse = ", "))
  }
  invisible(TRUE)
}

ensure_result_dirs <- function(config) {
  reports_root <- if (!is.null(config$paths$reports_dir)) {
    config$paths$reports_dir
  } else {
    file.path(config$paths$results_dir, "reports")
  }
  paths <- c(
    config$paths$derived_dir,
    file.path(config$paths$results_dir, "tables"),
    file.path(config$paths$results_dir, "figures"),
    file.path(config$paths$cache_dir, "models"),
    reports_root
  )
  vapply(paths, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE)
  invisible(paths)
}

model_timeperiod_levels <- function(cutpoints) {
  gsub(" ", "", levels(cut(0, breaks = c(-Inf, cutpoints, Inf), right = FALSE)), fixed = TRUE)
}

model_timeperiod_labels <- function(cutpoints) {
  paste(model_timeperiod_levels(cutpoints), "years")
}

model_period_label <- function(period, cutpoints) {
  values <- model_timeperiod_labels(cutpoints)
  names(values) <- model_timeperiod_levels(cutpoints)
  unname(ifelse(period %in% names(values), values[period], period))
}

model_period_colors <- function(cutpoints) {
  stats::setNames(c(grDevices::colorRampPalette(c("#315A7D", "#C06C3E"))(
    length(cutpoints) + 1L), "#315A7D"), c(model_timeperiod_labels(cutpoints), "All follow-up"))
}

validate_exact_death_observations <- function(panel) {
  if (anyNA(panel$state) || anyNA(panel$obstype) ||
      any(!panel$obstype %in% c(1L, 3L)) ||
      any(panel$state == 5L & panel$obstype != 3L) ||
      any(panel$obstype == 3L & panel$state != 5L)) {
    stop("S5 death must use exact time (obstype=3); S1-S4 visits remain panel observations (obstype=1).")
  }
  invisible(TRUE)
}

# A death counts only while the person is still under follow-up: no later than
# death_grace_years after the last valid examination and no later than followup_end.
# Later deaths are loss to follow-up and the person is censored at that examination.
death_within_followup <- function(exam_date, death_date, config) {
  end <- config$definitions$followup_end
  grace <- config$definitions$death_grace_years
  stopifnot(inherits(end, "Date"), length(end) == 1L, !is.na(end), length(grace) == 1L, is.finite(grace), grace > 0)
  !is.na(death_date) & death_date > exam_date & death_date <= end &
    as.numeric(death_date - exam_date) <= grace * 365.25
}

append_exact_death_rows <- function(panel, config) {
  if (!isTRUE(config$definitions$supports_death) || !nrow(panel)) return(panel)
  require_columns(panel, "death_date", "Kailuan death registry")
  chronology <- panel[, .(death_date = death_date[1], last_exam_date = max(exam_date),
    death_dates = data.table::uniqueN(death_date, na.rm = TRUE)), by = patientid]
  if (any(chronology$death_dates > 1L) ||
      any(chronology$death_date <= chronology$last_exam_date, na.rm = TRUE)) {
    stop("Death date must be unique within person and later than the last clinical examination.")
  }
  data.table::setorder(panel, patientid, exam_date)
  deaths <- panel[, if (!any(state == 4L) &&
    death_within_followup(exam_date[.N], death_date[.N], config)) .SD[.N] else .SD[0], by = patientid]
  if (nrow(deaths)) {
    deaths[, `:=`(exam_date = death_date, state = 5L, obstype = 3L)]
    panel <- data.table::rbindlist(list(panel, deaths), fill = TRUE)
  }
  data.table::setorder(panel, patientid, exam_date, obstype)
  panel
}

STATE_LEVELS <- c("Normoglycemia", "IFG", "T2DM", "CKD", "Death")

make_qmatrix <- function(
  include_q13 = TRUE, include_death = TRUE, initial_intensity = 0.05
) {
  states <- if (isTRUE(include_death)) STATE_LEVELS else STATE_LEVELS[1:4]
  q <- matrix(0, nrow = length(states), ncol = length(states),
              dimnames = list(states, states))
  allowed <- rbind(c(1, 2), c(1, 4), c(2, 1), c(2, 3), c(2, 4), c(3, 4))
  if (isTRUE(include_death)) {
    allowed <- rbind(allowed, c(1, 5), c(2, 5), c(3, 5))
  }
  if (isTRUE(include_q13)) allowed <- rbind(c(1, 3), allowed)
  q[allowed] <- initial_intensity
  q
}

allowed_transition_names <- function(qmatrix) {
  which(qmatrix != 0 & row(qmatrix) != col(qmatrix), arr.ind = TRUE) |>
    apply(1, function(index) paste(index, collapse = "-"))
}

# Presentation helpers never change fitting arguments or model definitions.
project_labs <- function(...) {
  arguments <- list(...)
  for (key in intersect(names(arguments), c("title", "subtitle", "caption"))) {
    if (is.character(arguments[[key]]) && length(arguments[[key]]) == 1L) {
      arguments[[key]] <- wrap_plot_labels(arguments[[key]],
        width = if (key == "title") 65L else 90L)
    }
  }
  do.call(ggplot2::labs, arguments)
}

format_effect_number <- function(x) {
  out <- sprintf("%.2f", x)
  scientific <- is.finite(x) & x != 0 & (abs(x) >= 1000 | abs(x) < 0.01)
  out[scientific] <- formatC(x[scientific], format = "e", digits = 1)
  out[!is.finite(x)] <- "NE"
  out
}

format_hr_cell <- function(hr, lower, upper, significant = FALSE) {
  paste0(format_effect_number(hr), ifelse(significant, "*", ""), "\n[",
         format_effect_number(lower), ", ", format_effect_number(upper), "]")
}

theme_project <- function() {
  ggplot2::theme_minimal(base_size = 11.5, base_family = "Arial") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", color = "#19324A", size = 14),
      plot.subtitle = ggplot2::element_text(color = "#526778", size = 10.5,
                                           margin = ggplot2::margin(b = 9)),
      axis.title = ggplot2::element_text(color = "#344A5E"),
      axis.text = ggplot2::element_text(color = "#405465"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#E8EDF1", linewidth = 0.35),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(12, 16, 10, 12)
    )
}

PROJECT_COLORS <- c(
  navy = "#274C6B", blue = "#4E79A7", teal = "#3F8C8E",
  amber = "#D89C3D", vermilion = "#C65D3B", green = "#5B8E55",
  slate = "#6B7C8A", pale = "#EEF3F6"
)

html_table <- function(data, caption, digits = 3, height = "520px") {
  if (!requireNamespace("kableExtra", quietly = TRUE)) {
    return(knitr::kable(data, caption = caption, digits = digits))
  }
  table <- knitr::kable(
    data, format = "html", caption = caption, digits = digits,
    escape = TRUE, align = "l"
  ) |>
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = TRUE, position = "left", font_size = 12
    ) |>
    kableExtra::row_spec(0, bold = TRUE, color = "white", background = "#274C6B")
  kableExtra::scroll_box(table, width = "100%", height = height, fixed_thead = TRUE)
}

commit_output_file <- function(temporary, destination, rename_file = file.rename) {
  if (nzchar(Sys.getenv("KL_PID"))) {
    marker <- Sys.getenv("KL_STAGE_MARKER", "../process_cx8/.active_stage.txt")
    owner <- if (file.exists(marker)) readLines(marker, warn = FALSE) else character()
    token <- Sys.getenv("KL_STAGE_TOKEN")
    if (!paste0("pid=", Sys.getenv("KL_PID")) %in% owner ||
        (nzchar(token) && !paste0("token=", token) %in% owner))
      stop("The parent stage no longer owns this checkpoint.")
  }
  # Windows cannot always rename over an existing destination. Keep a recoverable
  # same-directory backup until the new complete file is committed.
  if (suppressWarnings(rename_file(temporary, destination))) return(invisible(destination))
  if (!file.exists(destination)) stop("Could not commit output file: ", destination)
  backup <- paste0(destination, ".klprevious")
  if (file.exists(backup) && unlink(backup) != 0L) stop("Cannot release previous complete output: ",backup)
  if (!suppressWarnings(rename_file(destination, backup))) {
    stop("Could not move the previous output (possibly open in another application): ", destination)
  }
  if (!suppressWarnings(rename_file(temporary, destination))) {
    restored <- suppressWarnings(rename_file(backup, destination))
    stop("Could not replace output: ", destination,
      if (restored) "; previous complete file restored." else paste0("; previous complete file retained at ", backup))
  }
  unlink(backup)
  invisible(destination)
}

save_csv_utf8 <- function(data, path) {
  temporary <- tempfile("write-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  data.table::fwrite(data, temporary, bom = TRUE, na = "")
  commit_output_file(temporary, path)
  invisible(path)
}

# Keep the last complete file available to readers if serialization fails or
# the writer is interrupted. The temporary file must be on the same filesystem.
save_rds_atomic <- function(object, file, ...) {
  if (inherits(object, "msm")) object <- compact_msm_for_storage(object)
  temporary <- tempfile("write-", tmpdir = dirname(file))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary, ...)
  commit_output_file(temporary, file)
  invisible(file)
}

cohort_path <- function(config,kind,endpoint=config$ckd_endpoint$primary_key) {
  file.path(config$paths$work_root,"data",config$exposure,config$glycemia_state$primary_key,
            endpoint,paste0(kind,".rds"))
}
content1_handoff_paths <- function(config) {
  c(
    panel = cohort_path(config,"content1"),
    model = file.path(config$paths$cache_dir, "models", "content1_msm_fit.rds"),
    structure = file.path(config$paths$cache_dir, "models",
                          "content1_selected_time_structure.rds")
  )
}

validate_content1_handoff <- function(config, expected_run_id = "") {
  fail <- function(reason) stop("Content-1 prerequisites are invalid: ", reason, ". Run 03 first.")
  paths <- content1_handoff_paths(config)
  if (!all(file.exists(paths))) fail("a required panel, model, or time-structure file is missing")
  panel <- readRDS(paths[["panel"]])
  if (!identical(attr(panel, "ckd_endpoint_key"), config$ckd_endpoint$primary_key) ||
      !identical(attr(panel, "glycemia_state_definition_key"),
                 config$glycemia_state$primary_key)) {
    fail("the panel definition does not match the current configuration")
  }
  rm(panel)
  fit <- readRDS(paths[["model"]])
  structure <- readRDS(paths[["structure"]])
  key <- attr(fit, "analysis_fingerprint")
  if (!msm_fit_passes_gate(fit)) fail("03 has no accepted joint numerical assessment")
  if (is.null(key) || !cache_has_fingerprint(structure, key))
    fail("the time-structure record and the accepted 03 model come from different fits")
  expected <- if (length(fit$pci)) "Piecewise-constant" else "Time-homogeneous"
  if (!identical(structure$selected_structure[1], expected) ||
      (length(fit$pci) && !identical(as.numeric(fit$pci), as.numeric(config$model$pci_cutpoints_years))))
    fail("the recorded time structure or cutpoints do not match the accepted 03 model")
  invisible(paths)
}

content2_fit_failure_message <- function(diagnostics) {
  reasons <- if ("failure_reason" %in% names(diagnostics)) {
    unique(stats::na.omit(as.character(diagnostics$failure_reason)))
  } else character()
  reasons <- reasons[nzchar(reasons)]
  paste0(
    "Content-2 model selection failed. ",
    if (length(reasons)) paste0("Candidate execution errors: ",
      paste(head(reasons, 5L), collapse = " | "), ". ") else "",
    if (!length(reasons)) {
      "No eligible fit passed the joint numerical acceptance gate. "
    } else "",
    "See content2[_binary]_optimizer_consistency.csv for each analysis panel and candidate."
  )
}

flatten_msm_tables <- function(x, item_name = "item") {
  data.table::rbindlist(lapply(names(x), function(name) {
    table <- data.table::as.data.table(x[[name]], keep.rownames = "transition")
    table[, (item_name) := name]
    data.table::setcolorder(table, c(item_name, "transition"))
    table
  }), fill = TRUE)
}

# 肾状态未知但糖代谢状态已知时，保留访视时间并把观测编码为粗化状态：
# 91={S1,S4}、92={S2,S4}、93={S3,S4}。这不是新增生物学状态。
msm_renal_censor_specification <- function() {
  list(
    codes = c(91L, 92L, 93L),
    states = list(c(1L, 4L), c(2L, 4L), c(3L, 4L))
  )
}

object_md5 <- function(object) {
  path <- tempfile("analysis-object-", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  # data.table can add a secondary index when rendering a figure. An index
  # changes neither participant order nor any model column.
  canonical <- function(x) {
    if (is.data.frame(x)) return(setNames(lapply(x, identity), names(x)))
    if (is.list(x) && !is.object(x) && !is.pairlist(x)) {
      for (i in seq_along(x)) if (is.list(x[[i]])) x[i] <- list(canonical(x[[i]]))
    }
    x
  }
  saveRDS(canonical(object), path, version = 2)
  unname(tools::md5sum(path))
}

analysis_fingerprint <- function(files, configuration, packages = character()) {
  files <- normalizePath(files, winslash = "/", mustWork = TRUE)
  package_versions <- stats::setNames(vapply(packages, function(package) {
    as.character(utils::packageVersion(package))
  }, character(1)), packages)
  payload <- list(
    file_md5 = unname(tools::md5sum(files)),
    file_names = basename(files),
    configuration = configuration,
    R = R.version.string,
    package_versions = package_versions
  )
  object_md5(payload)
}

cache_has_fingerprint <- function(object, fingerprint) {
  !is.null(object) && identical(attr(object, "analysis_fingerprint"), fingerprint)
}

stamp_analysis_fingerprint <- function(object, fingerprint) {
  attr(object, "analysis_fingerprint") <- fingerprint
  object
}

# 模型公式及 terms 的环境可能捕获整个拟合工作区；保存时只保留列名公式。
# 数值参数、优化器结果、数据和模型属性均保留，不改变拟合或诊断。
compact_msm_for_storage <- function(model) {
  stopifnot(inherits(model, "msm"))
  compact <- function(x) {
    attributes_x <- attributes(x)
    if (!is.null(attributes_x)) for (name in names(attributes_x)) {
      attributes_x[[name]] <- if (identical(name, ".Environment")) {
        baseenv()
      } else compact(attributes_x[[name]])
    }
    if (is.call(x)) x <- as.call(lapply(as.list(x), compact))
    else if (is.pairlist(x)) x <- as.pairlist(lapply(x, compact))
    else if (is.list(x)) for (i in seq_along(x)) x[i] <- list(compact(x[[i]]))
    attributes(x) <- attributes_x
    x
  }
  compact(model)
}

# 仅文件不存在时返回 NULL；读取失败必须显式报告，避免误触发重复拟合。
read_model_cache <- function(path) {
  if (!file.exists(path)) return(NULL)
  cached <- readRDS(path)
  if (inherits(cached, "msm")) compact_msm_for_storage(cached) else cached
}

msm_numerical_diagnostics <- function(fit, model_label = "model") {
  if (is.null(fit)) {
    return(data.table::data.table(
      model = model_label, optimizer_code = NA_integer_, optimizer_converged = FALSE,
      positive_definite_Hessian = FALSE, max_abs_gradient = NA_real_,
      Hessian_min_eigenvalue = NA_real_, Hessian_condition_number = NA_real_
    ))
  }
  eigenvalues <- tryCatch(
    eigen(fit$opt$hessian, symmetric = TRUE, only.values = TRUE)$values,
    error = function(error) numeric()
  )
  positive_eigenvalues <- eigenvalues[is.finite(eigenvalues) & eigenvalues > 0]
  condition_number <- if (length(positive_eigenvalues) == length(eigenvalues) &&
                          length(positive_eigenvalues)) {
    max(positive_eigenvalues) / min(positive_eigenvalues)
  } else {
    Inf
  }
  diagnostics <- data.table::data.table(
    model = model_label,
    optimizer_code = if (!is.null(fit$opt$convergence)) {
      as.integer(fit$opt$convergence)
    } else if (!is.null(fit$opt$code)) {
      as.integer(fit$opt$code)
    } else NA_integer_,
    optimizer_converged = if (!is.null(fit$opt$convergence)) {
      isTRUE(fit$opt$convergence == 0L)
    } else if (!is.null(fit$opt$code)) {
      # nlm codes 1 and 2 indicate its two successful stopping criteria.
      isTRUE(fit$opt$code %in% c(1L, 2L))
    } else FALSE,
    standard_errors_available = isTRUE(fit$foundse),
    positive_definite_Hessian = length(eigenvalues) > 0L &&
      isSymmetric(unname(fit$opt$hessian)) && all(is.finite(eigenvalues) & eigenvalues > 0),
    max_abs_gradient = field_max_abs(fit$deriv),
    Hessian_min_eigenvalue = if (length(eigenvalues)) min(eigenvalues) else NA_real_,
    Hessian_condition_number = condition_number,
    nlm_used_gradient = field_max_abs(fit$opt[["gradient"]])
  )
  for (key in names(attr(fit, "refit_diagnostics"))) {
    data.table::set(diagnostics, j = key, value = attr(fit, "refit_diagnostics")[[key]])
  }
  diagnostics
}

msm_fit_passes_gate <- function(fit) {
  x <- attr(fit, "refit_diagnostics")
  if (!identical(x$gate_version, gate_version()) || !identical(x$accept_se, gate_accept_se())) return(FALSE)
  all(vapply(c("gate_step", "gate_refine", "gate_H", "passed_gate"),
             function(k) isTRUE(x[[k]]), logical(1)))
}

# Display policy only: fitting failures and deliberate skips retain separate audit states.
sensitivity_display_plan <- function(status, available_ids, labels) {
  status <- data.table::copy(status)
  require_columns(status, c("analysis_id", "analysis", "execution_status"), "sensitivity status")
  successful <- status[execution_status == "completed", analysis_id]
  available <- intersect(successful, available_ids)
  ids <- setdiff(available, "primary")
  label_for <- function(keys) {
    value <- unname(labels[keys])
    missing <- is.na(value)
    value[missing] <- status$analysis[match(keys[missing], status$analysis_id)]
    gsub("[\r\n]+", " ", value)
  }
  failed <- status[analysis_id != "primary" & execution_status == "failed", analysis_id]
  skipped <- status[analysis_id != "primary" & startsWith(execution_status, "not_run"), analysis_id]
  unavailable <- setdiff(setdiff(successful, available), "primary")
  notes <- c(
    if (length(failed)) paste0("Fit failed (excluded): ", paste(label_for(failed), collapse = "; "), "."),
    if (length(skipped)) paste0("Not run (excluded): ", paste(label_for(skipped), collapse = "; "), "."),
    if (length(unavailable)) paste0("No estimable effects (excluded): ", paste(label_for(unavailable), collapse = "; "), "."),
    "Blank cells denote unavailable or structurally absent transitions; see the status and coefficient tables."
  )
  list(ids = ids, display_ids = available, n = length(ids),
       mode = if (!length(ids)) "none" else if (length(ids) <= 3L) "forest" else "heatmap",
       caption = paste(notes, collapse = " "))
}


# ---- Content 1: Markov model ----
# Content 1 Markov model functions.
# Sourced by the 03 report; reporting stages remain in the Rmd for auditability.


# Bump this whenever the observation likelihood or the piecewise interval
# construction changes.  In particular, results produced by msm::pci before
# this version are invalid for content 1 because msm's inserted cut-point state
# excludes absorbing S4.
content1_markov_likelihood_version <- function() {
  "content1_interval_censoring_pci_all_S1_S4_v1"
}

content1_piecewise_censor_specification <- function(qmatrix) {
  if (!is.matrix(qmatrix) || nrow(qmatrix) < 4L || nrow(qmatrix) != ncol(qmatrix)) {
    stop("Content-1 piecewise models require a square Q matrix containing S1-S4.")
  }
  renal_censor <- msm_renal_censor_specification()
  # Use a code outside both biological-state and renal-censor ranges.  The
  # cut-point is an algebraic split of an interval, not an observed event, so
  # its compatible set is S1-S4 (including absorbing CKD).
  cutpoint_code <- as.integer(max(c(renal_censor$codes, nrow(qmatrix))) * 2L)
  if (cutpoint_code %in% c(seq_len(nrow(qmatrix)), renal_censor$codes)) {
    stop("Could not construct a unique content-1 cut-point censor code.")
  }
  list(
    codes = c(renal_censor$codes, cutpoint_code),
    states = c(renal_censor$states, list(1:4)),
    cutpoint_code = cutpoint_code
  )
}

validate_content1_interval_observation_contract <- function(panel) {
  required <- c("state", "obstype")
  if (length(missing <- setdiff(required, names(panel)))) {
    stop("Content-1 interval-observation contract is missing: ",
         paste(missing, collapse = ", "))
  }
  if (any(panel$obstype == 2L, na.rm = TRUE)) {
    stop(
      "Content 1 forbids obstype=2: IFG, T2DM, and CKD occurrence times are",
      " interval-censored between panel visits."
    )
  }
  clinical_or_partial <- panel$state %in% c(1:4, 91L, 92L, 93L)
  if (any(clinical_or_partial & (is.na(panel$obstype) | panel$obstype != 1L))) {
    stop(
      "All content-1 S1-S4 and renal partial-observation rows must use obstype=1;",
      " CKD is not an exact death-like transition."
    )
  }
  validate_exact_death_observations(panel)
  invisible(TRUE)
}

content1_expand_piecewise_panel <- function(panel, qmatrix, pci_cutpoints) {
  if (!data.table::is.data.table(panel)) panel <- data.table::as.data.table(panel)
  required <- c("patientid", "time_years", "state", "obstype")
  if (length(missing <- setdiff(required, names(panel)))) {
    stop("Content-1 panel is missing: ", paste(missing, collapse = ", "))
  }
  validate_content1_interval_observation_contract(panel)
  if (!is.numeric(pci_cutpoints) || !length(pci_cutpoints) ||
      any(!is.finite(pci_cutpoints)) || any(pci_cutpoints <= 0) ||
      is.unsorted(pci_cutpoints, strictly = TRUE)) {
    stop("pci_cutpoints must be finite, positive, and strictly increasing.")
  }
  if (anyDuplicated(panel[, .(patientid, time_years)])) {
    stop("Content-1 piecewise expansion requires unique subject-time rows.")
  }

  expanded <- data.table::copy(panel)
  expanded[, content1_pci_inserted := FALSE]
  subject_ranges <- expanded[, .(
    minimum_time = min(time_years), maximum_time = max(time_years)
  ), by = patientid]
  candidates <- subject_ranges[, .(
    cutpoint_time = as.numeric(pci_cutpoints)
  ), by = .(patientid, minimum_time, maximum_time)][
    cutpoint_time > minimum_time & cutpoint_time < maximum_time
  ]
  if (nrow(candidates)) {
    existing <- expanded[, .(patientid, cutpoint_time = time_years)]
    candidates <- candidates[!existing, on = .(patientid, cutpoint_time)]
  }

  censor_spec <- content1_piecewise_censor_specification(qmatrix)
  if (nrow(candidates)) {
    # Carry forward non-model columns exactly as msm::pci does.  The model only
    # uses timeperiod here, but LOCF keeps the expanded panel safe for audits.
    data.table::setorder(expanded, patientid, time_years)
    inserted <- expanded[
      candidates,
      on = .(patientid, time_years <= cutpoint_time),
      mult = "last", nomatch = 0L
    ]
    if (nrow(inserted) != nrow(candidates)) {
      stop("Failed to create one content-1 cut-point row per crossing interval.")
    }
    inserted[, `:=`(
      state = censor_spec$cutpoint_code,
      obstype = 1L,
      content1_pci_inserted = TRUE
    )]
    inserted <- inserted[, names(expanded), with = FALSE]
    expanded <- data.table::rbindlist(list(expanded, inserted), use.names = TRUE)
  }

  data.table::setorder(expanded, patientid, time_years, content1_pci_inserted)
  if (anyDuplicated(expanded[, .(patientid, time_years)])) {
    stop("Piecewise expansion created duplicate subject-time rows.")
  }
  timeperiod <- cut(
    expanded$time_years, breaks = c(-Inf, pci_cutpoints, Inf), right = FALSE
  )
  levels(timeperiod) <- gsub(" ", "", levels(timeperiod), fixed = TRUE)
  expanded[, timeperiod := timeperiod]
  validate_content1_interval_observation_contract(expanded)

  list(
    data = expanded,
    censor_spec = censor_spec,
    covariates = stats::as.formula("~ timeperiod"),
    pci_cutpoints = as.numeric(pci_cutpoints)
  )
}

content1_model_input <- function(panel, qmatrix, pci_cutpoints = NULL) {
  validate_content1_interval_observation_contract(panel)
  if (is.null(pci_cutpoints)) {
    return(list(
      data = panel,
      censor_spec = msm_renal_censor_specification(),
      covariates = NULL,
      pci_cutpoints = NULL
    ))
  }
  content1_expand_piecewise_panel(panel, qmatrix, pci_cutpoints)
}

finalize_content1_markov_fit <- function(fit, model_input) {
  stopifnot(inherits(fit, "msm"))
  attr(fit, "content1_markov_likelihood_version") <-
    content1_markov_likelihood_version()
  fit$call$covariates <- model_input$covariates
  fit$call$censor <- model_input$censor_spec$codes
  fit$call$censor.states <- model_input$censor_spec$states
  fit$call$pci <- NULL
  if (!is.null(model_input$pci_cutpoints)) {
    fit$call$covariates <- stats::as.formula("~ timeperiod")
    fit$pci <- model_input$pci_cutpoints
    attr(fit, "content1_piecewise_cutpoint_code") <-
      model_input$censor_spec$cutpoint_code
    attr(fit, "content1_piecewise_cutpoint_states") <- 1:4
    # msm's occupancy helpers use this internal marker to remove algebraic
    # pci rows before constructing Viterbi-derived occupancy curves.
    for (slot in intersect(c("data", "msmdata"), names(fit))) {
      if (!is.null(fit[[slot]]$mf)) {
        fit[[slot]]$mf[["(pci.imp)"]] <- as.integer(
          fit[[slot]]$mf[["(state)"]] == model_input$censor_spec$cutpoint_code
        )
      }
    }
  }
  compact_msm_for_storage(fit)
}

content1_fit_uses_current_likelihood <- function(fit, piecewise = !is.null(fit$pci)) {
  if (is.null(fit) || !inherits(fit, "msm") ||
      !identical(
        attr(fit, "content1_markov_likelihood_version"),
        content1_markov_likelihood_version()
      )) return(FALSE)
  if (!isTRUE(piecewise)) return(TRUE)
  cutpoint_code <- attr(fit, "content1_piecewise_cutpoint_code")
  states_list <- fit$cmodel$states_list
  !is.null(cutpoint_code) && as.character(cutpoint_code) %in% names(states_list) &&
    identical(as.integer(states_list[[as.character(cutpoint_code)]]), 1:4) &&
    identical(as.integer(attr(fit, "content1_piecewise_cutpoint_states")), 1:4)
}

content1_censor_mapping_table <- function(fit) {
  if (is.null(fit$cmodel$states_list) || !length(fit$cmodel$states_list)) {
    return(data.table::data.table())
  }
  data.table::rbindlist(lapply(names(fit$cmodel$states_list), function(code) {
    states <- as.integer(fit$cmodel$states_list[[code]])
    data.table::data.table(
      observed_code = as.integer(code),
      compatible_states = paste0("S", states, collapse = ","),
      includes_S4 = 4L %in% states,
      mapping_role = if (identical(
        as.integer(code), attr(fit, "content1_piecewise_cutpoint_code")
      )) "piecewise_cutpoint_all_states" else "renal_partial_observation"
    )
  }))
}

content1_direct_skeleton_pearson <- function(
  fit, panel, timegroups = 4L, intervalgroups = 4L
) {
  stopifnot(inherits(fit, "msm"))
  nstates <- fit$qmodel$nstates
  direct <- data.table::copy(panel[state %in% seq_len(nstates)])
  data.table::setorder(direct, patientid, time_years)
  direct[, `:=`(
    previous_state = data.table::shift(state),
    previous_time = data.table::shift(time_years)
  ), by = patientid]
  intervals <- direct[!is.na(previous_state)]
  intervals[, interval_years := time_years - previous_time]
  if (!nrow(intervals) || any(intervals$interval_years <= 0)) {
    stop("Direct-observation skeleton contains no valid positive-length intervals.")
  }

  quantile_group <- function(values, requested_groups) {
    requested_groups <- max(1L, min(as.integer(requested_groups), length(unique(values))))
    breaks <- unique(as.numeric(stats::quantile(
      values, probs = seq(0, 1, length.out = requested_groups + 1L),
      na.rm = TRUE, names = FALSE
    )))
    if (length(breaks) < 2L) return(factor(rep("1", length(values))))
    breaks[1] <- -Inf
    breaks[length(breaks)] <- Inf
    cut(values, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  }
  intervals[, time_group := factor(quantile_group(time_years, timegroups))]
  intervals[, interval_group := factor(quantile_group(
    interval_years, intervalgroups
  )), by = time_group]

  if (is.null(fit$pci)) {
    intervals[, probability_signature := sprintf("%.12f", interval_years)]
  } else {
    boundaries <- c(-Inf, fit$pci, Inf)
    segment_durations <- vapply(seq_len(length(boundaries) - 1L), function(index) {
      pmax(
        0,
        pmin(intervals$time_years, boundaries[index + 1L]) -
          pmax(intervals$previous_time, boundaries[index])
      )
    }, numeric(nrow(intervals)))
    intervals[, probability_signature := apply(
      round(segment_durations, 12L), 1L, paste, collapse = "/"
    )]
  }
  probability_keys <- intervals[
    !duplicated(probability_signature),
    .(probability_signature, previous_time, interval_years)
  ]
  probability_rows <- lapply(seq_len(nrow(probability_keys)), function(index) {
    key <- probability_keys[index]
    probability <- msm::pmatrix.msm(
      fit, t = key$interval_years, t1 = key$previous_time
    )
    class(probability) <- "matrix"
    data.table::data.table(
      probability_signature = key$probability_signature,
      previous_state = rep(seq_len(nstates), each = nstates),
      state = rep(seq_len(nstates), times = nstates),
      probability = as.numeric(t(probability))
    )
  })
  probability_lookup <- data.table::rbindlist(probability_rows)
  interval_ids <- intervals[, .(
    interval_id = .I, patientid, previous_time, time_years, interval_years,
    probability_signature,
    previous_state, observed_state = state, time_group, interval_group
  )]
  expanded <- merge(
    interval_ids, probability_lookup,
    by = c("probability_signature", "previous_state"),
    allow.cartesian = TRUE, sort = FALSE
  )
  expanded[, observed := as.integer(state == observed_state)]
  local <- expanded[, .(
    observed = sum(observed), expected = sum(probability)
  ), by = .(previous_state, state, time_group, interval_group)]
  local[, `:=`(
    from_state = paste0("S", previous_state),
    to_state = paste0("S", state),
    signed_pearson_component = data.table::fifelse(
      expected > sqrt(.Machine$double.eps),
      sign(observed - expected) * (observed - expected)^2 / expected,
      NA_real_
    )
  )]
  data.table::setcolorder(local, c(
    "from_state", "to_state", "time_group", "interval_group",
    "observed", "expected", "signed_pearson_component",
    "previous_state", "state"
  ))
  summary <- data.table::data.table(
    pearson_statistic = sum(abs(local$signed_pearson_component), na.rm = TRUE),
    assessed_intervals = nrow(intervals),
    coarsened_visits_excluded = panel[state %in% c(91L, 92L, 93L), .N],
    diagnostic_scope = paste(
      "Directly observed state skeleton only; expected probabilities use the",
      "fitted piecewise transition matrix across each complete interval"
    ),
    interpretation = paste(
      "Descriptive Pearson discrepancy without an omnibus p-value; within-subject",
      "dependence and excluded partial observations preclude a complete-model GOF claim"
    )
  )
  # Display metadata only: report the observed time range within the existing groups.
  time_group_ranges <- intervals[, .(minimum_year = min(time_years),
    maximum_year = max(time_years)), by = time_group]
  list(summary = summary, local = local, time_group_ranges = time_group_ranges)
}

apply_content1_glycemia_state_definition <- function(data, config) {
  apply_tongren_glycemia_state_definition(data, config)
}

empty_multistate_panel <- function(data) {
  empty <- data[0]
  empty[, `:=`(baseline_date=as.Date(character()), state=integer(),
    first_ckd_date=as.Date(character()), obstype=integer(), time_years=numeric())]
  empty
}

build_content1_panel <- function(data, config) {
  data <- data.table::copy(data[exam_date <= config$definitions$followup_end])
  data.table::setorder(data, patientid, exam_date)
  # 肾状态未知但糖代谢状态已知时保留访视，并用 91/92/93 表示
  # {当前糖代谢状态, CKD} 的粗化状态；这些编码不是新增生物学状态。
  data[, valid_followup_state := ckd_analysis_absorbed %in% TRUE |
    !is.na(glycemia_state)]
  data[, valid_baseline_visit := age >= config$definitions$adult_age_min &
    !ckd_analysis_absorbed & ckd_analysis_single_visit == FALSE &
    !is.na(glycemia_state) & !is.na(liver_status)]
  data[, later_valid_visit := rev(cummax(rev(data.table::shift(
    valid_followup_state, type = "lead", fill = FALSE
  )))) > 0, by = patientid]
  if (isTRUE(config$definitions$supports_death)) {
    require_columns(data, "death_date", "Kailuan clean data")
    data[, later_valid_visit := later_valid_visit | death_within_followup(exam_date, death_date, config)]
  }
  baselines <- data[
    valid_baseline_visit & later_valid_visit,
    .(baseline_date = exam_date[1]), by = patientid
  ]
  if (!nrow(baselines)) return(empty_multistate_panel(data))
  panel <- merge(data, baselines, by = "patientid")
  panel <- panel[exam_date >= baseline_date & valid_followup_state]
  panel[, state := data.table::fcase(
    ckd_analysis_absorbed %in% TRUE, 4L,
    !ckd_analysis_state_observed & glycemia_state == "Normoglycemia", 91L,
    !ckd_analysis_state_observed & glycemia_state == "IFG", 92L,
    !ckd_analysis_state_observed & glycemia_state == "T2DM", 93L,
    glycemia_state == "Normoglycemia", 1L,
    glycemia_state == "IFG", 2L,
    glycemia_state == "T2DM", 3L,
    default = NA_integer_
  )]
  panel[, first_ckd_date := if (any(state == 4L)) min(exam_date[state == 4L]) else as.Date(NA),
        by = patientid]
  panel <- panel[is.na(first_ckd_date) | exam_date <= first_ckd_date]
  panel[, obstype := 1L]

  panel <- append_exact_death_rows(panel, config)
  data.table::setorder(panel, patientid, exam_date, obstype)
  if (panel[, anyDuplicated(exam_date), by = patientid][V1 > 0, .N] > 0) {
    stop("Tied state/death times found; resolve exact-date ordering before model fitting.")
  }
  panel[, time_years := as.numeric(exam_date - baseline_date) / 365.25]
  panel <- panel[, if (.N >= 2) .SD, by = patientid]
  panel[, state := as.integer(state)]
  validate_content1_interval_observation_contract(panel)
  panel
}

plot_transition_structure <- function(
  qmatrix, edge_labels = NULL,
  title = "Kailuan transition model with competing mortality",
  subtitle = paste(
    "Continuous-time multistate Markov model with interval censoring;",
    "same-state observations are retained and S4 is absorbing"
  )
) {
  if (!nrow(qmatrix) %in% c(4L, 5L)) stop("The diagram requires four clinical states and optional S5 death.")
  nodes <- data.table::data.table(
    state = 1:4,
    x = c(0.55, 2.00, 3.45, 2.00),
    y = c(1.25, 1.25, 1.25, 0.15),
    label = c("S1\nNormoglycemia", "S2\nIFG", "S3\nT2DM", "S4\nCKD"),
    fill = c("#E8F1F8", "#FFF2D7", "#E6F1E2", "#F8E3E0"),
    border = c("#3D6F96", "#C98620", "#4F8248", "#B84B35")
  )
  if (nrow(qmatrix) == 5L) nodes <- data.table::rbindlist(list(nodes,
    data.table::data.table(state = 5L, x = 2, y = 2.8, label = "S5\nDeath",
      fill = "#ECE8F1", border = "#695478")))
  nodes[, `:=`(xmin = x - 0.48, xmax = x + 0.48, ymin = y - 0.21, ymax = y + 0.21)]
  edges <- data.table::data.table(
    transition = c("q12", "q21", "q13", "q23", "q14", "q24", "q34"),
    x = c(1.03, 1.52, 0.84, 2.49, 0.80, 2.00, 3.20),
    y = c(1.36, 1.14, 1.46, 1.25, 1.03, 1.03, 1.03),
    xend = c(1.52, 1.03, 3.16, 3.01, 1.65, 2.00, 2.35),
    yend = c(1.36, 1.14, 1.46, 1.25, 0.37, 0.37, 0.37),
    label_x = c(1.27, 1.27, 2.00, 2.75, 1.13, 2.14, 2.87),
    label_y = c(1.49, 1.01, 1.96, 1.38, 0.73, 0.70, 0.73),
    curved = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    edge_class = c(rep("Glycemic transition", 4), rep("CKD transition", 3))
  )
  if (nrow(qmatrix) == 5L) edges <- data.table::rbindlist(list(edges,
    data.table::data.table(transition = c("q15", "q25", "q35"),
      x = c(0.65, 2, 3.35), y = c(1.48, 1.48, 1.48),
      xend = c(1.6, 2, 2.4), yend = rep(2.56, 3),
      label_x = c(0.9, 2.14, 3.1), label_y = c(2.14, 2.27, 2.14),
      curved = FALSE, edge_class = "Death transition")))
  allowed <- gsub("-", "", allowed_transition_names(qmatrix), fixed = TRUE)
  edges <- edges[gsub("q", "", transition, fixed = TRUE) %chin% allowed]
  edges[, display_label := transition]
  if (!is.null(edge_labels)) {
    supplied <- edge_labels[edges$transition]
    edges[!is.na(supplied), display_label := supplied[!is.na(supplied)]]
  }
  arrow_style <- grid::arrow(length = grid::unit(0.16, "inches"), type = "open")
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges[curved == FALSE],
      ggplot2::aes(x, y, xend = xend, yend = yend, color = edge_class),
      linewidth = 0.85, arrow = arrow_style, lineend = "round", show.legend = FALSE
    ) +
    ggplot2::geom_curve(
      data = edges[curved == TRUE],
      ggplot2::aes(x, y, xend = xend, yend = yend),
      curvature = -0.40, linewidth = 0.75, linetype = "22", color = "#516474",
      arrow = arrow_style, lineend = "round", show.legend = FALSE
    ) +
    ggplot2::geom_rect(
      data = nodes,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                   fill = fill, color = border),
      linewidth = 0.85, show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = nodes, ggplot2::aes(x, y, label = label),
      lineheight = 1.10, size = 3.7, color = "#172B3A", fontface = "bold"
    ) +
    ggplot2::geom_label(
      data = edges,
      ggplot2::aes(label_x, label_y, label = display_label),
      size = if (is.null(edge_labels)) 3.3 else 2.75,
      lineheight = 1.05, label.size = 0, label.padding = grid::unit(0.12, "lines"),
      fill = "white", color = "#243746"
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_color_manual(values = c(
      "Glycemic transition" = "#405F77", "CKD transition" = "#B9573D",
      "Death transition" = "#695478", "#695478" = "#695478",
      "#3D6F96" = "#3D6F96", "#C98620" = "#C98620",
      "#4F8248" = "#4F8248", "#B84B35" = "#B84B35"
    ), guide = "none") +
    ggplot2::coord_cartesian(xlim = c(0, 4), ylim = c(-0.15, if (nrow(qmatrix) == 5L) 3.12 else 2.18), clip = "off") +
    project_labs(title = title, subtitle = subtitle) +
    theme_project() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.position = "none"
    )
}

fit_piecewise_compatible_null <- function(panel, base_fit, pci_cutpoints) {
  # An all-state cut-point row splits an interval without changing a homogeneous likelihood, so the
  # constrained model (no period effect) is the homogeneous fit itself. Confirm this on the split data.
  q <- msm::qmatrix.msm(base_fit, ci = "none")
  model_input <- content1_model_input(panel, q, pci_cutpoints)
  check <- suppressWarnings(msm::msm(
    state ~ time_years, subject = patientid, data = model_input$data,
    qmatrix = q, gen.inits = FALSE, obstype = obstype, exacttimes = FALSE,
    censor = model_input$censor_spec$codes, censor.states = model_input$censor_spec$states,
    covariates = model_input$covariates, center = FALSE, fixedpars = TRUE))
  difference <- abs(check$minus2loglik - base_fit$minus2loglik) / 2
  if (!is.finite(difference) || difference > 1e-4)
    stop("The split representation changed the homogeneous likelihood by ", format(difference), ".")
  base_fit
}

model_comparison <- function(base_fit, pci_null_fit, pci_fit) {
  ll0 <- as.numeric(logLik(pci_null_fit))
  ll1 <- as.numeric(logLik(pci_fit))
  df0 <- attr(logLik(pci_null_fit), "df")
  df1 <- attr(logLik(pci_fit), "df")
  statistic <- 2 * (ll1 - ll0)
  if (!is.finite(statistic) || statistic < -1e-6) {
    stop("Piecewise model has lower likelihood than its pci-compatible nested null.")
  }
  statistic <- max(0, statistic)
  data.table::data.table(
    model = c("Time-homogeneous (pci-compatible null)", "Piecewise-constant"),
    log_likelihood = c(ll0, ll1),
    parameters = c(df0, df1),
    AIC = c(-2 * ll0 + 2 * df0, AIC(pci_fit)),
    LRT_chisq = c(NA_real_, statistic),
    LRT_df = c(NA_integer_, df1 - df0),
    LRT_p = c(NA_real_, stats::pchisq(statistic, df1 - df0, lower.tail = FALSE)),
    raw_non_pci_homogeneous_log_likelihood = c(
      as.numeric(logLik(base_fit)), NA_real_
    ),
    homogeneous_likelihood_split_difference = c(
      ll0 - as.numeric(logLik(base_fit)), NA_real_
    ),
    likelihood_comparison_note = paste(
      "Intervals crossing a cut point are split by an all-state {S1,S2,S3,S4}",
      "observation; LRT and AIC compare nested models in that representation"
    )
  )
}

msm_estimate_matrix_long <- function(object) {
  indices <- which(matrix(TRUE, nrow(object$estimates), ncol(object$estimates)), arr.ind = TRUE)
  data.table::data.table(
    from_state = rownames(object$estimates)[indices[, 1]],
    to_state = colnames(object$estimates)[indices[, 2]],
    estimate = object$estimates[indices],
    lower_95 = object$L[indices],
    upper_95 = object$U[indices]
  )
}

# msm (1.8.2 and 1.9) supports named optimizer adapters. Delegate to its original nlm
# implementation, retaining the likelihood, analytic gradient and Hessian.
msm.optim.fieldnlm <- function(..., field_path=NULL, field_key=NULL) {
  stock <- getFromNamespace("msm.optim.nlm","msm")
  if (is.null(field_path)) return(stock(...))
  stopifnot(is.character(field_key),length(field_key)==1L,nzchar(field_key))
  scope <- new.env(parent=environment(stock))
  scope$nlm <- function(f,p,...) {
    best <- list(key=field_key,loss=Inf,par=p)
    if (file.exists(field_path)) {
      saved <- readRDS(field_path)
      if (identical(saved$key,field_key) && identical(length(saved$par),length(p)) &&
          all(is.finite(saved$par)) && is.finite(saved$loss)) {
        best <- saved
        p <- best$par
        message("Resuming nlm from saved parameters: ", basename(field_path))
      }
    }
    saved_loss <- best$loss
    last <- proc.time()[["elapsed"]]
    objective <- function(par) {
      value <- f(par)
      if (is.finite(value) && value < best$loss) best <<- list(key=field_key,loss=as.numeric(value),par=par)
      now <- proc.time()[["elapsed"]]
      if (now-last >= getOption("kailuan.fit_save_seconds",300) && best$loss < saved_loss) {
        save_rds_atomic(best,field_path)
        last <<- now
        saved_loss <<- best$loss
      }
      value
    }
    stats::nlm(objective,p,...)
  }
  environment(stock) <- scope
  stock(...)
}

retry_step_limited_fit <- function(fit_step) {
  freeze_call <- function(m) {
    m$call$opt.method <- "nlm"
    m$call$field_key <- m$call$field_path <- NULL
    m
  }
  fitted <- freeze_call(fit_step(1))
  fitted$call$stepmax <- 1
  if (identical(as.integer(fitted$opt$code), 5L)) {
    second <- tryCatch(freeze_call(fit_step(4)), error = function(e) if (field_memory_failure(conditionMessage(e))) stop(e))
    first_pd <- isTRUE(msm_numerical_diagnostics(fitted)$positive_definite_Hessian)
    second_pd <- !is.null(second) && isTRUE(msm_numerical_diagnostics(second)$positive_definite_Hessian)
    if (!is.null(second) && ((second_pd && !first_pd) ||
        (second_pd == first_pd && second$minus2loglik < fitted$minus2loglik))) {
      second$call$stepmax <- 4
      return(second)
    }
  }
  fitted
}

# The renderer and Windows PSOCK workers run from the code directory.
source(file.path(find_project_root(), "em_initial.R"), local = TRUE, encoding = "UTF-8")
source(file.path(find_project_root(), "matrix_refit.R"), local = TRUE, encoding = "UTF-8")
source(file.path(find_project_root(), "fit_gate.R"), local = TRUE, encoding = "UTF-8")
source(file.path(find_project_root(), "fast_score.R"), local = TRUE, encoding = "UTF-8")
field_configure_score(load_analysis_config()$kailuan$USE_NUMERICAL_GRADIENT)
field_configure_accept(load_analysis_config()$kailuan$ACCEPT_SE)
# msm 1.8.2 differentiates P(t) with an unscaled 20-term Taylor series whenever Q has repeated
# eigenvalues (here: absorbing CKD and death), so analytic gradients fail for long gaps (msm #136).
if (utils::packageVersion("msm") < "1.9")
  stop("This bundle requires msm >= 1.9. Start it with START_ANALYSIS.cmd, which installs the bundled msm 1.9.")

field_initial_candidates <- function(panel, qmatrix, config) {
  # A fully cached serial run also needs the registered msm S3 methods.
  loadNamespace("msm")
  pattern <- (qmatrix > 0 & row(qmatrix) != col(qmatrix)) * 1
  em <- tryCatch(em_start_for_panel(panel, pattern,
    file.path(config$paths$cache_dir, "initial_values", Sys.getenv("KAILUAN_STAGE", "single"))), error = identity)
  list(msm_auto = pattern, em5 = em)
}

field_start_q <- function(starts, method) {
  q <- starts[[method]]
  if (inherits(q, "error")) stop(conditionMessage(q))
  q
}

# One nlm fit from the em5 start, saved without the numerical audit. The cut-point comparison and the
# main analysis use the same file, so the chosen cut point is not fitted twice.
content1_raw_fit <- function(model_input, pci_cutpoints, start_q, directory) {
  censor_spec <- model_input$censor_spec
  key <- object_md5(list("content1_raw_em5_v1", content1_markov_likelihood_version(),
    as.character(utils::packageVersion("msm")), getOption("kailuan.gradient_mode"),
    object_md5(model_input$data), start_q, pci_cutpoints))
  path <- file.path(directory, paste0("raw_", key, ".rds"))
  saved <- read_model_cache(path)
  if (!is.null(saved)) return(saved)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  fit <- retry_step_limited_fit(function(limit) msm::msm(
    state ~ time_years, subject = patientid, data = model_input$data,
    qmatrix = start_q, gen.inits = FALSE, obstype = obstype,
    exacttimes = FALSE, censor = censor_spec$codes,
    censor.states = censor_spec$states, covariates = model_input$covariates,
    center = FALSE, use.deriv = TRUE, gradtol = 1e-8, steptol = 1e-8,
    opt.method = "fieldnlm", field_path = paste0(path, ".partial.rds"),
    field_key = key, iterlim = 10000, stepmax = limit, print.level = 0
  ))
  if (!identical(unname(fit$qmodel$imatrix > 0), unname(start_q > 0 & row(start_q) != col(start_q))))
    stop("msm initialization changed the allowed transitions.")
  fit$call$gen.inits <- FALSE
  fit$call$qmatrix <- msm::qmatrix.msm(fit, covariates = 0, ci = "none")
  fit <- finalize_content1_markov_fit(fit, model_input)
  save_rds_atomic(fit, path, compress = "gzip")
  unlink(paste0(path, ".partial.rds"))
  fit
}

# The raw fit with its numerical audit (curvature, Newton step, restart, numerical derivatives). Saved
# once: the comparison of cut points accepts every candidate, and the main analysis reads the result.
content1_audited_fit <- function(model_input, pci_cutpoints, start_q, directory) {
  key <- object_md5(list("content1_audited_em5_v1", gate_version(), content1_markov_likelihood_version(),
    as.character(utils::packageVersion("msm")), getOption("kailuan.gradient_mode"),
    object_md5(model_input$data), start_q, pci_cutpoints))
  path <- file.path(directory, paste0("audited_", key, ".rds"))
  saved <- read_model_cache(path)
  if (!is.null(saved)) return(gate_refresh(saved, "nlm"))
  fit <- field_record_fit(content1_raw_fit(model_input, pci_cutpoints, start_q, directory), "nlm", "fresh")
  # An audit cut short by the time limit is a failure of this run, not a property of the fit.
  if (any(grepl("time limit", unlist(attr(fit, "refit_diagnostics")[c("gate_error", "gate_note")])))) stop("reached elapsed time limit during the audit")
  save_rds_atomic(fit, path, compress = "gzip")
  fit
}

prepare_content1_candidates <- function(
  panel, qmatrix, pci_cutpoints, config, label, starts, fit_only = FALSE
) {
  model_input <- content1_model_input(panel, qmatrix, pci_cutpoints)
  censor_spec <- model_input$censor_spec
  # Only the fitting columns are needed on each Windows worker.
  keep <- intersect(c("patientid", "time_years", "state", "obstype", "timeperiod"), names(model_input$data))
  model_input$data <- data.table::as.data.table(model_input$data)[, ..keep]
  attempt_grid <- field_candidate_grid(config)
  candidate_signature <- object_md5(list(
    likelihood_version = content1_markov_likelihood_version(),
    scientific_version = config$model$scientific_cache_version,
    msm_version = as.character(utils::packageVersion("msm")),
    function_code = paste(deparse(body(prepare_content1_candidates)), collapse = "\n"),
    expanded_panel_hash = object_md5(model_input$data),
    qmatrix = qmatrix, pci_cutpoints = pci_cutpoints, label = label,
    initialization = config$model$initialization_methods,
    routes = attempt_grid, gradient_mode = getOption("kailuan.gradient_mode"),
    fit_gate = gate_version()
  ))
  candidate_directory <- file.path(
    RUN_SCRATCH_PATH, "fit_candidates", candidate_signature
  )
  dir.create(candidate_directory, recursive = TRUE, showWarnings = FALSE)
  raw_directory <- file.path(config$paths$work_root, "raw_fits")
  attempt_worker <- function(attempt_index) {
    method <- attempt_grid$initial_method[attempt_index]
    if (fit_only) return(tryCatch({
      # A candidate that cannot be fitted in reasonable time is recorded as failed.
      setTimeLimit(elapsed = 3600 * (if (is.null(config$kailuan$SPLIT_MAX_HOURS)) 4 else config$kailuan$SPLIT_MAX_HOURS), transient = TRUE)
      on.exit(setTimeLimit(), add = TRUE)
      fit <- content1_audited_fit(model_input, pci_cutpoints, field_start_q(starts, method), raw_directory)
      d <- msm_numerical_diagnostics(fit, label)
      gate <- attr(fit, "refit_diagnostics")
      d[, accepted := isTRUE(gate$gate_H && gate$gate_step && gate$gate_refine)]
      d[, `:=`(cut_years = if (is.null(pci_cutpoints)) NA_real_ else pci_cutpoints[1L],
        log_likelihood = as.numeric(logLik(fit)), parameters = attr(logLik(fit), "df"), AIC = AIC(fit), error = "")]
      d
    }, error = function(e) data.table::data.table(model = label,
      cut_years = if (is.null(pci_cutpoints)) NA_real_ else pci_cutpoints[1L], log_likelihood = NA_real_, error = conditionMessage(e))))
    optimizer <- attempt_grid$optimizer[attempt_index]
    candidate_slug <- paste(
      gsub("[^A-Za-z0-9]+", "_", label), optimizer,
      method, sep = "_"
    )
    candidate_path <- file.path(candidate_directory, paste0(candidate_slug, ".rds"))
    cached_candidate <- read_model_cache(candidate_path)
    if (!is.null(cached_candidate) && (!identical(attr(cached_candidate, "refit_diagnostics")$gate_version, gate_version()) ||
        !content1_fit_uses_current_likelihood(cached_candidate, piecewise = !is.null(pci_cutpoints)))) {
      cached_candidate <- NULL
    }
    reused_candidate <- !is.null(cached_candidate)
    if (reused_candidate) {
      judged <- gate_refresh(cached_candidate, optimizer)
      if (!identical(attr(judged, "refit_diagnostics"), attr(cached_candidate, "refit_diagnostics")))
        save_rds_atomic(judged, candidate_path, compress = "gzip")
      cached_candidate <- judged
    }
    fit <- if (!is.null(cached_candidate)) cached_candidate else tryCatch({
      content1_audited_fit(model_input, pci_cutpoints, field_start_q(starts, method), raw_directory)
    }, error = identity)
    if (!inherits(fit, "error") && !reused_candidate) {
      save_rds_atomic(fit, candidate_path, compress = "gzip")
      unlink(paste0(candidate_path, ".partial.rds"))
    }
    diagnostics <- if (inherits(fit, "error")) {
      msm_numerical_diagnostics(NULL, label)
    } else {
      msm_numerical_diagnostics(fit, label)
    }
    diagnostics[, `:=`(
      initial_method = method,
      reused_candidate = reused_candidate,
      optimizer = attempt_grid$optimizer[attempt_index],
      gradient_mode = getOption("kailuan.gradient_mode"),
      log_likelihood = if (inherits(fit, "error")) NA_real_ else as.numeric(logLik(fit)),
      worker_pid = Sys.getpid(),
      error = if (inherits(fit, "error")) conditionMessage(fit) else ""
    )]
    diagnostics[, passed_gate := FALSE]
    if (!inherits(fit, "error"))
      diagnostics <- add_initial_rates(diagnostics, fit)
    list(
      fit_path = if (inherits(fit, "error")) NA_character_ else candidate_path,
      diagnostics = diagnostics,
      log_likelihood = if (inherits(fit, "error")) NA_real_ else as.numeric(logLik(fit))
    )
  }
  run <- field_worker_function(attempt_worker)
  lapply(seq_len(nrow(attempt_grid)), function(i) list(run = run, index = i))
}

add_initial_rates <- function(diagnostics, fit) {
  cells <- which(fit$qmodel$imatrix > 0, arr.ind = TRUE)
  q <- attr(fit, "strict_initial_q")
  rates <- if (is.null(q)) fit$qmodel$qmatrix[cells] else q[cells]
  for (i in seq_along(rates)) {
    name <- paste0("initial_q", cells[i,1], cells[i,2])
    data.table::set(diagnostics, j = name, value = rates[i])
  }
  diagnostics
}

run_content1_job <- function(job) job$run(job$index)
environment(run_content1_job) <- baseenv()

select_content1_candidate <- function(attempts, config, label, diagnostics_slug) {
  diagnostics <- data.table::rbindlist(lapply(attempts, `[[`, "diagnostics"), fill = TRUE)
  if (is.null(diagnostics_slug)) {
    diagnostics_slug <- if (grepl("Time-homogeneous", label, fixed = TRUE)) {
      "content1_time_homogeneous_multistart.csv"
    } else {
      "content1_piecewise_multistart.csv"
    }
  }
  paths <- vapply(attempts, `[[`, character(1), "fit_path")
  diagnostics <- gate_group(diagnostics, paths)
  # 即使所有候选都失败，也要先保留逐初值、逐优化器诊断。
  save_csv_utf8(diagnostics, file.path(
    config$paths$results_dir, "tables", diagnostics_slug
  ))
  eligible <- which(diagnostics$passed_gate)
  if (!length(eligible)) {
    stop(errorCondition(paste(label, "failed the joint numerical acceptance gate at every start."),
                        class = "no_accepted_fit"))
  }
  best_index <- eligible[which.max(vapply(attempts[eligible], function(attempt) {
    attempt$log_likelihood
  }, numeric(1)))]
  eligible_loglik <- vapply(attempts[eligible], function(attempt) {
    attempt$log_likelihood
  }, numeric(1))
  diagnostics[, multistart_loglik_consistent :=
    diff(range(eligible_loglik, na.rm = TRUE)) <= config$model$loglik_multistart_tolerance]
  diagnostics[, passing_loglik_range := diff(range(eligible_loglik))]
  diagnostics[, selected := seq_len(.N) == best_index]
  save_csv_utf8(diagnostics, file.path(config$paths$results_dir, "tables", diagnostics_slug))
  best_fit <- readRDS(attempts[[best_index]]$fit_path)
  list(fit = gate_stamp(best_fit, diagnostics[best_index]), diagnostics = diagnostics)
}

# The same queue runs one structure for sensitivities or both for the primary fit.
# Each worker receives only the panel for its assigned job.
run_content1_candidates <- function(panel, qmatrix, cuts, labels, config,
                                    diagnostics = rep(list(NULL), length(cuts)), extra_jobs = list()) {
  starts <- field_initial_candidates(panel, qmatrix, config)
  plans <- lapply(seq_along(cuts), function(i)
    prepare_content1_candidates(panel, qmatrix, cuts[[i]], config, labels[i], starts))
  # Extra jobs only fill the candidate cache for later sections; their results are read there.
  jobs <- c(do.call(c, plans), extra_jobs)
  workers <- analysis_worker_count(config$model$sensitivity_parallel_cores, length(jobs),
    reserve_cores = config$model$parallel_reserve_cores,
    auto_max_cores = config$model$parallel_auto_max_cores)
  results <- field_parallel(jobs, run_content1_job, workers)
  groups <- split(results[seq_len(sum(lengths(plans)))], rep(seq_along(plans), lengths(plans)))
  lapply(seq_along(groups), function(i)
    tryCatch(select_content1_candidate(groups[[i]], config, labels[i], diagnostics[[i]]),
             error = identity))
}

# q13 at the chosen time model: the models with and without q13 are always compared (split_stage.R)
# before contents 2 may start.
content1_q13_jobs <- function(config, pci_cutpoints, panel) {
  # With q13 fixed at zero (chosen automatically), section 7 reports the model that estimates q13.
  if (isTRUE(selected_glycemia_state_definition(config)$include_q13) || isTRUE(config$model$choice_filled)) return(list())
  tryCatch({
    q <- make_qmatrix(include_q13 = TRUE, include_death = config$definitions$supports_death)
    prepare_content1_candidates(panel, q, pci_cutpoints, config,
      paste(if (is.null(pci_cutpoints)) "Time-homogeneous" else "Piecewise-constant", "q13 estimated audit"),
      field_initial_candidates(panel, q, config))
  }, error = function(e) list())
}

# Compare q13 = 0 with q13 estimated under the chosen time model. zero and estimated are audited fits or errors.
content1_q13_compare <- function(zero, estimated, cut) {
  models <- list(zero = zero, estimated = estimated)
  accepted <- vapply(models, function(m) { x <- if (!inherits(m, "error")) attr(m, "refit_diagnostics")
    isTRUE(x$gate_H) && isTRUE(x$gate_step) && isTRUE(x$gate_refine) }, logical(1))
  value <- function(f) vapply(models, function(m) if (inherits(m, "error")) NA_real_ else f(m), numeric(1))
  ll <- value(function(m) as.numeric(logLik(m)))
  aic <- value(AIC)
  q <- rep(NA_real_, 6L)
  if (accepted[["estimated"]]) q <- unlist(lapply(if (is.null(cut)) list(NULL) else model_timeperiod_levels(cut), function(p) {
    x <- if (is.null(p)) msm::qmatrix.msm(estimated) else msm::qmatrix.msm(estimated, covariates = list(timeperiod = p))
    c(x$estimates[1, 3], x$L[1, 3], x$U[1, 3])
  }))[1:6]
  change <- NA_real_
  if (all(accepted)) {
    p5 <- lapply(models, function(m) { x <- msm::pmatrix.msm(m, t = 5, t1 = 0); class(x) <- "matrix"; x })
    change <- max(abs(p5$estimated - p5$zero))
  }
  rates <- q[c(1, if (is.null(cut)) NULL else 4)]
  include <- if (all(accepted)) aic[["estimated"]] <= aic[["zero"]] - 2 && all(rates > 1e-6) else
    if (accepted[["zero"]]) FALSE else NA
  list(include = include, table = data.table::data.table(time_model = if (is.null(cut)) "homogeneous" else paste(cut, "years"),
    q13 = c("fixed at zero", "estimated"), accepted = unname(accepted), log_likelihood = unname(ll), AIC = unname(aic), delta_AIC = unname(aic - aic[["zero"]]),
    q13_period1 = c(0, q[1]), period1_lower = c(NA, q[2]), period1_upper = c(NA, q[3]), q13_period2 = c(0, q[4]), period2_lower = c(NA, q[5]),
    period2_upper = c(NA, q[6]), five_year_probability_max_change = c(0, change), chosen = c(identical(include, FALSE), identical(include, TRUE)),
    error = vapply(models, function(m) if (inherits(m, "error")) conditionMessage(m) else "", character(1))))
}

# Fitted in parallel as soon as 04 and 04B have been released.
content1_sensitivity_jobs <- function(config, pci_cutpoints) {
  scenarios <- lapply(config$ckd_endpoint$sensitivity_keys, function(k)
    list(id = paste0("ckd_", k), endpoint = k, glycemia = config$glycemia_state$primary_key))
  if ("ada_single_fpg" %in% config$glycemia_state$sensitivity_keys)
    scenarios <- c(scenarios, list(list(id = "ifg56", endpoint = config$ckd_endpoint$reference_primary_key, glycemia = "ada_single_fpg")))
  do.call(c, lapply(scenarios, function(x) tryCatch({
    cfg <- config
    cfg$ckd_endpoint$primary_key <- x$endpoint
    cfg$glycemia_state$primary_key <- x$glycemia
    panel <- readRDS(cohort_path(cfg, "content1"))
    q <- make_qmatrix(selected_glycemia_state_definition(cfg)$include_q13, include_death = cfg$definitions$supports_death)
    jobs <- prepare_content1_candidates(panel, q, pci_cutpoints, config, paste("Content-1 sensitivity", x$id),
      field_initial_candidates(panel, q, config))
    lapply(jobs, function(job) {
      job$output <- list(stem = paste0("content1_sensitivity_", x$id),
        config = list(paths = list(results_dir = config$paths$results_dir),
          model = list(primary_times_years = config$model$primary_times_years)))
      job
    })
  }, error = function(e) { message("Sensitivity prefit skipped (", x$id, "): ", conditionMessage(e)); list() })))
}

fit_content1_multistart <- function(panel, qmatrix, pci_cutpoints, config, label,
                                    diagnostics_slug = NULL) {
  result <- run_content1_candidates(panel, qmatrix, list(pci_cutpoints), label, config,
                                    list(diagnostics_slug))[[1L]]
  if (inherits(result, "error")) stop(result)
  result
}

# ---- Content 1: semi-Markov model ----
# Content 1 semi-Markov sensitivity functions.
# Sourced by the 03S report.

CONTENT1_SEMIMARKOV_CODE_VERSION <-
  "content1_semimarkov_phase_censor_baseline_v3"

content1_semimarkov_baseline_strategies <- function() {
  list(
    prevalent_equal_phase_mixture = list(
      key = "prevalent_equal_phase_mixture",
      label = "Prevalent cohort: 50/50 P1/P2 mixture at baseline",
      phase2_probability = 0.50,
      baseline_state_restriction = NULL,
      role = "primary",
      interpretation = paste(
        "Unknown backward recurrence time is represented by a fixed, subject-specific",
        "mixture over the two latent phases conditional on the observed baseline state."
      )
    ),
    prevalent_early_phase_weighted = list(
      key = "prevalent_early_phase_weighted",
      label = "Prevalent cohort sensitivity: 75% P1 / 25% P2",
      phase2_probability = 0.25,
      baseline_state_restriction = NULL,
      role = "baseline-mixture sensitivity",
      interpretation = "Sensitivity analysis favoring the early latent phase at baseline."
    ),
    prevalent_late_phase_weighted = list(
      key = "prevalent_late_phase_weighted",
      label = "Prevalent cohort sensitivity: 25% P1 / 75% P2",
      phase2_probability = 0.75,
      baseline_state_restriction = NULL,
      role = "baseline-mixture sensitivity",
      interpretation = "Sensitivity analysis favoring the late latent phase at baseline."
    ),
    study_entry_phase1_reset = list(
      key = "study_entry_phase1_reset",
      label = "Benchmark only: reset every observed baseline state to P1",
      phase2_probability = 0,
      baseline_state_restriction = NULL,
      role = "clock-reset benchmark",
      interpretation = paste(
        "Defines study entry, rather than biological entry into the observed state, as",
        "time zero. This reproduces the package default without claiming known duration."
      )
    ),
    baseline_s1_landmark = list(
      key = "baseline_s1_landmark",
      label = "Landmark sensitivity: exact S1 at baseline, P1 clock reset",
      phase2_probability = 0,
      baseline_state_restriction = 1L,
      role = "restricted-cohort sensitivity",
      interpretation = paste(
        "Excludes baseline S2/S3 and coarse renal baseline observations. The S1 clock",
        "starts at cohort entry, so this is a landmark estimand, not recovered prior duration."
      )
    )
  )
}

resolve_content1_semimarkov_baseline_strategy <- function(strategy) {
  strategies <- content1_semimarkov_baseline_strategies()
  if (is.character(strategy) && length(strategy) == 1L) {
    if (!strategy %in% names(strategies)) stop(
      "Unknown semi-Markov baseline strategy: ", strategy
    )
    return(strategies[[strategy]])
  }
  if (!is.list(strategy) || is.null(strategy$key) ||
      is.null(strategy$phase2_probability)) stop(
    "baseline_strategy must be a named strategy key or a resolved strategy list."
  )
  probability <- as.numeric(strategy$phase2_probability)
  if (length(probability) != 1L || !is.finite(probability) ||
      probability < 0 || probability > 1) stop(
    "phase2_probability must be a scalar in [0, 1]."
  )
  strategy
}

make_semimarkov_state_space <- function(qmatrix, phase_states) {
  if (!is.matrix(qmatrix) || nrow(qmatrix) != ncol(qmatrix) ||
      nrow(qmatrix) < 2L) stop("qmatrix must be a square matrix with at least two states.")
  original_nstates <- nrow(qmatrix)
  phase_states <- sort(unique(as.integer(phase_states)))
  if (!length(phase_states) || anyNA(phase_states) ||
      any(!phase_states %in% seq_len(original_nstates))) stop(
    "phase_states must contain valid original-state indices."
  )
  off_diagonal_allowed <- qmatrix != 0 & row(qmatrix) != col(qmatrix)
  absorbing_original <- which(rowSums(off_diagonal_allowed) == 0L)
  if (any(phase_states %in% absorbing_original)) stop(
    "Absorbing states cannot be expanded as semi-Markov phase states."
  )
  repetitions <- rep.int(1L, original_nstates)
  repetitions[phase_states] <- 2L
  expanded_to_original <- rep(seq_len(original_nstates), repetitions)
  original_to_expanded <- lapply(seq_len(original_nstates), function(state) {
    which(expanded_to_original == state)
  })
  names(original_to_expanded) <- as.character(seq_len(original_nstates))
  original_labels <- rownames(qmatrix)
  if (is.null(original_labels)) original_labels <- paste0("State ", seq_len(original_nstates))
  expanded_labels <- unlist(lapply(seq_len(original_nstates), function(state) {
    if (state %in% phase_states) {
      paste0(original_labels[state], " [P", 1:2, "]")
    } else original_labels[state]
  }), use.names = FALSE)

  renal_censor_original <- msm_renal_censor_specification()
  if (any(!unlist(renal_censor_original$states) %in% seq_len(original_nstates))) stop(
    "The renal coarse-state specification is incompatible with qmatrix."
  )
  renal_censor_expanded <- list(
    codes = as.integer(renal_censor_original$codes),
    states = lapply(renal_censor_original$states, function(states) {
      as.integer(unlist(original_to_expanded[as.character(states)], use.names = FALSE))
    })
  )
  if (any(renal_censor_expanded$codes %in% seq_along(expanded_to_original))) stop(
    "Censoring codes collide with the expanded latent-state numbering."
  )
  names(renal_censor_expanded$states) <- as.character(renal_censor_expanded$codes)

  death_original <- which(tolower(original_labels) == "death")
  ckd_original <- which(tolower(original_labels) == "ckd")
  if (length(death_original) > 1L || length(ckd_original) != 1L) stop(
    "qmatrix must contain exactly one CKD state and at most one Death state."
  )
  if (!ckd_original %in% absorbing_original ||
      (length(death_original) && !death_original %in% absorbing_original)) stop(
    "CKD and Death must be absorbing in the original and expanded state spaces."
  )

  list(
    code_version = CONTENT1_SEMIMARKOV_CODE_VERSION,
    original_nstates = original_nstates,
    expanded_nstates = length(expanded_to_original),
    phase_states = phase_states,
    repetitions = repetitions,
    expanded_to_original = as.integer(expanded_to_original),
    original_to_expanded = original_to_expanded,
    original_labels = original_labels,
    expanded_labels = expanded_labels,
    absorbing_original = as.integer(absorbing_original),
    absorbing_expanded = as.integer(unlist(
      original_to_expanded[as.character(absorbing_original)], use.names = FALSE
    )),
    ckd_original = as.integer(ckd_original),
    ckd_expanded = as.integer(original_to_expanded[[as.character(ckd_original)]]),
    death_original = as.integer(death_original),
    death_expanded = if (length(death_original)) {
      as.integer(original_to_expanded[[as.character(death_original)]])
    } else integer(),
    renal_censor_original = renal_censor_original,
    renal_censor_expanded = renal_censor_expanded
  )
}

prepare_semimarkov_panel_for_strategy <- function(panel, baseline_strategy) {
  strategy <- resolve_content1_semimarkov_baseline_strategy(baseline_strategy)
  prepared <- data.table::copy(data.table::as.data.table(panel))
  data.table::setorder(prepared, patientid, time_years, obstype)
  persons_before <- data.table::uniqueN(prepared$patientid)
  observations_before <- nrow(prepared)
  restriction <- strategy$baseline_state_restriction
  if (!is.null(restriction)) {
    baseline <- prepared[, .SD[1L], by = patientid]
    included_ids <- baseline[state %in% as.integer(restriction), patientid]
    prepared <- prepared[patientid %in% included_ids]
  }
  prepared <- prepared[, if (.N >= 2L) .SD, by = patientid]
  data.table::setorder(prepared, patientid, time_years, obstype)
  if (!nrow(prepared)) stop(
    "The baseline strategy retained no subjects with at least two observations: ",
    strategy$key
  )
  list(
    panel = prepared,
    strategy = strategy,
    audit = data.table::data.table(
      baseline_strategy = strategy$key,
      persons_before = persons_before,
      persons_after = data.table::uniqueN(prepared$patientid),
      observations_before = observations_before,
      observations_after = nrow(prepared),
      exact_baseline_state_restriction = if (is.null(restriction)) {
        "none"
      } else paste(restriction, collapse = ","),
      phase2_probability = strategy$phase2_probability
    )
  )
}

assert_semimarkov_panel <- function(panel, state_space) {
  required <- c("patientid", "state", "time_years", "obstype")
  missing_columns <- setdiff(required, names(panel))
  if (length(missing_columns)) stop(
    "semi-Markov panel is missing: ", paste(missing_columns, collapse = ", ")
  )
  ordered <- data.table::copy(data.table::as.data.table(panel))
  data.table::setorder(ordered, patientid, time_years, obstype)
  if (ordered[, any(diff(time_years) <= 0), by = patientid][V1 %in% TRUE, .N]) stop(
    "Within-subject semi-Markov observation times must be strictly increasing."
  )
  if (ordered[, any(.N < 2L), by = patientid][V1 %in% TRUE, .N]) stop(
    "Every semi-Markov subject must contribute at least two observations."
  )
  allowed_observed <- c(
    seq_len(state_space$original_nstates), state_space$renal_censor_expanded$codes
  )
  if (anyNA(ordered$state) || any(!ordered$state %in% allowed_observed)) stop(
    "Observed states contain values outside the original states and renal censor codes."
  )
  if (anyNA(ordered$obstype) || any(!ordered$obstype %in% 1:3)) stop(
    "obstype must be 1, 2 or 3 without missing values."
  )
  if (any(ordered$obstype == 2L)) stop(
    "03S does not treat interval-censored clinical transitions as exact (obstype=2)."
  )
  if (length(state_space$death_original)) {
    if (any(ordered$state == state_space$death_original & ordered$obstype != 3L) ||
        any(ordered$obstype == 3L & ordered$state != state_space$death_original)) stop(
      "Exact-death rows must be the original Death observation code with obstype=3."
    )
  } else if (any(ordered$obstype == 3L)) stop(
    "obstype=3 was found although qmatrix has no Death state."
  )
  invisible(TRUE)
}

make_semimarkov_initial_probabilities <- function(panel, state_space,
                                                   baseline_strategy) {
  strategy <- resolve_content1_semimarkov_baseline_strategy(baseline_strategy)
  assert_semimarkov_panel(panel, state_space)
  ordered <- data.table::copy(data.table::as.data.table(panel))
  data.table::setorder(ordered, patientid, time_years, obstype)
  baseline <- ordered[, .SD[1L], by = patientid]
  probabilities <- matrix(
    0, nrow = nrow(baseline), ncol = state_space$expanded_nstates,
    dimnames = list(as.character(baseline$patientid), state_space$expanded_labels)
  )
  censor_lookup <- stats::setNames(
    state_space$renal_censor_original$states,
    state_space$renal_censor_original$codes
  )
  for (row_index in seq_len(nrow(baseline))) {
    observed_state <- baseline$state[row_index]
    original_states <- if (observed_state <= state_space$original_nstates) {
      as.integer(observed_state)
    } else {
      as.integer(censor_lookup[[as.character(observed_state)]])
    }
    if (!length(original_states)) stop(
      "No original-state support for baseline observation code ", observed_state
    )
    original_weight <- 1 / length(original_states)
    for (original_state in original_states) {
      expanded_states <- state_space$original_to_expanded[[as.character(original_state)]]
      if (original_state %in% state_space$phase_states) {
        probabilities[row_index, expanded_states] <- original_weight *
          c(1 - strategy$phase2_probability, strategy$phase2_probability)
      } else {
        probabilities[row_index, expanded_states] <- original_weight
      }
    }
  }
  if (any(!is.finite(probabilities)) ||
      any(abs(rowSums(probabilities) - 1) > 1e-12)) stop(
    "Invalid subject-specific initial phase probabilities."
  )
  probabilities
}

semimarkov_state_space_audit <- function(qmatrix, phase_states) {
  state_space <- make_semimarkov_state_space(qmatrix, phase_states)
  map_text <- function(states) paste(states, collapse = ",")
  mapping <- data.table::data.table(
    phase_states = paste(state_space$phase_states, collapse = "-"),
    audit_item = c(
      paste0("original_state_", seq_len(state_space$original_nstates)),
      paste0("coarse_code_", state_space$renal_censor_expanded$codes),
      "absorbing_states", "ckd_state", "death_state", "exacttimes"
    ),
    original_numbering = c(
      as.character(seq_len(state_space$original_nstates)),
      vapply(state_space$renal_censor_original$states, map_text, character(1)),
      map_text(state_space$absorbing_original), map_text(state_space$ckd_original),
      if (length(state_space$death_original)) map_text(state_space$death_original) else "none",
      "FALSE"
    ),
    expanded_numbering = c(
      vapply(state_space$original_to_expanded, map_text, character(1)),
      vapply(state_space$renal_censor_expanded$states, map_text, character(1)),
      map_text(state_space$absorbing_expanded), map_text(state_space$ckd_expanded),
      if (length(state_space$death_expanded)) map_text(state_space$death_expanded) else "none",
      "FALSE"
    )
  )
  cutpoint_code <- as.integer(max(c(
    state_space$renal_censor_expanded$codes,state_space$expanded_nstates
  )) * 2L)
  clinical_original_states <- setdiff(
    seq_len(state_space$original_nstates),state_space$death_original
  )
  cutpoint_states <- as.integer(unlist(
    state_space$original_to_expanded[as.character(clinical_original_states)],
    use.names=FALSE
  ))
  data.table::rbindlist(list(mapping,data.table::data.table(
    phase_states=paste(state_space$phase_states,collapse="-"),
    audit_item=paste0("piecewise_cutpoint_code_",cutpoint_code),
    original_numbering=map_text(clinical_original_states),
    expanded_numbering=map_text(cutpoint_states)
  )),use.names=TRUE)
}

make_semimarkov_model_input <- function(panel, qmatrix, phase_states,
                                        pci_cutpoints = NULL) {
  state_space <- make_semimarkov_state_space(qmatrix, phase_states)
  assert_semimarkov_panel(panel, state_space)
  if (is.null(pci_cutpoints)) return(list(
    data = panel,
    censor_specification = state_space$renal_censor_expanded,
    covariates = NULL,
    pci_cutpoints = NULL,
    cutpoint_code = NA_integer_,
    cutpoint_states = integer(),
    state_space = state_space
  ))
  if (!is.numeric(pci_cutpoints) || !length(pci_cutpoints) ||
      any(!is.finite(pci_cutpoints)) || any(pci_cutpoints <= 0) ||
      is.unsorted(pci_cutpoints,strictly=TRUE)) stop(
    "pci_cutpoints must be finite, positive and strictly increasing."
  )
  expanded <- data.table::copy(data.table::as.data.table(panel))
  data.table::setorder(expanded,patientid,time_years,obstype)
  if (anyDuplicated(expanded[, .(patientid,time_years)])) stop(
    "Piecewise semi-Markov expansion requires unique subject-time rows."
  )
  expanded[, content1_semimarkov_pci_inserted := FALSE]
  subject_ranges <- expanded[, .(
    minimum_time=min(time_years),maximum_time=max(time_years)
  ),by=patientid]
  candidates <- subject_ranges[, .(
    cutpoint_time=as.numeric(pci_cutpoints)
  ),by=.(patientid,minimum_time,maximum_time)][
    cutpoint_time > minimum_time & cutpoint_time < maximum_time
  ]
  if (nrow(candidates)) {
    existing <- expanded[, .(patientid,cutpoint_time=time_years)]
    candidates <- candidates[!existing,on=.(patientid,cutpoint_time)]
  }
  cutpoint_code <- as.integer(max(c(
    state_space$renal_censor_expanded$codes,state_space$expanded_nstates
  )) * 2L)
  if (cutpoint_code %in% c(
      seq_len(state_space$expanded_nstates),
      state_space$renal_censor_expanded$codes
    )) stop("Could not construct a unique semi-Markov cutpoint censor code.")
  clinical_original_states <- setdiff(
    seq_len(state_space$original_nstates),state_space$death_original
  )
  cutpoint_states <- as.integer(unlist(
    state_space$original_to_expanded[as.character(clinical_original_states)],
    use.names=FALSE
  ))
  if (!state_space$ckd_expanded %in% cutpoint_states) stop(
    "The piecewise cutpoint state set must include expanded CKD."
  )
  if (nrow(candidates)) {
    inserted <- expanded[
      candidates,on=.(patientid,time_years <= cutpoint_time),
      mult="last",nomatch=0L
    ]
    if (nrow(inserted) != nrow(candidates)) stop(
      "Failed to create one semi-Markov cutpoint row per crossing interval."
    )
    inserted[, `:=`(
      state=cutpoint_code,obstype=1L,
      content1_semimarkov_pci_inserted=TRUE
    )]
    inserted <- inserted[, names(expanded),with=FALSE]
    expanded <- data.table::rbindlist(list(expanded,inserted),use.names=TRUE)
  }
  data.table::setorder(
    expanded,patientid,time_years,content1_semimarkov_pci_inserted
  )
  if (anyDuplicated(expanded[, .(patientid,time_years)])) stop(
    "Piecewise semi-Markov expansion created duplicate subject-time rows."
  )
  timeperiod <- cut(
    expanded$time_years,breaks=c(-Inf,pci_cutpoints,Inf),right=FALSE
  )
  levels(timeperiod) <- gsub(" ","",levels(timeperiod),fixed=TRUE)
  expanded[, timeperiod := timeperiod]
  censor_specification <- list(
    codes=c(state_space$renal_censor_expanded$codes,cutpoint_code),
    states=c(state_space$renal_censor_expanded$states,list(cutpoint_states))
  )
  names(censor_specification$states) <- as.character(
    censor_specification$codes
  )
  list(
    data=expanded,censor_specification=censor_specification,
    covariates=stats::as.formula("~ timeperiod"),
    pci_cutpoints=as.numeric(pci_cutpoints),cutpoint_code=cutpoint_code,
    cutpoint_states=cutpoint_states,state_space=state_space
  )
}

finalize_semimarkov_fit <- function(fit, model_input) {
  stopifnot(inherits(fit,"msm"))
  attr(fit,"content1_semimarkov_code_version") <-
    CONTENT1_SEMIMARKOV_CODE_VERSION
  fit$call$censor <- model_input$censor_specification$codes
  fit$call$censor.states <- model_input$censor_specification$states
  fit$call$pci <- NULL
  if (!is.null(model_input$pci_cutpoints)) {
    fit$call$covariates <- stats::as.formula("~ timeperiod")
    fit$pci <- model_input$pci_cutpoints
    attr(fit,"content1_semimarkov_cutpoint_code") <- model_input$cutpoint_code
    attr(fit,"content1_semimarkov_cutpoint_states") <-
      model_input$cutpoint_states
    for (slot in intersect(c("data","msmdata"),names(fit))) {
      if (!is.null(fit[[slot]]$mf)) fit[[slot]]$mf[["(pci.imp)"]] <- as.integer(
        fit[[slot]]$mf[["(state)"]] == model_input$cutpoint_code
      )
    }
  }
  fit
}

fit_phase_candidate <- function(panel, qmatrix, phase_states, pci, config, label,
                                baseline_strategy =
                                  "prevalent_equal_phase_mixture") {
  strategy <- resolve_content1_semimarkov_baseline_strategy(baseline_strategy)
  state_space <- make_semimarkov_state_space(qmatrix, phase_states)
  assert_semimarkov_panel(panel, state_space)
  initial_probabilities <- make_semimarkov_initial_probabilities(
    panel, state_space, strategy
  )
  model_input <- make_semimarkov_model_input(
    panel,qmatrix,phase_states,pci_cutpoints=pci
  )
  fit_panel <- model_input$data
  censor_specification <- model_input$censor_specification
  attempt_grid <- data.table::CJ(initial_q_scale=config$model$multistart_q_scales,
    optimizer=config$model$optimizer_checks,sorted=FALSE)
  if (!identical(unique(attempt_grid$optimizer), "nlm")) {
    stop("Production semi-Markov multistart must use nlm only.")
  }
  candidate_signature <- object_md5(list(
    function_code=paste(deparse(body(fit_phase_candidate)),collapse="\n"),
    code_version=CONTENT1_SEMIMARKOV_CODE_VERSION,
    qmatrix=qmatrix,phase_states=phase_states,pci=pci,label=label,
    baseline_strategy=strategy,
    expanded_to_original=state_space$expanded_to_original,
    censor_states=censor_specification$states,
    cutpoint_code=model_input$cutpoint_code,
    cutpoint_states=model_input$cutpoint_states,
    q_scales=config$model$multistart_q_scales,
    optimizers=config$model$optimizer_checks,
    fit_gate = "positive_definite_Hessian"))
  candidate_directory <- file.path(RUN_SCRATCH_PATH,"fit_candidates",
    candidate_signature,gsub("[^A-Za-z0-9]+","_",label))
  dir.create(candidate_directory,recursive=TRUE,showWarnings=FALSE)
  attempt_worker <- function(attempt_index) {
    scale <- attempt_grid$initial_q_scale[attempt_index]
    optimizer <- attempt_grid$optimizer[attempt_index]
    candidate_path <- file.path(candidate_directory,paste0(
      optimizer,"_qscale_",gsub("\\.","_",format(scale,trim=TRUE)),".rds"))
    cached_candidate <- read_model_cache(candidate_path)
    fit <- if (!is.null(cached_candidate)) cached_candidate else tryCatch({
      fitted <- msm::msm(
        state~time_years,subject=patientid,data=fit_panel,qmatrix=qmatrix*scale,
        gen.inits=FALSE,obstype=obstype,exacttimes=FALSE,phase.states=phase_states,
        covariates=model_input$covariates,
        censor=censor_specification$codes,censor.states=censor_specification$states,
        initprobs=initial_probabilities,est.initprobs=FALSE,
        center=FALSE,opt.method="nlm",iterlim=3000,stepmax=1,print.level=0
      )
      finalize_semimarkov_fit(fitted,model_input)
    },error=function(e)e)
    if (!inherits(fit,"error") && !file.exists(candidate_path)) {
      save_rds_atomic(fit,candidate_path,compress="gzip")
    }
    diagnostics <- if (inherits(fit,"error")) msm_numerical_diagnostics(NULL,label) else
      msm_numerical_diagnostics(fit,label)
    diagnostics[, `:=`(phase_states=paste(phase_states,collapse=","),
      pci=if (is.null(pci)) "none" else paste(pci,collapse=","), initial_q_scale=scale,
      baseline_strategy=strategy$key,
      baseline_phase2_probability=strategy$phase2_probability,
      expanded_censor_states=paste(vapply(
        censor_specification$states,paste,collapse=",",FUN.VALUE=character(1)
      ),collapse=";"),
      optimizer=optimizer,
      log_likelihood=if (inherits(fit,"error")) NA_real_ else as.numeric(logLik(fit)),
      AIC=if (inherits(fit,"error")) NA_real_ else stats::AIC(fit),
      error=if (inherits(fit,"error")) conditionMessage(fit) else "")]
    passed <- !inherits(fit,"error") && isTRUE(diagnostics$positive_definite_Hessian)
    list(fit_path=if (inherits(fit,"error")) NA_character_ else candidate_path,
      diagnostics=diagnostics,passed=passed,
      log_likelihood=if (inherits(fit,"error")) NA_real_ else as.numeric(logLik(fit)))
  }
  workers <- analysis_worker_count(
    configured=config$model$sensitivity_parallel_cores,
    tasks=nrow(attempt_grid),
    reserve_cores=config$model$parallel_reserve_cores,
    auto_max_cores=config$model$parallel_auto_max_cores
  )
  attempts <- if (.Platform$OS.type == "unix" && workers > 1L) {
    parallel::mclapply(
      seq_len(nrow(attempt_grid)),attempt_worker,mc.cores=workers,mc.preschedule=FALSE
    )
  } else {
    lapply(seq_len(nrow(attempt_grid)),attempt_worker)
  }
  diagnostics <- data.table::rbindlist(lapply(attempts,`[[`,"diagnostics"),fill=TRUE)
  eligible <- which(vapply(attempts,function(x) isTRUE(x$passed),logical(1)))
  if (!length(eligible)) return(list(fit=NULL,diagnostics=diagnostics,
    failure="No initial value had a positive-definite Hessian."))
  logliks <- vapply(attempts[eligible],function(x) x$log_likelihood,numeric(1))
  diagnostics[, passing_loglik_range := diff(range(logliks))]
  best <- eligible[which.max(logliks)]
  list(fit=readRDS(attempts[[best]]$fit_path),diagnostics=diagnostics,failure="")
}

fit_semimarkov_matched_markov_reference <- function(
    panel, qmatrix, config, label, baseline_strategy) {
  strategy <- resolve_content1_semimarkov_baseline_strategy(baseline_strategy)
  renal_censor <- msm_renal_censor_specification()
  attempt_grid <- data.table::CJ(
    initial_q_scale=config$model$multistart_q_scales,
    optimizer=config$model$optimizer_checks,sorted=FALSE
  )
  if (!identical(unique(attempt_grid$optimizer), "nlm")) {
    stop("Production matched-Markov multistart must use nlm only.")
  }
  candidate_signature <- object_md5(list(
    code_version=CONTENT1_SEMIMARKOV_CODE_VERSION,
    function_code=paste(deparse(body(fit_semimarkov_matched_markov_reference)),
      collapse="\n"),
    qmatrix=qmatrix,label=label,baseline_strategy=strategy,
    q_scales=config$model$multistart_q_scales,
    optimizers=config$model$optimizer_checks,
    fit_gate = "positive_definite_Hessian"
  ))
  candidate_directory <- file.path(
    RUN_SCRATCH_PATH,"fit_candidates",candidate_signature,
    gsub("[^A-Za-z0-9]+","_",label)
  )
  dir.create(candidate_directory,recursive=TRUE,showWarnings=FALSE)
  attempt_worker <- function(attempt_index) {
    scale <- attempt_grid$initial_q_scale[attempt_index]
    optimizer <- attempt_grid$optimizer[attempt_index]
    candidate_path <- file.path(candidate_directory,paste0(
      optimizer,"_qscale_",gsub("\\.","_",format(scale,trim=TRUE)),".rds"
    ))
    cached_candidate <- read_model_cache(candidate_path)
    fit <- if (!is.null(cached_candidate)) cached_candidate else tryCatch({
      msm::msm(
        state~time_years,subject=patientid,data=panel,qmatrix=qmatrix*scale,
        gen.inits=FALSE,obstype=obstype,exacttimes=FALSE,
        censor=renal_censor$codes,censor.states=renal_censor$states,
        center=FALSE,opt.method="nlm",iterlim=3000,stepmax=1,print.level=0
      )
    },error=function(e)e)
    if (!inherits(fit,"error") && !file.exists(candidate_path)) {
      save_rds_atomic(fit,candidate_path,compress="gzip")
    }
    diagnostics <- if (inherits(fit,"error")) {
      msm_numerical_diagnostics(NULL,label)
    } else msm_numerical_diagnostics(fit,label)
    diagnostics[, `:=`(
      phase_states="none",pci="none",baseline_strategy=strategy$key,
      baseline_phase2_probability=NA_real_,initial_q_scale=scale,
      optimizer=optimizer,
      log_likelihood=if (inherits(fit,"error")) NA_real_ else
        as.numeric(logLik(fit)),
      AIC=if (inherits(fit,"error")) NA_real_ else stats::AIC(fit),
      error=if (inherits(fit,"error")) conditionMessage(fit) else ""
    )]
    passed <- !inherits(fit,"error") && isTRUE(diagnostics$positive_definite_Hessian)
    list(
      fit_path=if (inherits(fit,"error")) NA_character_ else candidate_path,
      diagnostics=diagnostics,passed=passed,
      log_likelihood=if (inherits(fit,"error")) NA_real_ else
        as.numeric(logLik(fit))
    )
  }
  workers <- analysis_worker_count(
    configured=config$model$sensitivity_parallel_cores,
    tasks=nrow(attempt_grid),reserve_cores=config$model$parallel_reserve_cores,
    auto_max_cores=config$model$parallel_auto_max_cores
  )
  attempts <- if (.Platform$OS.type == "unix" && workers > 1L) {
    parallel::mclapply(
      seq_len(nrow(attempt_grid)),attempt_worker,mc.cores=workers,
      mc.preschedule=FALSE
    )
  } else lapply(seq_len(nrow(attempt_grid)),attempt_worker)
  diagnostics <- data.table::rbindlist(lapply(attempts,`[[`,"diagnostics"),
    fill=TRUE)
  eligible <- which(vapply(attempts,function(x) isTRUE(x$passed),logical(1)))
  if (!length(eligible)) return(list(
    fit=NULL,diagnostics=diagnostics,
    failure="No matched Markov start passed the numerical gate."
  ))
  logliks <- vapply(attempts[eligible],function(x) x$log_likelihood,numeric(1))
  diagnostics[, passing_loglik_range := diff(range(logliks))]
  best <- eligible[which.max(logliks)]
  list(fit=readRDS(attempts[[best]]$fit_path),diagnostics=diagnostics,failure="")
}

assess_phase_distribution <- function(fit, panel, phase_states, label) {
  if (is.null(fit)) return(list(
    passed=FALSE,reason="No numerically eligible phase fit was available.",
    diagnostics=data.table::data.table()
  ))
  phase_means <- tryCatch({
    phase_matrix <- msm::phasemeans.msm(fit,ci="none")
    phase_table <- data.table::as.data.table(unclass(phase_matrix))
    phase_table[,state:=rownames(phase_matrix)]
    data.table::setcolorder(phase_table,"state")
    phase_table
  },error=function(e)e)
  if (inherits(phase_means,"error") || ncol(phase_means) != 4L) return(list(
    passed=FALSE,
    reason=paste("Phase-distribution parameters could not be extracted:",
      if (inherits(phase_means,"error")) conditionMessage(phase_means) else
        "unexpected phasemeans.msm output"),
    diagnostics=data.table::data.table()
  ))
  data.table::setnames(phase_means,names(phase_means)[2:4],c(
    "short_stay_mean_years","long_stay_mean_years","long_stay_probability"
  ))
  ordered_panel <- data.table::copy(data.table::as.data.table(panel))
  data.table::setorder(ordered_panel,patientid,time_years)
  positive_gaps <- ordered_panel[,diff(time_years),by=patientid]$V1
  positive_gaps <- positive_gaps[is.finite(positive_gaps) & positive_gaps > 0]
  minimum_observed_gap <- if (length(positive_gaps)) min(positive_gaps) else NA_real_
  maximum_observed_followup <- max(ordered_panel$time_years,na.rm=TRUE)
  probability_tolerance <- 0.01
  phase_means[, `:=`(
    model=label,
    phase_states=paste(phase_states,collapse=","),
    minimum_observed_interval_years=minimum_observed_gap,
    maximum_observed_followup_years=maximum_observed_followup,
    finite_positive_means=is.finite(short_stay_mean_years) & short_stay_mean_years > 0 &
      is.finite(long_stay_mean_years) & long_stay_mean_years > 0,
    short_phase_resolved_by_observation_scale=is.finite(minimum_observed_gap) &
      short_stay_mean_years >= minimum_observed_gap,
    mixture_probability_away_from_boundary=is.finite(long_stay_probability) &
      long_stay_probability >= probability_tolerance &
      long_stay_probability <= 1-probability_tolerance,
    long_mean_exceeds_observed_followup=long_stay_mean_years > maximum_observed_followup
  )]
  phase_means[, phase_distribution_passed := finite_positive_means &
    short_phase_resolved_by_observation_scale & mixture_probability_away_from_boundary]
  reasons <- character()
  if (any(!phase_means$finite_positive_means)) {
    reasons <- c(reasons,"one or more phase means were non-finite or non-positive")
  }
  if (any(!phase_means$short_phase_resolved_by_observation_scale)) {
    reasons <- c(reasons,
      "the short-phase mean was below the shortest observed visit interval")
  }
  if (any(!phase_means$mixture_probability_away_from_boundary)) {
    reasons <- c(reasons,
      "the phase-mixture probability was within 0.01 of a boundary")
  }
  passed <- all(phase_means$phase_distribution_passed)
  list(
    passed=passed,
    reason=if (passed) "" else paste("Degenerate phase distribution:",
      paste(reasons,collapse="; ")),
    diagnostics=phase_means
  )
}

# ---- Content 2: shared model functions ----
# Shared functions for the dynamic and binary content-2 Markov reports.
# Exposure-specific preparation, estimands and labels stay in their adapter files.

# A single completed panel supplies one estimate vector and covariance.
single_model_wald <- function(estimate, covariance) {
  k <- length(estimate)
  covariance <- as.matrix(covariance)
  valid <- k > 0L && identical(dim(covariance), c(k, k)) &&
    all(is.finite(estimate)) && all(is.finite(covariance))
  statistic <- if (valid) tryCatch(
    as.numeric(crossprod(estimate, solve(covariance, estimate))) / k,
    error = function(error) NA_real_
  ) else NA_real_
  c(F = statistic, df1 = k, df2 = Inf,
    p_value = stats::pf(statistic, k, Inf, lower.tail = FALSE))
}

single_model_hazards <- function(fits) {
  stopifnot(length(fits) == 1L)
  tab <- flatten_msm_tables(msm::hazard.msm(fits[[1L]]), "covariate")
  tab <- tab[, .(covariate, transition, HR = as.numeric(HR),
                 L = as.numeric(L), U = as.numeric(U))]
  tab[, panels_used := as.integer(is.finite(HR) & HR > 0 & is.finite(L) &
    L > 0 & is.finite(U) & U > 0)]
  tab[panels_used == 0L, `:=`(HR = NA_real_, L = NA_real_, U = NA_real_)]
  tab[]
}

# Attach the list key as the durable analysis identifier before sensitivity
# results are combined.  Do not rely on a caller-side `:=` mutation of nested
# data.tables: a missing identifier makes later heatmap joins many-to-many and
# can silently duplicate cells or trigger data.table's Cartesian-join guard.
assemble_named_sensitivity_results <- function(results) {
  if (!is.list(results) || !length(results)) {
    stop("Sensitivity results must be a non-empty named list.")
  }
  analysis_ids <- names(results)
  invalid_ids <- is.null(analysis_ids) ||
    length(analysis_ids) != length(results) ||
    anyNA(analysis_ids) || any(!nzchar(trimws(analysis_ids))) ||
    anyDuplicated(analysis_ids)
  if (invalid_ids) {
    stop("Sensitivity result names must be non-empty and unique.")
  }

  tagged_results <- lapply(seq_along(results), function(index) {
    analysis_id <- analysis_ids[[index]]
    result <- results[[index]]
    if (!is.list(result) || is.null(result$summary) || is.null(result$hazards)) {
      stop("Sensitivity result '", analysis_id, "' lacks summary or hazards.")
    }
    result$summary <- data.table::copy(data.table::as.data.table(result$summary))
    result$hazards <- data.table::copy(data.table::as.data.table(result$hazards))
    if (nrow(result$summary) != 1L) {
      stop("Sensitivity result '", analysis_id, "' must have exactly one status row.")
    }
    data.table::set(
      result$summary, j = "analysis_id",
      value = rep.int(analysis_id, nrow(result$summary))
    )
    if (nrow(result$hazards)) {
      data.table::set(
        result$hazards, j = "analysis_id",
        value = rep.int(analysis_id, nrow(result$hazards))
      )
    }
    result
  })
  names(tagged_results) <- analysis_ids

  summary_table <- data.table::rbindlist(
    lapply(tagged_results, function(result) result$summary), fill = TRUE
  )
  require_columns(
    summary_table, c("analysis_id", "analysis"),
    "content-2 sensitivity status table"
  )
  if (nrow(summary_table) != length(analysis_ids) ||
      anyNA(summary_table$analysis_id) ||
      any(!nzchar(trimws(summary_table$analysis_id))) ||
      anyDuplicated(summary_table$analysis_id) ||
      !setequal(summary_table$analysis_id, analysis_ids)) {
    stop("Sensitivity status rows must map one-to-one to the named analyses.")
  }

  hazard_table <- data.table::rbindlist(
    lapply(tagged_results, function(result) result$hazards), fill = TRUE
  )
  # Failed or deliberately skipped sensitivities still have status rows, but
  # may all have no estimates. Preserve the downstream report/CSV contract.
  if (!nrow(hazard_table)) {
    hazard_table <- data.table::data.table(
      analysis_id = character(), analysis = character(), covariate = character(),
      transition = character(), HR = numeric(), L = numeric(), U = numeric()
    )
  }
  if (nrow(hazard_table)) {
    require_columns(
      hazard_table, c("analysis_id", "analysis", "covariate", "transition"),
      "content-2 sensitivity hazard table"
    )
    hazard_keys <- hazard_table[, .(analysis_id, covariate, transition)]
    if (anyNA(hazard_table$analysis_id) ||
        any(!nzchar(trimws(hazard_table$analysis_id))) ||
        any(!hazard_table$analysis_id %chin% analysis_ids) ||
        anyDuplicated(hazard_keys)) {
      stop(paste(
        "Sensitivity hazard rows require one unique",
        "analysis_id/covariate/transition key."
      ))
    }
  }

  list(
    results = tagged_results,
    summary = summary_table,
    hazards = hazard_table
  )
}

content2_failure_summary <- function(diagnostics) {
  if (is.null(diagnostics) || !nrow(diagnostics)) return("No optimizer diagnostic was returned.")
  details <- unique(unlist(lapply(intersect(c("failure_reason", "error"), names(diagnostics)),
    function(column) as.character(diagnostics[[column]]))))
  details <- details[!is.na(details) & nzchar(details)]
  numerical <- vapply(seq_len(nrow(diagnostics)), function(i) {
    fields <- intersect(c("optimizer", "initial_method", "optimizer_code",
      "positive_definite_Hessian", "max_abs_gradient", "Hessian_condition_number"), names(diagnostics))
    paste(paste(fields, unlist(diagnostics[i, ..fields]), sep = "="), collapse = ", ")
  }, character(1))
  paste(c("No candidate passed the joint numerical acceptance gate.", details, numerical), collapse = " | ")
}

content2_markov_likelihood_version <- function() {
  "content2_explicit_cutpoint_all_S1_S4_timeperiod_v1"
}

validate_content2_interval_observation_contract <- function(panel) {
  require_columns(panel, c("state", "obstype"), "content-2 model panel")
  clinical_or_partial <- panel$state %in% c(1:4, 91:93)
  if (any(panel$obstype == 2L, na.rm = TRUE) || any(
      clinical_or_partial & (is.na(panel$obstype) | panel$obstype != 1L)
  )) {
    stop(paste(
      "Content-2 clinical states are observed at visits and interval censored:",
      "obstype must be 1; exact transition times are forbidden."
    ))
  }
  validate_exact_death_observations(panel)
  invisible(TRUE)
}

content2_structural_columns_identical <- function(candidate, reference, columns) {
  require_columns(candidate, columns, "completed content-2 panel")
  require_columns(reference, columns, "reference content-2 panel")
  nrow(candidate) == nrow(reference) && all(vapply(columns, function(column) {
    identical(candidate[[column]], reference[[column]])
  }, logical(1)))
}

content2_piecewise_censor_specification <- function(qmatrix) {
  if (!is.matrix(qmatrix) || nrow(qmatrix) < 4L || nrow(qmatrix) != ncol(qmatrix)) {
    stop("Content-2 piecewise models require a square Q matrix containing S1-S4.")
  }
  renal_censor <- msm_renal_censor_specification()
  cutpoint_code <- as.integer(max(c(renal_censor$codes, nrow(qmatrix))) * 2L)
  if (cutpoint_code %in% c(seq_len(nrow(qmatrix)), renal_censor$codes)) {
    stop("Could not construct a unique content-2 cut-point censor code.")
  }
  list(
    codes = c(renal_censor$codes, cutpoint_code),
    states = c(renal_censor$states, list(1:4)),
    cutpoint_code = cutpoint_code
  )
}

content2_add_timeperiod_covariate <- function(covariates, qmatrix) {
  add_period <- function(formula) {
    if (is.null(formula)) return(stats::as.formula("~ timeperiod"))
    # `covariates` formulae are one-sided.  Using `. ~ . + timeperiod` would
    # accidentally create a response named `.`; msm later evaluates each
    # transition-specific formula against the shared one-sided model frame and
    # fails with "model frame and formula mismatch".  Keep the formula
    # one-sided while appending the ordinary period covariate.
    stats::update.formula(formula, ~ . + timeperiod)
  }
  if (is.null(covariates) || inherits(covariates, "formula")) {
    return(add_period(covariates))
  }
  if (!is.list(covariates)) {
    covariates <- stats::as.formula(paste("~", paste(covariates, collapse = " + ")))
    return(add_period(covariates))
  }
  transitions <- allowed_transition_names(qmatrix)
  missing_transitions <- setdiff(transitions, names(covariates))
  if (length(missing_transitions)) {
    stop("Transition-specific covariates omit: ", paste(missing_transitions, collapse = ", "))
  }
  stats::setNames(lapply(covariates[transitions], add_period), transitions)
}

content2_expand_piecewise_panel <- function(panel, qmatrix, pci_cutpoints, covariates) {
  panel <- data.table::as.data.table(panel)
  require_columns(
    panel, c("patientid", "time_years", "state", "obstype"),
    "content-2 piecewise panel"
  )
  validate_content2_interval_observation_contract(panel)
  if (!is.numeric(pci_cutpoints) || !length(pci_cutpoints) ||
      any(!is.finite(pci_cutpoints)) || any(pci_cutpoints <= 0) ||
      is.unsorted(pci_cutpoints, strictly = TRUE)) {
    stop("pci_cutpoints must be finite, positive, and strictly increasing.")
  }
  if (anyDuplicated(panel[, .(patientid, time_years)])) {
    stop("Content-2 piecewise expansion requires unique subject-time rows.")
  }
  expanded <- data.table::copy(panel)
  expanded[, content2_pci_inserted := FALSE]
  subject_ranges <- expanded[, .(
    minimum_time = min(time_years), maximum_time = max(time_years)
  ), by = patientid]
  candidates <- subject_ranges[, .(
    cutpoint_time = as.numeric(pci_cutpoints)
  ), by = .(patientid, minimum_time, maximum_time)][
    cutpoint_time > minimum_time & cutpoint_time < maximum_time
  ]
  if (nrow(candidates)) {
    candidates <- candidates[
      !expanded[, .(patientid, cutpoint_time = time_years)],
      on = .(patientid, cutpoint_time)
    ]
  }
  censor_spec <- content2_piecewise_censor_specification(qmatrix)
  if (nrow(candidates)) {
    data.table::setorder(expanded, patientid, time_years)
    inserted <- expanded[
      candidates, on = .(patientid, time_years <= cutpoint_time),
      mult = "last", nomatch = 0L
    ]
    if (nrow(inserted) != nrow(candidates)) {
      stop("Failed to create one content-2 cut-point row per crossing interval.")
    }
    inserted[, `:=`(
      state = censor_spec$cutpoint_code,
      obstype = 1L,
      content2_pci_inserted = TRUE
    )]
    inserted <- inserted[, names(expanded), with = FALSE]
    expanded <- data.table::rbindlist(list(expanded, inserted), use.names = TRUE)
  }
  data.table::setorder(expanded, patientid, time_years, content2_pci_inserted)
  if (anyDuplicated(expanded[, .(patientid, time_years)])) {
    stop("Content-2 piecewise expansion created duplicate subject-time rows.")
  }
  timeperiod <- cut(
    expanded$time_years, breaks = c(-Inf, pci_cutpoints, Inf), right = FALSE
  )
  levels(timeperiod) <- gsub(" ", "", levels(timeperiod), fixed = TRUE)
  expanded[, timeperiod := timeperiod]
  list(
    data = expanded,
    censor_spec = censor_spec,
    covariates = content2_add_timeperiod_covariate(covariates, qmatrix),
    pci_cutpoints = as.numeric(pci_cutpoints)
  )
}

content2_model_input <- function(panel, qmatrix, covariates, pci_cutpoints = NULL) {
  validate_content2_interval_observation_contract(panel)
  if (is.null(pci_cutpoints)) {
    return(list(
      data = panel, censor_spec = if (any(panel$state %in% 91:93)) msm_renal_censor_specification() else list(codes=NULL,states=NULL),
      covariates = covariates, pci_cutpoints = NULL
    ))
  }
  content2_expand_piecewise_panel(panel, qmatrix, pci_cutpoints, covariates)
}

finalize_content2_markov_fit <- function(
  fit, model_input, qmatrix, constraint, covinits, optimizer
) {
  attr(fit, "content2_markov_likelihood_version") <-
    content2_markov_likelihood_version()
  attr(fit, "content2_piecewise_cutpoints") <- model_input$pci_cutpoints
  fit$call$qmatrix <- qmatrix
  fit$call$covariates <- model_input$covariates
  fit$call$constraint <- constraint
  fit$call$censor <- model_input$censor_spec$codes
  fit$call$censor.states <- model_input$censor_spec$states
  fit$call$covinits <- covinits
  fit$call$exacttimes <- FALSE
  fit$call$pci <- NULL
  if (!is.null(model_input$pci_cutpoints)) {
    attr(fit, "content2_piecewise_cutpoint_code") <-
      model_input$censor_spec$cutpoint_code
    attr(fit, "content2_piecewise_cutpoint_states") <- 1:4
    for (slot in intersect(c("data", "msmdata"), names(fit))) {
      if (!is.null(fit[[slot]]$mf)) {
        fit[[slot]]$mf[["(pci.imp)"]] <- as.integer(
          fit[[slot]]$mf[["(state)"]] == model_input$censor_spec$cutpoint_code
        )
      }
    }
  }
  compact_msm_for_storage(fit)
}

content2_fit_uses_current_likelihood <- function(fit, piecewise) {
  if (is.null(fit) || !inherits(fit, "msm") || !identical(
      attr(fit, "content2_markov_likelihood_version"),
      content2_markov_likelihood_version()
  )) return(FALSE)
  if (!isTRUE(piecewise)) return(TRUE)
  code <- attr(fit, "content2_piecewise_cutpoint_code")
  !is.null(code) && as.character(code) %in% names(fit$cmodel$states_list) &&
    identical(as.integer(fit$cmodel$states_list[[as.character(code)]]), 1:4) &&
    identical(as.integer(attr(fit, "content2_piecewise_cutpoint_states")), 1:4)
}

select_complete_longitudinal_sequences <- function(panel, model_columns) {
  panel <- data.table::copy(panel)
  panel[, risk_start_row := state %in% c(1:3, 91:93) & seq_len(.N) < .N,
        by = patientid]
  panel[, complete_model_row := stats::complete.cases(.SD),
        .SDcols = model_columns]
  eligible <- panel[, .(
    sequence_complete = all(complete_model_row[risk_start_row]),
    has_risk_interval = any(risk_start_row),
    has_two_rows = .N >= 2L
  ), by = patientid][sequence_complete & has_risk_interval & has_two_rows, patientid]
  panel[patientid %chin% eligible][, c("risk_start_row", "complete_model_row") := NULL]
}

single_model_stage_heterogeneity <- function(fits, exposure_levels) {
  data.table::rbindlist(lapply(exposure_levels, function(exposure_level) {
    components <- lapply(fits, function(fit) {
      hazard_labels <- rownames(msm::hazard.msm(fit)[[1]])
      ckd_positions <- which(grepl(" - CKD$", hazard_labels))
      covariate_position <- match(exposure_level, fit$qcmodel$covlabels)
      if (length(ckd_positions) != 3L || is.na(covariate_position)) {
        stop("Cannot locate the three stage-specific coefficients for ", exposure_level)
      }
      transitions_per_covariate <- length(hazard_labels)
      indices <- fit$qmodel$npars +
        (covariate_position - 1L) * transitions_per_covariate + ckd_positions
      beta <- fit$estimates[indices]
      variance <- fit$covmat[indices, indices, drop = FALSE]
      contrast <- rbind(c(1, -1, 0), c(1, 0, -1))
      list(
        contrast = as.numeric(contrast %*% beta),
        variance = contrast %*% variance %*% t(contrast)
      )
    })
    stopifnot(length(components) == 1L)
    test <- single_model_wald(components[[1L]]$contrast, components[[1L]]$variance)
    data.table::data.table(
      exposure_level = exposure_level, test = "Joint Wald test: q14=q24=q34",
      F = unname(test[["F"]]), df1 = unname(test[["df1"]]),
      df2 = unname(test[["df2"]]), p_value = unname(test[["p_value"]]),
      panels_used = 1L
    )
  }))
}

wald_content2_stage_heterogeneity <- function(fit, exposure_levels) {
  hazard_labels <- rownames(msm::hazard.msm(fit)[[1]])
  ckd_positions <- which(grepl(" - CKD$", hazard_labels))
  if (length(ckd_positions) != 3L) {
    stop("The fitted model does not expose exactly q14, q24 and q34.")
  }
  transitions_per_covariate <- length(hazard_labels)
  base_parameters <- fit$qmodel$npars
  contrast <- rbind(c(1, -1, 0), c(1, 0, -1))
  data.table::rbindlist(lapply(exposure_levels, function(exposure_level) {
    covariate_position <- match(exposure_level, fit$qcmodel$covlabels)
    if (is.na(covariate_position)) stop("Exposure coefficient not found: ", exposure_level)
    indices <- base_parameters +
      (covariate_position - 1L) * transitions_per_covariate + ckd_positions
    difference <- as.numeric(contrast %*% fit$estimates[indices])
    variance <- contrast %*% fit$covmat[indices, indices, drop = FALSE] %*%
      t(contrast)
    statistic <- as.numeric(t(difference) %*% solve(variance, difference))
    data.table::data.table(
      exposure_level = exposure_level,
      test = "Complete-data joint Wald test: q14=q24=q34",
      chisq = statistic, df = 2L,
      p_value = stats::pchisq(statistic, 2L, lower.tail = FALSE)
    )
  }))
}

fit_stage_model <- function(
  panel, qmatrix, covariates, constraint = NULL, pci_cutpoints = NULL,
  optimizer = "nlm", covinits = NULL, field_path=NULL, field_key=NULL, auto_initial = FALSE,
  seed_paths = character()
) {
  optimizer <- match.arg(optimizer, "nlm")
  validate_content2_interval_observation_contract(panel)
  covariate_specification <- if (is.null(covariates)) {
    NULL
  } else if (is.list(covariates) || inherits(covariates, "formula")) {
    covariates
  } else {
    stats::as.formula(paste("~", paste(covariates, collapse = " + ")))
  }
  model_input <- content2_model_input(
    panel, qmatrix, covariate_specification, pci_cutpoints
  )
  # 限制单次参数步长以避免高维完整模型在指数链接上数值溢出；
  # 这只改变优化算法，不改变模型、路径、协变量或约束。
  seed <- field_find_seed(seed_paths, model_input, qmatrix, constraint)
  fresh_nlm <- function() {
    if (auto_initial) qmatrix <- field_crude_q(model_input, qmatrix)
    fit <- retry_step_limited_fit(function(limit) msm::msm(
      state ~ time_years, subject = patientid, data = model_input$data,
      qmatrix = qmatrix,
      gen.inits = FALSE, use.deriv = TRUE, obstype = obstype, exacttimes = FALSE,
      censor = model_input$censor_spec$codes,
      censor.states = model_input$censor_spec$states,
      covariates = model_input$covariates, constraint = constraint,
      covinits = covinits, center = FALSE,
      opt.method = "fieldnlm", field_path=field_path, field_key=field_key,
      iterlim = 10000, gradtol = 1e-8, steptol = 1e-8, stepmax = limit, print.level = 0
    ))
    if (!identical(unname(fit$qmodel$imatrix > 0), unname(qmatrix > 0 & row(qmatrix) != col(qmatrix))))
      stop("msm initialization changed the allowed transitions.")
    fit$call$gen.inits <- FALSE
    qmatrix <- msm::qmatrix.msm(fit, covariates = 0, ci = "none")
    finalize_content2_markov_fit(
      fit, model_input, qmatrix, constraint, covinits, optimizer
    )
  }
  field_nlm_candidate(seed, fresh_nlm(), field_path, field_key)
}

content2_prefit_job <- function(path) {
  job <- readRDS(path)
  job$covariates <- lapply(job$covariates, function(f) stats::as.formula(f, env = baseenv()))
  config <- load_analysis_config()
  started <- Sys.time()
  answer <- tryCatch({
    z <- do.call(fit_stage_model_multistart_shared, c(job, list(config = config)))
    if (is.null(z$fit)) "did not pass the numerical gate" else ""
  }, error = function(e) conditionMessage(e))
  try(cat(sprintf("%s  %s  %.1f min  %s\n", format(Sys.time()), basename(job$candidate_cache_prefix),
    as.numeric(difftime(Sys.time(), started, units = "mins")), if (nzchar(answer)) answer else "passed"),
    file = file.path("..", "process_cx8", "run_logs", paste0("model_progress_", Sys.getenv("KAILUAN_STAGE"), ".txt")), append = TRUE), silent = TRUE)
  answer
}

# planner() makes every model call of the report; each call is recorded instead of fitted.
content2_prefit <- function(planner, config) {
  plan <- new.env()
  plan$jobs <- list()
  old <- options(kailuan.plan = plan)
  tryCatch(planner(), finally = options(old))
  if (!length(plan$jobs)) return(invisible(NULL))
  folder <- file.path(RUN_SCRATCH_PATH, "prefit")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  paths <- vapply(seq_along(plan$jobs), function(i) {
    path <- file.path(folder, sprintf("job_%02d.rds", i))
    save_rds_atomic(plan$jobs[[i]], path, compress = "gzip")
    path
  }, character(1))
  plan$jobs <- NULL
  invisible(gc(verbose = FALSE))
  workers <- analysis_worker_count(configured = config$model$sensitivity_parallel_cores, tasks = length(paths),
    reserve_cores = config$model$parallel_reserve_cores, auto_max_cores = config$model$parallel_auto_max_cores)
  cat(sprintf("[prefit] %d models on %d workers; %s\n", length(paths), workers, Sys.time()))
  errors <- unlist(field_parallel(paths, content2_prefit_job, workers))
  for (k in which(nzchar(errors))) cat("[prefit] ", basename(paths[k]), ": ", errors[k], "\n", sep = "")
  unlink(folder, recursive = TRUE)
  invisible(NULL)
}

fit_stage_model_multistart_shared <- function(
  panel, qmatrix, covariates, config, constraint = NULL, pci_cutpoints = NULL,
  candidate_cache_prefix = NULL, fingerprint = NULL,
  default_cache_slug = "content2_candidate"
) {
  plan <- getOption("kailuan.plan")
  if (is.environment(plan)) {
    if (is.null(candidate_cache_prefix) || is.null(fingerprint)) stop("Cannot plan a fit without a cache key.")
    columns <- unique(c("patientid", "time_years", "state", "obstype",
      unlist(lapply(if (is.list(covariates)) covariates else list(covariates), all.vars))))
    plan$jobs[[length(plan$jobs) + 1L]] <- list(panel = data.table::as.data.table(panel)[, intersect(columns, names(panel)), with = FALSE],
      qmatrix = qmatrix, covariates = lapply(covariates, function(f) deparse1(f)), constraint = constraint, pci_cutpoints = pci_cutpoints,
      candidate_cache_prefix = candidate_cache_prefix, fingerprint = fingerprint, default_cache_slug = default_cache_slug)
    stop("planned")
  }
  starts <- field_initial_candidates(panel, qmatrix, config)
  candidate_grid <- field_candidate_grid(config)
  if (is.null(fingerprint)) fingerprint <- object_md5(list(
    config$model$scientific_cache_version, panel, qmatrix, deparse(covariates),
    constraint, pci_cutpoints, candidate_grid, getOption("kailuan.gradient_mode")))
  if (is.null(candidate_cache_prefix)) {
    candidate_cache_prefix <- file.path(
      RUN_SCRATCH_PATH, "fit_candidates", default_cache_slug
    )
  }
  dir.create(dirname(candidate_cache_prefix), recursive = TRUE, showWarnings = FALSE)
  candidate_workers <- analysis_worker_count(
    configured = config$model$sensitivity_parallel_cores,
    tasks = nrow(candidate_grid),
    reserve_cores = config$model$parallel_reserve_cores,
    auto_max_cores = config$model$parallel_auto_max_cores
  )
  fit_candidate <- function(attempt_index) {
    method <- candidate_grid$initial_method[attempt_index]
    optimizer <- candidate_grid$optimizer[attempt_index]
    candidate_key <- paste(optimizer, method, sep = "_")
    candidate_path <- paste0(
      candidate_cache_prefix, "_",
      gsub("[^A-Za-z0-9_.-]", "_", candidate_key), ".rds"
    )
    legacy_path <- candidate_path
    previous_matrix_path <- sub("[.]rds$", ".matrix.rds", legacy_path)
    suffix <- paste0(getOption("kailuan.gradient_mode"), ".rds")
    pd_path <- sub("[.]rds$", paste0(".pd.", suffix), legacy_path)
    candidate_path <- sub("[.]rds$", paste0(".joint.", suffix), legacy_path)
    seed_paths <- c(pd_path, previous_matrix_path, legacy_path, candidate_path)
    if (method == "msm_auto") {
      primary_name <- switch(basename(candidate_cache_prefix),
        content2_primary = "content2_msm_fit.rds", content2_binary_primary = "content2_binary_msm_fit.rds")
      if (length(primary_name)) seed_paths <- c(seed_paths, file.path(config$paths$cache_dir, "models", primary_name))
    }
    cached_candidate <- read_model_cache(candidate_path)
    candidate <- tryCatch({
      if (!is.null(cached_candidate) &&
          identical(attr(cached_candidate, "refit_diagnostics")$gate_version, gate_version()) &&
          identical(attr(cached_candidate, "candidate_key"), candidate_key) &&
          (is.null(fingerprint) || cache_has_fingerprint(cached_candidate, fingerprint)) &&
          content2_fit_uses_current_likelihood(
            cached_candidate, piecewise = !is.null(pci_cutpoints)
          ) &&
          !isTRUE(config$model$refit_content2_models)) {
        judged <- gate_refresh(cached_candidate, optimizer)
        if (!identical(attr(judged, "refit_diagnostics"), attr(cached_candidate, "refit_diagnostics")))
          save_rds_atomic(compact_msm_for_storage(judged), candidate_path, compress = "gzip")
        judged
      } else {
        fitted <- fit_stage_model(
          panel, field_start_q(starts, method), covariates, auto_initial = identical(method, "msm_auto"),
          constraint = constraint, pci_cutpoints = pci_cutpoints,
          optimizer = optimizer, field_path=if (!is.null(fingerprint)) paste0(candidate_path,".partial.rds"),
          field_key=paste(fingerprint,candidate_key), seed_paths = seed_paths
        )
        attr(fitted, "candidate_key") <- candidate_key
        if (!is.null(fingerprint)) {
          fitted <- stamp_analysis_fingerprint(fitted, fingerprint)
        }
        save_rds_atomic(compact_msm_for_storage(fitted), candidate_path, compress = "gzip")
        unlink(paste0(candidate_path, ".partial.rds"))
        fitted
      }
    }, error = function(error) error)
    if (inherits(candidate, "error") && field_memory_failure(conditionMessage(candidate))) stop(candidate)
    if (inherits(candidate, "error")) {
      diagnostic <- data.table::data.table(
        model = "content2", optimizer = optimizer, initial_method = method,
        optimizer_code = NA_integer_, optimizer_converged = FALSE,
        positive_definite_Hessian = FALSE, max_abs_gradient = NA_real_,
        Hessian_min_eigenvalue = NA_real_, Hessian_condition_number = NA_real_,
        log_likelihood = NA_real_, passed_gate = FALSE, selected = FALSE,
        failure_reason = conditionMessage(candidate)
      )
      candidate_path <- NA_character_
    } else {
      diagnostic <- msm_numerical_diagnostics(candidate, "content2")
      diagnostic[, `:=`(
        optimizer = optimizer,
        initial_method = method,
        log_likelihood = as.numeric(logLik(candidate)),
        passed_gate = FALSE,
        selected = FALSE,
        failure_reason = ""
      )]
    }
    diagnostic[, `:=`(worker_pid = Sys.getpid(), gradient_mode = getOption("kailuan.gradient_mode"))]
    if (!inherits(candidate, "error")) diagnostic <- add_initial_rates(diagnostic, candidate)
    rm(candidate, cached_candidate)
    invisible(gc(verbose = FALSE))
    list(diagnostics = diagnostic, fit_path = candidate_path)
  }
  candidate_results <- field_parallel(
    seq_len(nrow(candidate_grid)), fit_candidate, workers = candidate_workers
  )
  diagnostics <- data.table::rbindlist(
    lapply(candidate_results, `[[`, "diagnostics"), fill = TRUE
  )
  fitted_paths <- vapply(candidate_results, `[[`, character(1), "fit_path")
  diagnostics <- gate_group(diagnostics, fitted_paths)
  passing_indices <- which(diagnostics$passed_gate %in% TRUE)
  if (!length(passing_indices)) {
    return(list(fit = NULL, diagnostics = diagnostics))
  }
  passing_loglik <- diagnostics$log_likelihood[passing_indices]
  loglik_range <- diff(range(passing_loglik, na.rm = TRUE))
  diagnostics[, `:=`(
    passing_candidate_count = length(passing_indices),
    passing_loglik_range = loglik_range,
    multistart_loglik_consistent =
      loglik_range <= config$model$loglik_multistart_tolerance
  )]
  selected_index <- passing_indices[
    which.max(diagnostics$log_likelihood[passing_indices])
  ]
  diagnostics[selected_index, selected := TRUE]
  diagnostics[, loglik_difference_from_best :=
    max(log_likelihood[is.finite(log_likelihood)]) - log_likelihood]
  fit <- gate_stamp(read_model_cache(fitted_paths[selected_index]), diagnostics[selected_index])
  list(fit = fit, diagnostics = diagnostics)
}

fit_no_covariate_reference <- function(
  panel, adjusted_fit, qmatrix, pci_cutpoints, cache_path, fingerprint
) {
  cached <- read_model_cache(cache_path)
  if (!is.null(cached) && cache_has_fingerprint(cached, fingerprint) &&
      identical(attr(cached, "refit_diagnostics")$gate_version, gate_version()) &&
      content2_fit_uses_current_likelihood(
        cached, piecewise = !is.null(pci_cutpoints)
      )) {
    if (!msm_fit_passes_gate(cached)) {
      attr(cached, "refit_diagnostics") <- gate_single(cached, "nlm")
      save_rds_atomic(compact_msm_for_storage(cached), cache_path)
    }
    if (!msm_fit_passes_gate(cached)) stop("Reference model failed the numerical gate.")
    return(cached)
  }
  # 以调整模型在所有显式协变量为 0 时的 Q 作为起点。
  # 无协变量模型是调整模型的嵌套子模型，其已达到的
  # 似然值是调整模型极大似然的硬下界。
  initial_q <- msm::qmatrix.msm(adjusted_fit, covariates = 0, ci = "none")
  allowed <- qmatrix != 0 & row(qmatrix) != col(qmatrix)
  initial_q[!allowed] <- 0
  diag(initial_q) <- 0
  reference <- fit_stage_model(
    panel, initial_q, NULL, constraint = NULL,
    pci_cutpoints = pci_cutpoints, optimizer = "nlm", field_path=paste0(cache_path,".partial.rds"), field_key=fingerprint,
    seed_paths = cache_path
  )
  attr(reference, "refit_diagnostics") <- gate_single(reference, "nlm")
  reference <- stamp_analysis_fingerprint(reference, fingerprint)
  save_rds_atomic(compact_msm_for_storage(reference), cache_path)
  if (!msm_fit_passes_gate(reference)) stop("Reference model failed the numerical gate.")
  unlink(paste0(cache_path, ".partial.rds"))
  reference
}

# Age and sex are transition-specific in every model; additional adjustment
# covariates share one coefficient across the relevant transitions.
make_all_transition_nuisance_constraints <- function(
  qmatrix, primary_covariates, baseline_only_transitions = character()
) {
  adjusted_transitions <- setdiff(
    allowed_transition_names(qmatrix), baseline_only_transitions
  )
  if (!length(adjusted_transitions)) stop("No adjusted transitions remain.")
  shared <- setdiff(primary_covariates, c("age", "sex_male"))
  if (!length(shared)) return(NULL)
  stats::setNames(rep(list(rep.int(1L, length(adjusted_transitions))),
    length(shared)), shared)
}

assert_observed_demographics <- function(panel) {
  require_columns(panel, c("age", "sex_male"), "observed demographics")
  if (anyNA(panel$age) || any(!is.finite(panel$age)) ||
      anyNA(panel$sex_male) || any(!panel$sex_male %in% c(0L, 1L))) {
    stop("Age/sex must be observed or deterministically resolved before analysis.")
  }
  invisible(TRUE)
}

content2_adjustment_sets <- function(primary_covariates) {
  primary_covariates <- unique(as.character(primary_covariates))
  if (!length(primary_covariates)) stop("The content-2 adjustment set is empty.")
  list(
    age_sex = c("age", "sex_male"),
    age_sex_sbp = c("age", "sex_male", "sbp"),
    protocol_full = c("age", "sex_male", "bmi", "sbp", "tg", "hdl_c")
  )
}

content2_fix_age_at_analysis_baseline <- function(panel) {
  fixed <- data.table::copy(panel)
  require_columns(
    fixed, c("patientid", "time_years", "age"),
    "content-2 baseline-age-fixed sensitivity panel"
  )
  data.table::setorder(fixed, patientid, time_years)
  fixed[, age := age[1L], by = patientid]
  if (fixed[, anyNA(age)]) {
    stop("Baseline age must be complete before it is fixed.")
  }
  attr(fixed, "content2_age_covariate_strategy") <- "baseline_age_fixed"
  fixed
}

content2_prediction_breakpoints <- function(
  t1, horizon, age_step_years = 1, pci_cutpoints = NULL
) {
  if (!is.finite(t1) || !is.finite(horizon) || horizon <= 0 ||
      !is.finite(age_step_years) || age_step_years <= 0) {
    stop("Prediction start, horizon and age step must be finite and positive.")
  }
  age_breaks <- if (age_step_years < horizon) {
    seq(age_step_years, horizon, by = age_step_years)
  } else numeric()
  pci_relative <- as.numeric(pci_cutpoints) - t1
  pci_relative <- pci_relative[
    is.finite(pci_relative) & pci_relative > 0 & pci_relative < horizon
  ]
  sort(unique(c(0, age_breaks[age_breaks < horizon], pci_relative, horizon)))
}

make_ckd_path_restricted_fit <- function(fit, exposure_prefix, ckd_state = 4L) {
  restricted <- fit
  exposure_positions <- grep(exposure_prefix, restricted$qcmodel$covlabels)
  if (!length(exposure_positions)) {
    stop("No exposure coefficient was found for the CKD-path-restricted scenario.")
  }
  for (position in exposure_positions) {
    matrix_index <- position + 1L
    coefficient_matrix <- restricted$Qmatrices[[matrix_index]]
    if (is.null(coefficient_matrix) || ncol(coefficient_matrix) < ckd_state) {
      stop("The fitted msm object lacks the expected exposure coefficient matrix.")
    }
    non_ckd <- row(coefficient_matrix) != col(coefficient_matrix) &
      col(coefficient_matrix) != ckd_state
    coefficient_matrix[non_ckd] <- 0
    restricted$Qmatrices[[matrix_index]] <- coefficient_matrix
  }
  restricted
}

content2_piecewise_prediction_matrix <- function(
  fit, t1, horizon, covariates, age_increment_per_year,
  age_step_years = 1, pci_cutpoints = NULL,
  pmatrix_function = msm::pmatrix.msm,
  exposure_schedule = NULL
) {
  breaks <- content2_prediction_breakpoints(
    t1, horizon, age_step_years, pci_cutpoints
  )
  age_update_times <- breaks
  if (!is.null(exposure_schedule)) {
    require_columns(exposure_schedule, c("time", "variable", "value"), "prediction exposure schedule")
    if (any(!is.finite(exposure_schedule$time)) || any(exposure_schedule$time < 0)) {
      stop("Exposure changes must be at finite nonnegative prediction times.")
    }
    breaks <- sort(unique(c(breaks, exposure_schedule$time[
      exposure_schedule$time > 0 & exposure_schedule$time < horizon
    ])))
  }
  state_count <- fit$qmodel$nstates
  probability <- diag(state_count)
  for (index in seq_len(length(breaks) - 1L)) {
    left <- breaks[index]
    right <- breaks[index + 1L]
    current_covariates <- covariates
    if (!is.null(exposure_schedule)) {
      for (variable in unique(exposure_schedule$variable)) {
        updates <- exposure_schedule[exposure_schedule$variable == variable & exposure_schedule$time <= left, ]
        if (nrow(updates)) {
          current_covariates[[variable]] <- as.character(updates$value[which.max(updates$time)])
        }
      }
    }
    if ("age" %in% names(current_covariates)) {
      if (!is.finite(age_increment_per_year)) {
        stop("A finite scaled-age increment is required for time-varying-age prediction.")
      }
      current_covariates$age <- current_covariates$age +
        max(age_update_times[age_update_times <= left]) * age_increment_per_year
    }
    if (!is.null(pci_cutpoints)) {
      period <- cut(
        t1 + left, breaks = c(-Inf, pci_cutpoints, Inf), right = FALSE
      )
      levels(period) <- gsub(" ", "", levels(period), fixed = TRUE)
      current_covariates$timeperiod <- as.character(period)
    }
    interval_probability <- pmatrix_function(
      fit, t = right - left, t1 = t1 + left,
      covariates = current_covariates
    )
    probability <- probability %*% as.matrix(interval_probability)
  }
  probability
}

validate_standardized_coverage <- function(result, times, scenarios, reference_scenario) {
  expected <- data.table::CJ(starting_stage = paste0("S", 1:3), years = times,
                             liver_status_scenario = scenarios)
  keys <- names(expected)
  actual <- result$probabilities[, ..keys]
  difference_expected <- expected[liver_status_scenario != reference_scenario]
  actual_differences <- result$differences[, ..keys]
  if (anyDuplicated(actual) || anyDuplicated(actual_differences) ||
      nrow(data.table::fsetdiff(expected, actual)) ||
      nrow(data.table::fsetdiff(actual, expected)) ||
      nrow(data.table::fsetdiff(difference_expected, actual_differences)) ||
      nrow(data.table::fsetdiff(actual_differences, difference_expected))) {
    stop("Standardized output does not cover every requested stage, time and liver status scenario.")
  }
  risks <- result$probabilities$standardized_ckd_probability
  differences <- result$differences$absolute_risk_difference
  if (any(!is.finite(risks) | risks < -1e-10 | risks > 1 + 1e-10) ||
      any(!is.finite(differences) | abs(differences) > 1 + 1e-10)) {
    stop("Standardized probabilities or risk differences are invalid.")
  }
  occupied_states <- sort(unique(result$occupancy$occupied_state))
  if (!identical(occupied_states, paste0("S", 1:4)) &&
      !identical(occupied_states, paste0("S", 1:5))) stop("Unexpected occupancy state set.")
  occupancy_expected <- expected[, .(occupied_state = occupied_states), by = keys]
  occupancy_keys <- names(occupancy_expected)
  if (is.null(result$occupancy)) stop("State-occupancy output is missing.")
  occupancy_actual <- result$occupancy[, ..occupancy_keys]
  if (anyDuplicated(occupancy_actual) ||
      nrow(data.table::fsetdiff(occupancy_expected, occupancy_actual)) ||
      nrow(data.table::fsetdiff(occupancy_actual, occupancy_expected))) {
    stop("Occupancy output does not cover all model states for every scenario.")
  }
  occupancy <- result$occupancy$state_occupancy_probability
  totals <- result$occupancy[, .(total = sum(state_occupancy_probability)), by = keys]
  ckd <- merge(result$occupancy[occupied_state == "S4"], result$probabilities,
               by = keys, suffixes = c("_occupancy", "_risk"))
  if (any(!is.finite(occupancy) | occupancy < -1e-10 | occupancy > 1 + 1e-10) ||
      any(abs(totals$total - 1) > 1e-8) ||
      any(abs(ckd$state_occupancy_probability - ckd$standardized_ckd_probability) > 1e-10)) {
    stop("Occupancy probabilities must sum to one and S4 must equal the CKD risk.")
  }
  invisible(TRUE)
}

content2_state_occupancy_plot <- function(occupancy, scenario_labels) {
  plot_data <- data.table::copy(occupancy)
  plot_data[, liver_status_scenario := factor(liver_status_scenario,
    levels = names(scenario_labels), labels = unname(scenario_labels))]
  plot_data[, occupied_state := factor(occupied_state, levels = sort(unique(occupied_state)))]
  plot_data[, label := ifelse(state_occupancy_probability >= 0.10,
    sprintf("%.1f%%", 100 * state_occupancy_probability), "")]
  ggplot2::ggplot(plot_data, ggplot2::aes(
    x = liver_status_scenario, y = state_occupancy_probability, fill = occupied_state
  )) + ggplot2::geom_col(width = 0.7, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 3.1, color = "white",
      position = ggplot2::position_stack(vjust = 0.5, reverse = TRUE)) +
    ggplot2::coord_flip(ylim = c(0, 1)) +
    ggplot2::facet_grid(years ~ starting_stage, labeller = ggplot2::labeller(
      starting_stage = c(S1 = "Start: normoglycemia", S2 = "Start: IFG", S3 = "Start: T2DM"),
      years = function(x) paste(x, "years"))) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100*x), "%"),
      breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
    ggplot2::scale_fill_manual(values = c(S1 = "#326A93", S2 = "#996B21", S3 = "#3D7842", S4 = "#A74736", S5 = "#695478"),
      labels = c(S1 = "S1: Normoglycemia", S2 = "S2: IFG", S3 = "S3: T2DM", S4 = "S4: CKD", S5 = "S5: Death"), drop = FALSE) +
    project_labs(title = "Standardized probabilities of occupying all model states",
      subtitle = "Each bar sums to 100%; all starting stages use the same target population",
      caption = paste("CKD is absorbing, so S4 equals the corresponding cumulative CKD risk.",
        "Segments below 10% remain visible without labels; see the table for exact estimates and uncertainty."),
      x = NULL, y = "State occupancy probability", fill = "State") +
    theme_project() + ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme(panel.spacing.x = grid::unit(1.05, "cm"),
      plot.caption = ggplot2::element_text(hjust = 0))
}

content2_standardization_target <- function(panel, covariate_names) {
  source <- data.table::copy(panel)
  data.table::setorder(source, patientid, time_years)
  source[, next_interval_years := data.table::shift(time_years, type = "lead") - time_years,
         by = patientid]
  # Exclude terminal observations: each target must start an observed risk interval.
  target <- source[state %in% 1:3 & is.finite(next_interval_years) & next_interval_years > 0,
                   .SD[1L], by = patientid]
  target <- target[stats::complete.cases(target[, ..covariate_names])]
  if (!nrow(target)) stop("No common standardization target population remains.")
  target
}

content2_liver_status_schedule <- function(scenario, exposure_variable, rule,
                                    reassessment_years, next_interval_years) {
  if (!identical(exposure_variable, "liver_status_dynamic_code") ||
      !scenario %in% c("incident", "remission")) return(NULL)
  require_choice(rule, c("fixed_reassessment", "observed_first_interval"), "liver status prediction rule")
  change_time <- if (identical(rule, "observed_first_interval")) next_interval_years else reassessment_years
  if (length(change_time) != 1L || !is.finite(change_time) || change_time <= 0) {
    stop("A positive first reassessment interval is required for incident/remission prediction.")
  }
  data.table::data.table(
    time = c(0, change_time), variable = exposure_variable,
    value = c(scenario, if (scenario == "incident") "persistent" else "stable_no")
  )
}

content2_standardized_ckd_statistic <- function(
  fit, target, covariate_names, times, scenarios,
  exposure_variable, reference_scenario, age_increment_per_year,
  age_step_years = 1, pci_cutpoints = NULL,
  pathway_mode = c("complete_transition_system", "ckd_paths_only"),
  liver_status_path_rule = "fixed_reassessment", reassessment_years = 1
) {
  pathway_mode <- match.arg(pathway_mode)
  prediction_fit <- if (identical(pathway_mode, "ckd_paths_only")) {
    make_ckd_path_restricted_fit(fit, paste0("^", exposure_variable), ckd_state = 4L)
  } else fit
  # Identical prediction profiles have identical transition probabilities. Retain person weights.
  profile_cols <- unique(c(setdiff(covariate_names, exposure_variable),
    if (length(pci_cutpoints)) "time_years",
    if (liver_status_path_rule == "observed_first_interval") "next_interval_years"))
  target <- if (length(profile_cols)) target[, .(persons = .N), by = profile_cols] else data.table::data.table(persons=nrow(target))
  if (!"time_years" %in% names(target)) target[, time_years := 0]
  if (!"next_interval_years" %in% names(target)) target[, next_interval_years := reassessment_years]
  covariate_names <- setdiff(covariate_names, exposure_variable)
  nstates <- fit$qmodel$nstates
  probability_values <- numeric()
  occupancy_values <- numeric()
  for (time in times) for (scenario in scenarios) {
    individual_risks <- vapply(seq_len(nrow(target)), function(index) {
      covariates <- as.list(target[index, ..covariate_names])
      covariates[[exposure_variable]] <- scenario
      probability <- content2_piecewise_prediction_matrix(
        prediction_fit, t1 = target$time_years[index], horizon = time,
        covariates = covariates,
        age_increment_per_year = age_increment_per_year,
        age_step_years = age_step_years, pci_cutpoints = pci_cutpoints,
        exposure_schedule = content2_liver_status_schedule(
          scenario, exposure_variable, liver_status_path_rule,
          reassessment_years, target$next_interval_years[index]
        )
      )
      as.numeric(probability[1:3, seq_len(nstates)])
    }, numeric(3L * nstates))
    if (is.null(dim(individual_risks))) individual_risks <- matrix(individual_risks, nrow = 3L * nstates)
    if (any(!is.finite(individual_risks))) stop("Non-finite risks in the common target population.")
    mean_occupancy <- matrix(as.vector(individual_risks %*% (target$persons / sum(target$persons))), nrow = 3L, ncol = nstates)
    mean_risks <- mean_occupancy[, 4]
    for (stage in 1:3) for (occupied in seq_len(nstates)) {
      occupancy_values[paste("occupancy", stage, time, scenario, paste0("S", occupied), sep = "|")] <-
        mean_occupancy[stage, occupied]
    }
    for (stage in 1:3) {
      probability_values[paste(
        "probability", stage, time, scenario, sep = "|"
      )] <- mean_risks[stage]
    }
  }
  difference_values <- numeric()
  for (stage in 1:3) for (time in times) {
    reference <- probability_values[paste(
      "probability", stage, time, reference_scenario, sep = "|"
    )]
    for (scenario in setdiff(scenarios, reference_scenario)) {
      difference_values[paste(
        "difference", stage, time, scenario, sep = "|"
      )] <- probability_values[paste(
        "probability", stage, time, scenario, sep = "|"
      )] - reference
    }
  }
  c(probability_values, difference_values, occupancy_values)
}

content2_prediction_support_audit <- function(panel, target, times) {
  maximum_observed_time <- max(panel$time_years)
  maximum_observed_duration <- panel[, .(duration = max(time_years) - min(time_years)),
    by = patientid][, max(duration)]
  data.table::rbindlist(lapply(times, function(horizon) {
    prediction_end <- target$time_years + horizon
    beyond <- prediction_end > maximum_observed_time
    data.table::data.table(years = horizon,
      maximum_observed_model_time = maximum_observed_time,
      maximum_observed_followup_duration = maximum_observed_duration,
      minimum_target_entry_time = min(target$time_years),
      maximum_target_entry_time = max(target$time_years),
      maximum_prediction_end_time = max(prediction_end),
      target_persons_beyond_observed_model_time = sum(beyond),
      target_fraction_beyond_observed_model_time = mean(beyond),
      extrapolated_beyond_observed_followup = any(beyond),
      horizon_exceeds_maximum_observed_duration = horizon > maximum_observed_duration,
      support_interpretation = paste("Time-support audit only; does not establish stage-specific",
        "or liver status-scenario support. All members of the common target remain in the estimand."))
  }))
}

content2_standardized_ckd_probabilities <- function(
  fit, panel, covariate_names, times, scenarios,
  exposure_variable, reference_scenario, age_increment_per_year,
  age_step_years = 1, pci_cutpoints = NULL,
  pathway_mode = c("complete_transition_system", "ckd_paths_only"),
  bootstrap_repetitions, seed, bootstrap_cores = NULL,
  liver_status_path_rule = "fixed_reassessment", reassessment_years = 1,
  bootstrap_function = msm::boot.msm
) {
  pathway_mode <- match.arg(pathway_mode)
  target <- content2_standardization_target(panel, covariate_names)
  support_audit <- content2_prediction_support_audit(panel, target, times)
  statistic_arguments <- list(
    target = target, covariate_names = covariate_names, times = times,
    scenarios = scenarios, exposure_variable = exposure_variable,
    reference_scenario = reference_scenario,
    age_increment_per_year = age_increment_per_year,
    age_step_years = age_step_years, pci_cutpoints = pci_cutpoints,
    pathway_mode = pathway_mode,
    liver_status_path_rule = liver_status_path_rule, reassessment_years = reassessment_years
  )
  point <- do.call(
    content2_standardized_ckd_statistic,
    c(list(fit = fit), statistic_arguments)
  )
  if (bootstrap_repetitions > 0L) {
    if (is.symbol(fit$call$covinits) &&
        identical(as.character(fit$call$covinits), "covinits")) fit$call$covinits <- NULL
    set.seed(seed)
    bootstrap <- bootstrap_function(
      prepare_msm_subject_bootstrap(fit),
      stat = function(refit) do.call(
        content2_standardized_ckd_statistic,
        c(list(fit = restore_msm_bootstrap_markers(refit, fit)), statistic_arguments)
      ),
      B = bootstrap_repetitions, cores = bootstrap_cores, remove.errors = TRUE
    )
    if (length(bootstrap) < 2L || any(!vapply(bootstrap, function(value)
        is.numeric(value) && identical(names(value), names(point)) &&
          length(value) == length(point) && all(is.finite(value)), logical(1)))) {
      stop("Bootstrap statistics must contain every current stage/scenario/RD/occupancy key in order; legacy or incomplete replicates cannot be pooled.")
    }
    bootstrap_matrix <- do.call(rbind, bootstrap)
    if (is.null(dim(bootstrap_matrix)) || !nrow(bootstrap_matrix)) {
      stop("All subject-level model-refit bootstrap replicates failed.")
    }
    lower <- apply(bootstrap_matrix, 2, stats::quantile, 0.025, na.rm = TRUE)
    upper <- apply(bootstrap_matrix, 2, stats::quantile, 0.975, na.rm = TRUE)
    bootstrap_successes <- nrow(bootstrap_matrix)
  } else {
    lower <- stats::setNames(rep(NA_real_, length(point)), names(point))
    upper <- lower
    bootstrap_successes <- 0L
  }
  probability_grid <- data.table::CJ(
    starting_stage_number = 1:3, years = times, liver_status_scenario = scenarios
  )
  probability_grid[, statistic_name := paste(
    "probability", starting_stage_number, years, liver_status_scenario, sep = "|"
  )]
  probability_grid[, `:=`(
    starting_stage = paste0("S", starting_stage_number),
    target_persons = nrow(target),
    standardized_ckd_probability = unname(point[statistic_name]),
    bootstrap_lower = unname(lower[statistic_name]),
    bootstrap_upper = unname(upper[statistic_name]),
    bootstrap_successful_replicates = bootstrap_successes,
    age_update_grid_years = age_step_years,
    prediction_pathway = pathway_mode,
    liver_status_path_rule = if (exposure_variable == "liver_status_dynamic_code") liver_status_path_rule else "constant_binary_state",
    reassessment_years = if (exposure_variable == "liver_status_dynamic_code" && liver_status_path_rule == "fixed_reassessment") reassessment_years else NA_real_,
    estimand = if (identical(pathway_mode, "complete_transition_system")) {
      "covariate-adjusted standardized association through the complete transition system"
    } else {
      "CKD-path-restricted scenario excluding liver status changes to all non-CKD transitions, including death"
    }
  )]
  difference_grid <- data.table::CJ(
    starting_stage_number = 1:3, years = times,
    liver_status_scenario = setdiff(scenarios, reference_scenario)
  )
  difference_grid[, statistic_name := paste(
    "difference", starting_stage_number, years, liver_status_scenario, sep = "|"
  )]
  difference_grid[, `:=`(
    starting_stage = paste0("S", starting_stage_number),
    comparison = paste0(liver_status_scenario, " vs ", reference_scenario),
    target_persons = nrow(target),
    absolute_risk_difference = unname(point[statistic_name]),
    bootstrap_lower = unname(lower[statistic_name]),
    bootstrap_upper = unname(upper[statistic_name]),
    bootstrap_successful_replicates = bootstrap_successes,
    age_update_grid_years = age_step_years,
    prediction_pathway = pathway_mode,
    liver_status_path_rule = if (exposure_variable == "liver_status_dynamic_code") liver_status_path_rule else "constant_binary_state",
    reassessment_years = if (exposure_variable == "liver_status_dynamic_code" && liver_status_path_rule == "fixed_reassessment") reassessment_years else NA_real_,
    estimand = if (identical(pathway_mode, "complete_transition_system")) {
      "covariate-adjusted standardized association through the complete transition system"
    } else {
      "CKD-path-restricted scenario excluding liver status changes to all non-CKD transitions, including death"
    }
  )]
  probability_grid <- merge(probability_grid, support_audit, by = "years", all.x = TRUE, sort = FALSE)
  difference_grid <- merge(difference_grid, support_audit, by = "years", all.x = TRUE, sort = FALSE)
  occupancy_grid <- data.table::rbindlist(lapply(seq_len(fit$qmodel$nstates), function(occupied) {
    table <- data.table::copy(probability_grid)
    table[, occupied_state := paste0("S", occupied)]
    table[, statistic_name := paste("occupancy", starting_stage_number, years,
      liver_status_scenario, occupied_state, sep = "|")]
    table[, `:=`(
      state_occupancy_probability = unname(point[statistic_name]),
      bootstrap_lower = unname(lower[statistic_name]),
      bootstrap_upper = unname(upper[statistic_name])
    )]
    table[, standardized_ckd_probability := NULL]
    table[, c("starting_stage_number", "statistic_name") := NULL]
    table
  }))
  list(
    bootstrap_audit = if (bootstrap_repetitions > 0L) attr(bootstrap, "bootstrap_audit"),
    support_audit = support_audit,
    occupancy = occupancy_grid,
    probabilities = probability_grid[, c(
      "starting_stage_number", "statistic_name"
    ) := NULL],
    differences = difference_grid[, c(
      "starting_stage_number", "statistic_name"
    ) := NULL]
  )
}

extract_content2_exposure_hazards <- function(fit, exposure_prefix) {
  hazards <- flatten_msm_tables(msm::hazard.msm(fit), "covariate")
  result <- hazards[
    transition %chin% c("Normoglycemia - CKD", "IFG - CKD", "T2DM - CKD") &
      grepl(exposure_prefix, covariate)
  ]
  result[, approx_log_se := data.table::fifelse(
    is.finite(L) & is.finite(U) & L > 0 & U > 0,
    (log(U) - log(L)) / (2 * stats::qnorm(0.975)), NA_real_
  )]
  result[, estimability_status := data.table::fifelse(
    !is.finite(approx_log_se) | approx_log_se > 3 | !is.finite(L) | !is.finite(U) |
      (L > 0 & U / L > 1e4),
    "Not estimable: approximate log-SE>3 or CI spans >10^4-fold", "Estimable"
  )]
  result[estimability_status != "Estimable", `:=`(
    HR = NA_real_, L = NA_real_, U = NA_real_
  )]
  result[]
}

fit_content2_sensitivity_model <- function(
  analysis_id, analysis_name, panel, config, qmatrix, model_covariates,
  nuisance_constraints, pci_cutpoints, structural_columns,
  covariate_names, scaling, model_version,
  exposure_prefix, cache_prefix = "content2_sensitivity",
  panel_transform = NULL, transform_id = "none",
  retain_model_objects = FALSE
) {
  structural_panel <- select_complete_longitudinal_sequences(
    panel, c(structural_columns, covariate_names))
  if (!nrow(structural_panel)) stop("No eligible sensitivity panel remains after structural/complete-case selection.")
  scientific_cache_version <- if (!is.null(config$model$scientific_cache_version)) {
    config$model$scientific_cache_version
  } else "content2_scientific_cache_version_missing"
  panel_fingerprint <- analysis_fingerprint(
    files = config$paths$tongren_long_clean_rds,
    configuration = list(
      scientific_cache_version = scientific_cache_version,
      analysis_id = analysis_id, implementation = "content2_sensitivity_panel_v2",
      structural_panel_hash = object_md5(structural_panel),
      variables = covariate_names
    ),
    packages = "data.table"
  )
  panels_unscaled <- list(structural_panel)
  # The terminal observation opens no risk interval. Copy a missing terminal
  # nuisance value from its immediately preceding risk start so msm cannot
  # silently omit an outcome row. No missing risk-start value is filled here.
  panels_unscaled <- lapply(panels_unscaled, function(candidate) {
    candidate <- data.table::copy(candidate)
    candidate[, (covariate_names) := lapply(.SD, function(value) {
      if (.N >= 2L && is.na(value[.N])) value[.N] <- value[.N - 1L]
      value
    }), by = patientid, .SDcols = covariate_names]
    candidate
  })
  for (candidate in panels_unscaled) {
    if (!content2_structural_columns_identical(candidate, structural_panel, structural_columns))
      stop("Sensitivity preparation changed a structural variable.")
    starts <- candidate[, .SD[seq_len(.N - 1L)], by = patientid]
    if (anyNA(starts[, ..covariate_names]))
      stop("Sensitivity panel has a risk-start covariate missing.")
  }
  if (!is.null(panel_transform)) {
    panels_unscaled <- lapply(panels_unscaled, panel_transform)
  }
  extra_continuous <- setdiff(covariate_names,
    c("sex_male", "assay_period_late", scaling$variable))
  if (length(extra_continuous)) {
    extra_scaling <- data.table::rbindlist(lapply(extra_continuous, function(variable) {
      data.table::data.table(variable = variable,
        mean = mean(structural_panel[[variable]], na.rm = TRUE),
        sd = stats::sd(structural_panel[[variable]], na.rm = TRUE))
    }))
    scaling <- data.table::rbindlist(list(scaling, extra_scaling))
  }
  if (scaling[variable %in% covariate_names &
      (!is.finite(mean) | !is.finite(sd) | sd <= 0), .N]) {
    stop("Invalid sensitivity covariate scaling parameters.")
  }
  scaled_panels <- lapply(panels_unscaled, function(candidate) {
    apply_primary_scaling(
      candidate, scaling[variable %in% covariate_names],
      covariate_names
    )
  })
  model_fingerprint <- analysis_fingerprint(
    files = config$paths$tongren_long_clean_rds,
    configuration = list(
      scientific_cache_version = scientific_cache_version,
      analysis_id = analysis_id,
      model_version = model_version,
      likelihood_version = content2_markov_likelihood_version(),
      panel_transform = transform_id,
      prepared_panel = panel_fingerprint,
      panel_hashes = vapply(scaled_panels, object_md5, character(1)),
      qmatrix = qmatrix,
      covariates = lapply(model_covariates, function(formula) {
        paste(deparse(formula), collapse = " ")
      }),
      constraint = nuisance_constraints, pci = pci_cutpoints
    ),
    packages = c("msm", "data.table")
  )
  stopifnot(length(scaled_panels) == 1L)
  fit_one <- function(index) {
    current_fingerprint <- object_md5(list(
      parent = model_fingerprint, panel_index = index,
      panel = object_md5(scaled_panels[[index]])
    ))
    model_path <- file.path(
      config$paths$cache_dir, "models",
      sprintf("%s_%s.rds", cache_prefix, analysis_id)
    )
    result <- tryCatch({
      cached <- read_model_cache(model_path)
      cached_ok <- !is.null(cached) &&
        identical(attr(cached, "analysis_version"), model_version) &&
        cache_has_fingerprint(cached, current_fingerprint) &&
        content2_fit_uses_current_likelihood(
          cached, piecewise = !is.null(pci_cutpoints)
        ) &&
        !isTRUE(config$model$refit_content2_models) &&
        msm_fit_passes_gate(cached)
      fitted <- if (cached_ok) cached else {
        attempt <- fit_stage_model_multistart_shared(
          scaled_panels[[index]], qmatrix, model_covariates, config,
          constraint = nuisance_constraints, pci_cutpoints = pci_cutpoints,
          candidate_cache_prefix = file.path(
            RUN_SCRATCH_PATH, "fit_candidates",
            sprintf("%s_%s", cache_prefix, analysis_id)
          ),
          fingerprint = current_fingerprint,
          default_cache_slug = paste0(cache_prefix, "_candidate")
        )
        save_csv_utf8(attempt$diagnostics, file.path(
          config$paths$results_dir, "tables",
          sprintf("%s_%s_optimizer_diagnostics.csv", cache_prefix, analysis_id)
        ))
        if (is.null(attempt$fit)) stop(content2_failure_summary(attempt$diagnostics))
        attempt$fit
      }
      attr(fitted, "analysis_version") <- model_version
      attr(fitted, "content2_age_covariate_strategy") <- transform_id
      fitted <- stamp_analysis_fingerprint(fitted, current_fingerprint)
      save_rds_atomic(compact_msm_for_storage(fitted), model_path)
      list(fit = fitted, error = "")
    }, error = function(error) list(fit = NULL, error = conditionMessage(error)))
    result
  }
  fit_results <- analysis_lapply(
    seq_along(scaled_panels), fit_one,
    workers = analysis_worker_count(
      configured = config$model$sensitivity_parallel_cores,
      tasks = length(scaled_panels),
      reserve_cores = config$model$parallel_reserve_cores,
      auto_max_cores = config$model$parallel_auto_max_cores
    )
  )
  fits <- lapply(fit_results, `[[`, "fit")
  errors <- vapply(fit_results, `[[`, character(1), "error")
  passed <- !any(vapply(fits, is.null, logical(1)))
  hazards <- if (passed) {
    model_hazards <- single_model_hazards(fits)
    extracted <- model_hazards[
      transition %chin% c("Normoglycemia - CKD", "IFG - CKD", "T2DM - CKD") &
        grepl(exposure_prefix, covariate)
    ]
    extracted[, analysis := analysis_name]
    extracted
  } else data.table::data.table()
  summary <- data.table::data.table(
    analysis = analysis_name,
    persons = data.table::uniqueN(structural_panel$patientid),
    rows = nrow(structural_panel),
    persons_reaching_ckd = structural_panel[
      state == 4L, data.table::uniqueN(patientid)
    ],
    missing_data_method = "partner_completed_panel",
    age_covariate_strategy = transform_id,
    panels_planned = length(scaled_panels),
    panels_used = if (passed) length(fits) else sum(!vapply(fits, is.null, logical(1))),
    full_prespecified_model_converged = passed,
    failure_reason = paste(errors[nzchar(errors)], collapse = " | ")
  )
  output <- list(summary = summary, hazards = hazards)
  if (isTRUE(retain_model_objects) && passed) {
    output$fits <- fits
    output$panels <- scaled_panels
  }
  rm(fits, scaled_panels, panels_unscaled)
  invisible(gc(verbose = FALSE))
  output
}

build_outcome_specific_panel <- function(
  data, config, absorbed_column, observed_column
) {
  panel_source <- data.table::copy(data[exam_date <= config$definitions$followup_end])
  require_columns(
    panel_source, c(absorbed_column, observed_column), "outcome-specific clean data"
  )
  data.table::setorder(panel_source, patientid, exam_date)
  panel_source[, outcome_absorbed := get(absorbed_column) %in% TRUE]
  panel_source[, outcome_observed := get(observed_column) %in% TRUE]
  panel_source[, valid_followup_state := outcome_absorbed | !is.na(glycemia_state)]
  panel_source[, valid_baseline_visit :=
    age >= config$definitions$adult_age_min & !outcome_absorbed & outcome_observed &
      !is.na(glycemia_state) & !is.na(liver_status)]
  panel_source[, later_valid_visit := rev(cummax(rev(data.table::shift(
    valid_followup_state, type = "lead", fill = FALSE
  )))) > 0, by = patientid]
  if (isTRUE(config$definitions$supports_death)) {
    require_columns(panel_source, "death_date", "Kailuan outcome-specific data")
    panel_source[, later_valid_visit := later_valid_visit | death_within_followup(exam_date, death_date, config)]
  }
  baselines <- panel_source[
    valid_baseline_visit & later_valid_visit,
    .(baseline_date = exam_date[1]), by = patientid
  ]
  if (!nrow(baselines)) return(empty_multistate_panel(panel_source))
  panel <- merge(panel_source, baselines, by = "patientid")
  panel <- panel[exam_date >= baseline_date & valid_followup_state]
  panel[, state := data.table::fcase(
    outcome_absorbed, 4L,
    !outcome_observed & glycemia_state == "Normoglycemia", 91L,
    !outcome_observed & glycemia_state == "IFG", 92L,
    !outcome_observed & glycemia_state == "T2DM", 93L,
    glycemia_state == "Normoglycemia", 1L,
    glycemia_state == "IFG", 2L,
    glycemia_state == "T2DM", 3L,
    default = NA_integer_
  )]
  panel <- panel[, {
    first_absorbing <- which(state == 4L)
    .SD[seq_len(if (length(first_absorbing)) first_absorbing[1] else .N)]
  }, by = patientid]
  panel[, obstype := 1L]
  panel <- append_exact_death_rows(panel, config)
  panel[, `:=`(
    time_years = as.numeric(exam_date - baseline_date) / 365.25,
    state = as.integer(state)
  )]
  panel <- panel[, if (.N >= 2) .SD, by = patientid]
  validate_content1_interval_observation_contract(panel)
  panel
}

apply_primary_scaling <- function(panel, scaling, primary_covariates) {
  scaled <- data.table::copy(panel)
  for (variable in scaling$variable) {
    center <- scaling[["mean"]][scaling[["variable"]] == variable]
    spread <- scaling[["sd"]][scaling[["variable"]] == variable]
    scaled[, (variable) := (get(variable) - center) / spread]
  }
  require_columns(scaled, primary_covariates, "scaled sensitivity panel")
  scaled
}

single_panel_predictions <- function(results) {
  stopifnot(length(results) == 1L)
  result <- results[[1L]]
  for (name in intersect(c("occupancy", "probabilities", "differences"), names(result))) {
    if (!is.null(result[[name]])) {
      result[[name]] <- data.table::copy(result[[name]])
      result[[name]][, panels_used := 1L]
    }
  }
  result
}

# ---- Content 2: protocol completion ----
# Content-2 protocol additions. Group definitions are fixed at analysis entry.
# No function in this file starts an analysis merely by being sourced.
content2_subgroup_definitions <- function(config) {
  x <- config$content2_subgroups
  stopifnot(is.finite(x$age_cutoff), is.finite(x$bmi_obesity_cutoff),
            is.finite(x$sbp_cutoff), is.finite(x$dbp_cutoff))
  data.table::data.table(
    subgroup = c("age", "sex", "obesity", "hypertension"),
    group0 = c(paste0("Age <", x$age_cutoff), "Female",
      paste0("BMI <", x$bmi_obesity_cutoff), "No measured hypertension"),
    group1 = c(paste0("Age >=", x$age_cutoff), "Male",
      paste0("BMI >=", x$bmi_obesity_cutoff), "Measured hypertension"),
    definition = c(paste0("Age at content-2 entry; cutoff ", x$age_cutoff, " years"),
      "Observed sex at content-2 entry; female=0, male=1",
      paste0("Observed BMI at content-2 entry; BMI stratum >=", x$bmi_obesity_cutoff, " kg/m2"),
      paste0("Observed entry SBP >=", x$sbp_cutoff, " or DBP >=", x$dbp_cutoff,
        " mmHg; medication/history unavailable; negative requires both measurements")),
    definition_time = "First eligible content-2 visit; fixed for all subsequent intervals",
    missing_group_rule = "Exclude from this subgroup analysis only; never impute group membership"
  )
}

content2_subgroup_membership <- function(panel, config) {
  require_columns(panel, c("patientid", "time_years", "age", "sex_male", "bmi", "sbp", "dbp"))
  d <- data.table::copy(panel)
  data.table::setorder(d, patientid, time_years)
  base <- d[, .SD[1L], by = patientid]
  x <- config$content2_subgroups
  htn <- data.table::fcase(
    (!is.na(base$sbp) & base$sbp >= x$sbp_cutoff) |
      (!is.na(base$dbp) & base$dbp >= x$dbp_cutoff), 1L,
    !is.na(base$sbp) & !is.na(base$dbp), 0L, default = NA_integer_)
  groups <- list(age = as.integer(base$age >= x$age_cutoff),
    sex = ifelse(base$sex_male %in% c(0, 1), as.integer(base$sex_male), NA_integer_),
    obesity = as.integer(base$bmi >= x$bmi_obesity_cutoff), hypertension = htn)
  data.table::rbindlist(lapply(names(groups), function(key) data.table::data.table(
    patientid = base$patientid, subgroup = key, group = groups[[key]],
    analysis_entry_time = base$time_years)))
}

content2_early_ckd_exclusion <- function(panel, window_years = 1) {
  stopifnot(length(window_years) == 1L, is.finite(window_years), window_years > 0)
  d <- data.table::copy(panel)
  data.table::setorder(d, patientid, time_years)
  audit <- d[, .(analysis_entry_time = time_years[1L],
    first_observed_ckd_time = if (any(state == 4L)) min(time_years[state == 4L]) else NA_real_),
    by = patientid]
  audit[, time_from_analysis_entry := first_observed_ckd_time - analysis_entry_time]
  audit[, excluded := !is.na(time_from_analysis_entry) &
    time_from_analysis_entry >= 0 & time_from_analysis_entry <= window_years]
  list(panel = d[!patientid %in% audit[excluded == TRUE, patientid]], audit = audit)
}

# Audit all recorded clean visits through the original endpoint, including visits
# omitted from the model because glycemia/exposure could not be determined.
# This does not assume annual attendance in an irregular health-check cohort.
content2_complete_repeated_measurements <- function(
    clean_data, content1_panel, analysis_panel, covariates, dynamic = TRUE) {
  require_columns(clean_data, c("patientid", "exam_date", "fpg", "glycemia_state",
    "liver_status", "liver_status_dynamic", "ckd_analysis_state_observed", "ckd_analysis_absorbed", covariates))
  entry <- analysis_panel[, .(entry_date = min(exam_date)), by = patientid]
  ending <- clean_data[, .(end_date = max(exam_date)), by = patientid]
  ckd_end <- content1_panel[state == 4L, .(ckd_end = min(exam_date)), by = patientid]
  ending <- merge(ending, ckd_end, by = "patientid", all.x = TRUE)
  ending[!is.na(ckd_end), end_date := pmin(end_date, ckd_end)]
  window <- merge(entry, ending[, .(patientid, end_date)], by = "patientid")
  visits <- merge(data.table::copy(clean_data), window, by = "patientid")
  visits <- visits[exam_date >= entry_date & exam_date <= end_date]
  # Absorbing terminal row opens no new risk interval and requires only renal status.
  visits[, renal_complete := ckd_analysis_state_observed %in% TRUE]
  visits[, absorbing := ckd_analysis_absorbed %in% TRUE]
  visits[, exposure_complete := !is.na(liver_status) & (!dynamic | !is.na(liver_status_dynamic))]
  visits[, glycemia_complete := !is.na(fpg) & !is.na(glycemia_state)]
  visits[, covariates_complete := stats::complete.cases(.SD), .SDcols = covariates]
  audit <- visits[, .(recorded_visits = .N,
    missing_renal_visits = sum(!renal_complete),
    missing_exposure_visits = sum(!absorbing & !exposure_complete),
    missing_glycemia_visits = sum(!absorbing & !glycemia_complete),
    missing_covariate_risk_starts = sum(exam_date < end_date & !absorbing & !covariates_complete)),
    by = patientid]
  audit[, eligible := recorded_visits >= 2L & missing_renal_visits == 0L &
    missing_exposure_visits == 0L & missing_glycemia_visits == 0L &
    missing_covariate_risk_starts == 0L]
  list(panel = data.table::copy(analysis_panel[patientid %in% audit[eligible == TRUE, patientid]]),
       audit = audit)
}

content2_subgroup_support <- function(panel, exposure_variable, scenarios) {
  d <- data.table::copy(panel)
  data.table::setorder(d, patientid, time_years)
  d[, `:=`(next_state = data.table::shift(state, type = "lead"),
    interval_years = data.table::shift(time_years, type = "lead") - time_years), by = patientid]
  d <- d[is.finite(interval_years) & interval_years > 0]
  d[, exposure := as.character(get(exposure_variable))]
  observed <- d[, .(persons = data.table::uniqueN(patientid), intervals = .N,
    observed_interval_years = sum(interval_years),
    observed_ckd_endpoints = sum(next_state == 4L)), by = .(state, exposure)]
  grid <- data.table::CJ(state = c(1:3, 91:93), exposure = scenarios)
  out <- merge(grid, observed, by = c("state", "exposure"), all.x = TRUE)
  for (v in c("persons", "intervals", "observed_interval_years", "observed_ckd_endpoints"))
    data.table::set(out, which(is.na(out[[v]])), v, 0)
  out[, interpretation := "Observed visit intervals/endpoints; not exact latent transition counts"]
  out
}

content2_ckd_coefficient_components <- function(fit, exposure_levels) {
  labels <- rownames(msm::hazard.msm(fit)[[1L]])
  paths <- match(c("Normoglycemia - CKD", "IFG - CKD", "T2DM - CKD"), labels)
  if (anyNA(paths)) stop("Subgroup model does not expose all three CKD paths.")
  stats::setNames(lapply(exposure_levels, function(exposure) {
    position <- match(exposure, fit$qcmodel$covlabels)
    if (is.na(position)) stop("Subgroup exposure coefficient absent: ", exposure)
    indices <- fit$qmodel$npars + (position - 1L) * length(labels) + paths
    list(beta = as.numeric(fit$estimates[indices]), covariance = fit$covmat[indices, indices, drop = FALSE])
  }), exposure_levels)
}

# The two strata contain independent participants, so their variances add.
content2_subgroup_comparisons <- function(components0, components1, exposure_levels) {
  stopifnot(length(components0) == 1L, length(components1) == 1L)
  data.table::rbindlist(lapply(exposure_levels, function(exposure) {
    g0 <- components0[[1L]][[exposure]]
    g1 <- components1[[1L]][[exposure]]
    difference <- g1$beta - g0$beta
    covariance <- g1$covariance + g0$covariance
    data.table::rbindlist(lapply(list(1L, 2L, 3L, 1:3), function(paths) {
      test <- single_model_wald(difference[paths], covariance[paths, paths, drop = FALSE])
      data.table::data.table(covariate = exposure,
        comparison_scope = if (length(paths) == 1L) paste0("S", paths, " to CKD") else "Joint: all 3 CKD paths",
        test = "Between-stratum coefficient difference; Wald (group1-group0)",
        F = unname(test[["F"]]), df1 = unname(test[["df1"]]), df2 = unname(test[["df2"]]),
        p_value = unname(test[["p_value"]]), panels_used = 1L)
    }))
  }))
}

run_content2_subgroups <- function(panel, config, qmatrix, primary_covariates, scaling,
    pci_cutpoints, structural_columns, model_version, exposure_variable,
    exposure_levels, scenarios, covariate_specification,
    cache_prefix, skip = FALSE, fit_function = fit_content2_sensitivity_model) {
  definitions <- content2_subgroup_definitions(config)
  membership <- content2_subgroup_membership(panel, config)
  statuses <- hazards <- support <- comparisons <- list()
  for (key in definitions$subgroup) {
    group_components <- vector("list", 2L)
    for (g in 0:1) {
      ids <- membership[subgroup == key & group == g, patientid]
      current <- data.table::copy(panel[patientid %in% ids])
      covariates <- if (key == "sex") setdiff(primary_covariates, "sex_male") else primary_covariates
      label <- definitions[subgroup == key, if (g == 0L) group0 else group1]
      audit <- content2_subgroup_support(current, exposure_variable, scenarios)
      audit[, `:=`(subgroup = key, group = g, group_label = label)]
      support[[length(support) + 1L]] <- audit
      status <- data.table::data.table(subgroup = key, group = g, group_label = label,
        persons = data.table::uniqueN(current$patientid), rows = nrow(current),
        persons_reaching_ckd = data.table::uniqueN(current[state == 4L, patientid]),
        missing_group_persons = membership[subgroup == key & is.na(group), .N],
        adjustment_covariates = paste(covariates, collapse = ", "),
        panels_planned = 1L,
        panels_used = 0L, execution_status = "not_run_this_render", failure_reason = "Not run in this render")
      if (!skip) {
        result <- tryCatch({
          if (!nrow(current) || !any(current$state == 4L)) stop("No participants or CKD endpoints in stratum.")
          risk_rows <- current[, .SD[seq_len(.N - 1L)], by = patientid]
          absent <- setdiff(scenarios, unique(as.character(risk_rows[[exposure_variable]])))
          if (length(absent)) stop("Required exposure levels absent: ", paste(absent, collapse = ", "))
          constant <- covariates[vapply(covariates, function(v)
            data.table::uniqueN(risk_rows[[v]][!is.na(risk_rows[[v]])]) < 2L, logical(1))]
          if (length(constant)) stop("Non-estimable adjustment covariates: ", paste(constant, collapse = ", "))
          fit_function(analysis_id = paste(key, g, sep = "_"), analysis_name = label,
            panel = current, config = config, qmatrix = qmatrix,
            model_covariates = covariate_specification(qmatrix, covariates),
            nuisance_constraints = make_all_transition_nuisance_constraints(qmatrix, covariates),
            pci_cutpoints = pci_cutpoints, structural_columns = structural_columns,
            covariate_names = covariates, scaling = scaling,
            model_version = paste0(model_version, "_subgroups_v1"),
            exposure_prefix = paste0("^", exposure_variable),
            cache_prefix = cache_prefix, retain_model_objects = TRUE)
        }, error = identity)
        if (inherits(result, "error")) {
          status[, `:=`(execution_status = "failed", failure_reason = conditionMessage(result))]
        } else {
          status[, `:=`(persons = result$summary$persons, rows = result$summary$rows,
            persons_reaching_ckd = result$summary$persons_reaching_ckd,
            panels_used = result$summary$panels_used,
            execution_status = if (isTRUE(result$summary$full_prespecified_model_converged)) "completed" else "failed",
            failure_reason = result$summary$failure_reason)]
          if (status$execution_status == "completed") {
            extracted <- tryCatch(lapply(result$fits,
              content2_ckd_coefficient_components, exposure_levels = exposure_levels), error = identity)
            if (inherits(extracted, "error")) {
              status[, `:=`(execution_status = "failed", failure_reason = conditionMessage(extracted))]
            } else {
              h <- data.table::copy(result$hazards)
              h[, `:=`(subgroup = key, group = g, group_label = label)]
              hazards[[length(hazards) + 1L]] <- h
              group_components[[g + 1L]] <- extracted
            }
          }
        }
        rm(result)
      }
      statuses[[length(statuses) + 1L]] <- status
    }
    test <- tryCatch({
      if (any(vapply(group_components, is.null, logical(1)))) stop("Both strata must pass all planned fits.")
      content2_subgroup_comparisons(group_components[[1]], group_components[[2]], exposure_levels)
    }, error = identity)
    if (inherits(test, "error")) {
      reason <- conditionMessage(test)
      test <- data.table::CJ(covariate = exposure_levels,
        comparison_scope = c(paste0("S", 1:3, " to CKD"), "Joint: all 3 CKD paths"))
      test[, `:=`(p_value = NA_real_, execution_status = if (skip) "not_run_this_render" else "not_estimable",
        failure_reason = reason)]
    } else test[, `:=`(execution_status = ifelse(is.finite(p_value), "completed", "not_estimable"),
      failure_reason = ifelse(is.finite(p_value), "", "Singular or non-finite contrast covariance"))]
    test[, subgroup := key]
    comparisons[[length(comparisons) + 1L]] <- test
  }
  list(definitions = definitions, status = data.table::rbindlist(statuses, fill = TRUE),
    hazards = if (length(hazards)) data.table::rbindlist(hazards, fill = TRUE) else
      data.table::data.table(subgroup = character(), group = integer(), group_label = character(),
        covariate = character(), transition = character(), HR = numeric(), L = numeric(), U = numeric()),
    support = data.table::rbindlist(support),
    comparisons = data.table::rbindlist(comparisons, fill = TRUE))
}

validate_content2_formal_intervals <- function(result, required_panels, minimum_successes) {
  for (component in c("probabilities", "differences", "occupancy")) {
    x <- result[[component]]
    require_columns(x, c("bootstrap_lower", "bootstrap_upper", "panels_used",
      "bootstrap_successful_replicates"), paste("Formal", component))
    if (!nrow(x) || any(!is.finite(x$bootstrap_lower) | !is.finite(x$bootstrap_upper)) ||
        any(x$bootstrap_lower > x$bootstrap_upper) ||
        any(x$panels_used != required_panels) ||
        any(x$bootstrap_successful_replicates < minimum_successes))
      stop("Formal ", component, " intervals incomplete: all current scenarios and the analysis panel need finite intervals and sufficient successful replicates.")
  }
  invisible(TRUE)
}

# ---- Content 2: dynamic liver status model ----
# Content 2 dynamic-liver status Markov functions.
# Sourced by the 04 report; model orchestration remains visible in the Rmd.


prepare_content2_panel <- function(content1_panel, config) {
  panel <- data.table::copy(content1_panel)
  data.table::setorder(panel, patientid, time_years)
  # 每人从首次“动态 liver status 可判定且尚未吸收”的访视开始；之后不删除中间访视，
  # 防止把未知暴露的前后区间拼接在一起。
  panel <- panel[, {
    start_index <- which(!is.na(liver_status_dynamic) & state %in% 1:3)
    if (!length(start_index)) .SD[0] else .SD[start_index[1]:.N]
  }, by = patientid]
  if (!nrow(panel)) {
    panel <- content1_panel[0]
    panel[, liver_status_dynamic_code := factor(character(),levels=c("stable_no","incident","remission","persistent"))]
    data.table::setattr(panel,"dynamic_exposure_missing_audit",data.table::data.table(
      patientid=character(),first_interior_missing_row=integer(),intervals_retained_before_first_missing=integer(),
      terminal_missing_does_not_open_interval=logical()))
    return(panel)
  }
  absorbing_states <- c(4L, if (isTRUE(config$definitions$supports_death)) 5L)
  # 第一次进入当前队列支持的吸收状态即结束。
  panel <- panel[, {
    absorbing_index <- which(state %in% absorbing_states)
    end_index <- if (length(absorbing_index)) absorbing_index[1] else .N
    .SD[seq_len(end_index)]
  }, by = patientid]
  panel[, liver_status_dynamic_code := data.table::fcase(
    liver_status_dynamic == "Stable no liver status", "stable_no",
    liver_status_dynamic == "Incident liver status", "incident",
    liver_status_dynamic == "liver status remission", "remission",
    liver_status_dynamic == "Persistent liver status", "persistent",
    default = NA_character_
  )]
  exposure_missing_audit <- panel[, {
    row_index <- seq_len(.N)
    transient <- state %in% c(1:3, 91:93)
    interior_missing <- which(
      row_index > 1L & row_index < .N & transient & is.na(liver_status_dynamic_code)
    )
    terminal_missing <- .N >= 2L && transient[.N] &&
      is.na(liver_status_dynamic_code[.N]) && !length(interior_missing)
    .(
      first_interior_missing_row = if (length(interior_missing)) interior_missing[1] else NA_integer_,
      intervals_retained_before_first_missing = if (length(interior_missing)) {
        max(0L, interior_missing[1] - 1L)
      } else NA_integer_,
      terminal_missing_does_not_open_interval = terminal_missing
    )
  }, by = patientid]
  # 暴露缺失的访视可以作为上一已知区间终点，但不能开启下一区间。首次
  # 后续缺失处截尾，保留其前全部有效区间；不会再因一次缺失删除整个人。
  panel <- panel[, {
    row_index <- seq_len(.N)
    missing_exposure_start <- which(
      row_index > 1L & row_index < .N & state %in% c(1:3, 91:93) &
        is.na(liver_status_dynamic_code)
    )
    end_index <- if (length(missing_exposure_start)) missing_exposure_start[1] else .N
    .SD[seq_len(end_index)]
  }, by = patientid]
  # 截尾行或自然末次访视不再开启风险区间。只把暴露编码复制到最后一行以
  # 满足 msm 数据完整性；这不是把未知暴露带入任何后续风险区间。
  panel[, liver_status_dynamic_code := {
    value <- liver_status_dynamic_code
    if (.N >= 2L && is.na(value[.N])) value[.N] <- value[.N - 1L]
    value
  }, by = patientid]
  # 吸收结局行同样不再开启风险区间；仅为满足模型数据完整性，在该终末行
  # 混杂变量缺失时复制紧邻区间起点值。一般中间缺失绝不使用 LOCF。
  terminal_columns <- unique(c("liver_status_dynamic_code", config$content2_covariates))
  panel[, (terminal_columns) := lapply(.SD, function(x) {
    if (.N >= 2 && state[.N] %in% absorbing_states && is.na(x[.N])) x[.N] <- x[.N - 1]
    x
  }), by = patientid, .SDcols = terminal_columns]
  panel <- panel[, if (.N >= 2) .SD, by = patientid]
  # 保留内容一的分析基线时间原点。在分段常数模型中，
  # pci 切点必须仍表示“距内容一基线的预设切点年数”，不能改成
  # “距首个动态 liver status 区间的年数”。齐性模型下保留原点不影响强度。
  panel[, liver_status_dynamic_code := factor(
    liver_status_dynamic_code,
    levels = c("stable_no", "incident", "remission", "persistent")
  )]
  attr(panel, "dynamic_exposure_missing_audit") <- exposure_missing_audit
  panel
}


make_content2_covariate_specification <- function(qmatrix, primary_covariates) {
  transitions <- allowed_transition_names(qmatrix)
  adjusted_formula <- stats::as.formula(paste(
    "~ liver_status_dynamic_code +", paste(primary_covariates, collapse = " + ")
  ))
  stats::setNames(lapply(transitions, function(transition) {
    adjusted_formula
  }), transitions)
}

build_prior_liver_status_interval_panel <- function(panel, primary_covariates) {
  # 方案规定的风险集是“既往存在liver status者”。因此只保留区间起点动态状态
  # 明确为缓解或持续的相邻观察区间。每个区间作为一个两行panel序列，保留
  # 原始起止时间与起止状态；绝不删除中间访视后把不相邻状态拼成新区间。
  source <- data.table::copy(panel)
  data.table::setorder(source, patientid, time_years)
  interval_panel <- source[, {
    if (.N < 2L) {
      .SD[0]
    } else {
      pieces <- vector("list", .N - 1L)
      for (index in seq_len(.N - 1L)) {
        exposure <- as.character(liver_status_dynamic_code[index])
        if (!state[index] %in% 1:3 ||
            !exposure %chin% c("persistent", "remission")) next
        interval <- .SD[c(index, index + 1L)]
        interval[, interval_id := paste(patientid[1], index, sep = "__")]
        interval[, prior_liver_status_exposure := factor(
          exposure, levels = c("persistent", "remission")
        )]
        # msm使用区间起点协变量；复制到终点行只为满足数据完整性，该终点行
        # 不开启新的风险区间。
        for (variable in c("prior_liver_status_exposure", primary_covariates)) {
          interval[2, (variable) := interval[1, get(variable)]]
        }
        pieces[[index]] <- interval
      }
      data.table::rbindlist(pieces, fill = TRUE)
    }
  }, by = patientid]
  if (!nrow(interval_panel)) return(interval_panel)
  interval_panel[, patientid_original := patientid]
  interval_panel[, patientid := interval_id]
  required <- c(
    "state", "time_years", "obstype", "prior_liver_status_exposure", primary_covariates
  )
  valid_intervals <- interval_panel[, .(
    valid = .N == 2L && all(stats::complete.cases(.SD))
  ), by = patientid, .SDcols = required][valid == TRUE, patientid]
  interval_panel[patientid %chin% valid_intervals]
}

# ---- Content 2: binary liver status model ----
# Content 2 binary-liver status Markov functions.
# Sourced by the 04B report; model orchestration remains visible in the Rmd.


prepare_content2_binary_panel <- function(content1_panel, config) {
  panel <- data.table::copy(content1_panel)
  data.table::setorder(panel, patientid, time_years)
  require_columns(panel, "liver_status", "content-1 panel for binary liver status model")
  panel[, liver_status_binary := as.logical(liver_status)]
  # 内容一基线已要求 liver status 可判定，因此这里不改变基线和时间零点。
  # 之后不删除中间未知暴露访视，防止把其前后区间拼接在一起。
  panel <- panel[, {
    start_index <- which(!is.na(liver_status_binary) & state %in% 1:3)
    if (!length(start_index)) .SD[0] else .SD[start_index[1]:.N]
  }, by = patientid]
  if (!nrow(panel)) {
    panel <- content1_panel[0]
    panel[, `:=`(liver_status_binary=logical(),liver_status_binary_code=factor(character(),levels=c("no_liver_status","liver_status")))]
    return(panel)
  }
  absorbing_states <- c(4L, if (isTRUE(config$definitions$supports_death)) 5L)
  # 第一次进入当前队列支持的吸收状态即结束。
  panel <- panel[, {
    absorbing_index <- which(state %in% absorbing_states)
    end_index <- if (length(absorbing_index)) absorbing_index[1] else .N
    .SD[seq_len(end_index)]
  }, by = patientid]
  panel[, liver_status_binary_code := data.table::fcase(
    liver_status_binary %in% FALSE, "no_liver_status",
    liver_status_binary %in% TRUE, "liver_status",
    default = NA_character_
  )]
  # 暴露缺失的访视仍可作为上一个已知暴露区间的终点，但不能开启下一个
  # 风险区间。因此在首个后续 liver status 缺失访视处结束该人随访：保留此前所有
  # 区间，不跨越缺失，不插补暴露，也不因一次后续缺失删掉整名参与者。
  panel <- panel[, {
    missing_exposure_start <- which(
      seq_len(.N) > 1L & seq_len(.N) < .N &
        state %in% c(1:3, 91:93) & is.na(liver_status_binary_code)
    )
    end_index <- if (length(missing_exposure_start)) {
      missing_exposure_start[1]
    } else .N
    .SD[seq_len(end_index)]
  }, by = patientid]
  # 截断后的最后一行不再开启风险区间；仅为满足 msm 数据完整性，将紧邻
  # 区间起点的暴露编码复制到该终末行。这不构成对后续暴露的 LOCF。
  panel[, liver_status_binary_code := {
    value <- liver_status_binary_code
    if (.N >= 2L && is.na(value[.N])) value[.N] <- value[.N - 1L]
    value
  }, by = patientid]
  panel <- panel[, if (.N >= 2) .SD, by = patientid]
  # 保留内容一的分析基线时间原点。在分段常数模型中，pci 切点仍表示
  # “距内容一基线的预设切点年数”。齐性模型下保留原点不影响强度。
  panel[, liver_status_binary_code := factor(
    liver_status_binary_code,
    levels = c("no_liver_status", "liver_status")
  )]
  panel
}


make_content2_binary_covariate_specification <- function(qmatrix, primary_covariates) {
  transitions <- allowed_transition_names(qmatrix)
  adjusted_formula <- stats::as.formula(paste(
    "~ liver_status_binary_code +", paste(primary_covariates, collapse = " + ")
  ))
  stats::setNames(lapply(transitions, function(transition) {
    adjusted_formula
  }), transitions)
}

# ---- Subject-level bootstrap ----
tongren_bounded_mclapply <- function(X, FUN, ..., mc.cores, mc.preschedule = FALSE) {
  # Release unreachable fitting environments before workers inherit the R heap.
  invisible(gc())
  values <- parallel::mclapply(
    X, FUN, ..., mc.cores = mc.cores, mc.preschedule = mc.preschedule,
    mc.set.seed = FALSE
  )
  missing <- vapply(values, is.null, logical(1))
  if (any(missing)) values[missing] <- lapply(X[missing], FUN, ...)
  values
}

prepare_msm_subject_bootstrap <- function(fit) {
  bootstrap_fit <- fit
  cutpoint_codes <- c(attr(fit, "content1_piecewise_cutpoint_code"),
    attr(fit, "content2_piecewise_cutpoint_code"))
  if (length(cutpoint_codes)) {
    for (slot in intersect(c("data", "msmdata"), names(bootstrap_fit))) {
      if (!is.null(bootstrap_fit[[slot]]$mf)) {
        bootstrap_fit[[slot]]$mf <- data.table::copy(bootstrap_fit[[slot]]$mf)
        bootstrap_fit[[slot]]$mf[["(pci.imp)"]] <- rep.int(0L, nrow(bootstrap_fit[[slot]]$mf))
      }
    }
  }
  bootstrap_fit
}

restore_msm_bootstrap_markers <- function(refit, reference) {
  # Preserve the explicit-period prediction metadata without re-running msm::pci.
  if (!is.null(attr(reference, "content1_piecewise_cutpoint_code"))) refit$pci <- reference$pci
  marker_names <- c("content1_markov_likelihood_version", "content1_piecewise_cutpoint_code",
    "content1_piecewise_cutpoint_states", "content2_markov_likelihood_version",
    "content2_piecewise_cutpoints", "content2_piecewise_cutpoint_code",
    "content2_piecewise_cutpoint_states")
  for (name in marker_names) attr(refit, name) <- attr(reference, name)
  cutpoint_codes <- c(attr(reference, "content1_piecewise_cutpoint_code"),
    attr(reference, "content2_piecewise_cutpoint_code"))
  if (length(cutpoint_codes)) for (slot in intersect(c("data", "msmdata"), names(refit))) {
    if (!is.null(refit[[slot]]$mf)) refit[[slot]]$mf[["(pci.imp)"]] <-
      as.integer(refit[[slot]]$mf[["(state)"]] %in% cutpoint_codes)
  }
  refit
}

tongren_boot_replicates <- function(fit, statistic, B, cores, seed, run_one = NULL,
                                    checkpoint_path = NULL, fingerprint = NULL,
                                    batch_size = 30L) {
  stopifnot(B >= 2L, cores >= 1L, batch_size >= 1L)
  B <- as.integer(B)
  batch_size <- as.integer(batch_size)
  # Every attempt saves its own file, so a large batch loses nothing and no worker waits for the slowest.
  cores <- min(as.integer(cores), batch_size, B)
  checkpoint_key <- object_md5(list(version = gate_version(), bootstrap_gate = gate_bootstrap_version(),
    optimizer = if (is.null(run_one)) fit$call$opt.method,
    estimates = if (is.null(run_one)) fit$estimates,
    gradient_mode = getOption("kailuan.gradient_mode"),
    model_prediction = fingerprint, B = B, seed = seed))
  if (!is.null(checkpoint_path) && (is.null(fingerprint) || !nzchar(fingerprint))) {
    stop("A model/prediction fingerprint is required for bootstrap checkpoints.")
  }
  results <- vector("list", B)
  if (!is.null(checkpoint_path) && file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (identical(checkpoint$fingerprint, checkpoint_key)) {
      if (!is.list(checkpoint$results) || length(checkpoint$results) != B)
        stop("Invalid bootstrap checkpoint; preserve it for diagnosis.")
      results <- lapply(checkpoint$results, gate_judge_draw)
      cat(sprintf("[bootstrap] resumed %d/%d attempts from %s\n",
        sum(!vapply(results, is.null, logical(1))), B, checkpoint_path))
    }
  }
  if (is.null(run_one)) {
    bootstrap_fit <- prepare_msm_subject_bootstrap(fit)
    # Draw whole participant histories even for a homogeneous model without coarse states.
    mf <- stats::model.frame(bootstrap_fit)
    person <- mf[["(subject)"]]
    histories <- split(seq_along(person), match(person, unique(person)))
    restore_data <- getFromNamespace("reconstruct.data", "msm")
    refit_call <- field_bootstrap_call(bootstrap_fit)
    refit_call$data <- quote(bootstrap_data)
    recorded_method <- attr(fit, "refit_diagnostics")$retained_optimizer
    if (!is.null(recorded_method) && !identical(recorded_method, "nlm"))
      stop("This bundle bootstraps nlm fits only.")
    run_draw <- function(i) {
      chosen <- histories[sample.int(length(histories), replace=TRUE)]
      frame <- mf[unlist(chosen,use.names=FALSE), , drop=FALSE]
      frame[["(subject)"]] <- rep(seq_along(chosen),lengths(chosen))
      bootstrap_data <- restore_data(frame)
      if (!is.null(checkpoint_path) && identical(refit_call$opt.method,"nlm")) {
        refit_call$opt.method <- "fieldnlm"
        refit_call$field_path <- paste0(checkpoint_path, ".", i,".partial.rds")
        refit_call$field_key <- paste(checkpoint_key,i)
      }
      refit <- eval(refit_call)
      if (identical(refit$call$opt.method, "fieldnlm")) refit$call$opt.method <- "nlm"
      refit$call$field_path <- refit$call$field_key <- NULL
      refit <- restore_msm_bootstrap_markers(refit, fit)
      d <- msm_numerical_diagnostics(refit)
      method <- "nlm"
      # Selected optimizer only: no restart or second-optimizer refit per replicate.
      check <- gate_bootstrap(refit, method)
      # Keep the statistic whenever the curvature is usable, so that another tolerance needs no refit.
      value <- if (isTRUE(check$gate_H)) tryCatch(statistic(refit), error = identity)
        else simpleError(check$gate_note)
      c(list(value = value, optimizer = method, optimizer_code = d$optimizer_code,
             max_abs_gradient = d$max_abs_gradient, positive_definite_Hessian = d$positive_definite_Hessian), check)
    }
  } else run_draw <- function(i) list(value = run_one())
  worker <- function(i) {
    finished <- if (!is.null(checkpoint_path)) paste0(checkpoint_path, ".", checkpoint_key, ".", i, ".done.rds")
    if (!is.null(finished) && file.exists(finished)) return(gate_judge_draw(readRDS(finished)))
    set.seed(seed + i)
    draw <- tryCatch(run_draw(i), error = function(e) list(value = e))
    value <- draw$value
    finite <- is.numeric(value) && length(value) > 0L && all(is.finite(value))
    message_text <- if (finite) "" else if (inherits(value, "error")) conditionMessage(value) else
      paste(as.character(value), collapse = " ")
    draw <- c(draw[setdiff(names(draw), "value")], list(index = i, seed = seed + i, success = FALSE,
      value = if (finite) value else NULL, value_error = message_text, error = message_text))
    if (field_memory_failure(message_text)) stop(message_text)
    draw <- gate_judge_draw(draw)
    if (!is.null(finished)) save_rds_atomic(draw, finished)
    draw
  }
  pending <- which(vapply(results, is.null, logical(1)))
  n_workers <- min(cores, length(pending))
  cluster <- NULL
  if (n_workers > 1L && is.null(run_one)) {
    cluster <- field_start_workers(n_workers, worker)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  for (first in if (length(pending)) seq.int(1L, length(pending), by = batch_size) else integer()) {
    indexes <- pending[seq.int(first, min(length(pending), first + batch_size - 1L))]
    batch <- if (is.null(cluster)) lapply(indexes, worker) else
      parallel::clusterApplyLB(cluster, indexes, field_run_task)
    if (any(vapply(batch, inherits, logical(1), "try-error"))) stop("Bootstrap worker failed")
    results[indexes] <- batch
    # The parent atomically commits the entire finished batch before starting the next.
    if (!is.null(checkpoint_path)) {
      save_rds_atomic(list(fingerprint = checkpoint_key, results = results),
        checkpoint_path, compress = "gzip")
      unlink(paste0(checkpoint_path, ".", indexes, ".partial.rds"))
      unlink(paste0(checkpoint_path, ".", checkpoint_key, ".", indexes, ".done.rds"))
    }
    completed <- !vapply(results, is.null, logical(1))
    cat(sprintf("[bootstrap] attempts %d/%d; successful %d; batch saved=%s; %s\n",
      sum(completed), B, sum(vapply(results[completed], function(x) isTRUE(x$success), logical(1))),
      !is.null(checkpoint_path), Sys.time()))
  }
  audit <- as.data.frame(data.table::rbindlist(lapply(results, function(draw)
    draw[setdiff(names(draw), "value")]), fill = TRUE))
  good <- results[audit$success]
  if (length(good) < 2L) stop("Fewer than two finite bootstrap statistics; do not report intervals")
  output <- lapply(good, `[[`, "value")
  attr(output, "bootstrap_audit") <- audit
  output
}

# Full transition probabilities and occupancy share the same subject bootstrap.
content1_probability_bootstrap <- function(fit, times, B, cores, seed,
                                           checkpoint_path = NULL, fingerprint = NULL) {
  times <- sort(unique(as.numeric(times)))
  stopifnot(length(times) > 0L, all(is.finite(times)), all(times >= 0))
  nstates <- fit$qmodel$nstates
  # boot.msm re-evaluates the call outside the original fitting environment.
  # Freeze the numerical Q, and restore the explicit piecewise prediction marker
  # on each refit (the call intentionally has no msm::pci insertion).
  fit$call$qmatrix <- msm::qmatrix.msm(fit, covariates = 0, ci = "none")
  prediction_cutpoints <- fit$pci
  keys <- data.table::rbindlist(lapply(times, function(year) {
    data.table::data.table(years = year,
      from_state = rep(seq_len(nstates), times = nstates),
      to_state = rep(seq_len(nstates), each = nstates))
  }))
  statistic <- function(model) {
    model$pci <- prediction_cutpoints
    unlist(lapply(times, function(year) {
      probability <- if (year == 0) diag(nstates) else
        as.matrix(msm::pmatrix.msm(model, t = year, t1 = 0, ci = "none"))
      if (any(!is.finite(probability)) || max(abs(rowSums(probability) - 1)) > 1e-8)
        stop("Invalid bootstrap transition probability matrix.")
      as.numeric(probability)
    }), use.names = FALSE)
  }
  point <- statistic(fit)
  draws <- tongren_boot_replicates(fit, statistic, B, cores, seed,
    checkpoint_path = checkpoint_path, fingerprint = fingerprint)
  draw_matrix <- do.call(rbind, draws)
  stopifnot(ncol(draw_matrix) == length(point))
  keys[, `:=`(probability = point,
    bootstrap_lower = apply(draw_matrix, 2L, stats::quantile, probs = 0.025, names = FALSE),
    bootstrap_upper = apply(draw_matrix, 2L, stats::quantile, probs = 0.975, names = FALSE),
    bootstrap_requested_attempts = as.integer(B),
    bootstrap_successful_replicates = nrow(draw_matrix),
    prediction_origin_years = 0)]
  list(probabilities = keys, audit = data.table::as.data.table(attr(draws, "bootstrap_audit")))
}

field_worker_function <- function(f) {
  # The worker sources these callbacks itself. Their enclosing report may hold all panels.
  for (name in c("content1_prefit_progress", "content2_prefit_job")) {
    if (identical(f, get(name, envir = environment(field_worker_function)))) {
      callback <- function(i) get(name, envir = globalenv(), inherits = FALSE)(i)
      environment(callback) <- list2env(list(name = name), parent = baseenv())
      return(callback)
    }
  }
  frame <- environment(f)
  needed <- intersect(all.names(body(f)), ls(frame, all.names = TRUE))
  values <- mget(needed, frame, inherits = FALSE)
  for (name in intersect(c("run_draw", "statistic"), names(values))) {
    values[[name]] <- field_worker_function(values[[name]])
  }
  clean_formula <- function(value) {
    if (inherits(value, "formula")) environment(value) <- baseenv()
    else if (is.list(value)) value <- lapply(value, clean_formula)
    value
  }
  if (!is.null(values$model_input$covariates))
    values$model_input$covariates <- clean_formula(values$model_input$covariates)
  if (!is.null(values$covariates)) values$covariates <- clean_formula(values$covariates)
  environment(f) <- list2env(values, parent = globalenv())
  f
}

field_start_workers <- function(workers, callback) {
  cluster <- parallelly::makeClusterPSOCK(workers, rscript_libs = .libPaths(),
    rscript_envs = c(KL_PID = as.character(Sys.getpid()),
                    KL_STAGE_MARKER = Sys.getenv("KL_STAGE_MARKER", "../process_cx8/.active_stage.txt"),
                    KL_STAGE_TOKEN = Sys.getenv("KL_STAGE_TOKEN"),
                    KL_REPORT_RESERVATIONS = Sys.getenv("KL_REPORT_RESERVATIONS"),
                    KAILUAN_STAGE = Sys.getenv("KAILUAN_STAGE"), TONGREN_NCORES = "1"))
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cluster))
  initialize <- function(code_dir, callback) {
    setwd(code_dir)
    suppressPackageStartupMessages(library(data.table))
    loadNamespace("msm") # Register S3 methods when the worker only reads an existing fit.
    data.table::setDTthreads(1L)
    source("functions.R", local = globalenv(), encoding = "UTF-8")
    assign("field_task", callback, globalenv())
    Sys.getpid()
  }
  environment(initialize) <- baseenv()
  pids <- parallel::clusterCall(cluster, initialize, getwd(),
    field_worker_function(callback))
  stage <- Sys.getenv("KAILUAN_STAGE")
  pid_name <- if (nzchar(stage)) paste0("parallel_pids_", stage, ".txt") else "parallel_pids.txt"
  writeLines(as.character(unlist(pids)), file.path("../process_cx8", pid_name))
  message("本批工作进程 PID ", paste(unlist(pids), collapse = ", "))
  ready <- TRUE
  cluster
}

# At most KL_SLOTS heavy tasks run at once over all reports. Each report may open that many workers;
# a worker waits for a free slot before a task, so a slot released by one report is used by another.
field_process_alive <- function(pid) {
  if (is.na(pid)) return(FALSE)
  if (.Platform$OS.type == "windows") {
    x <- tryCatch(system2("tasklist", c("/FI", shQuote(paste("PID eq", pid)), "/NH"), stdout = TRUE, stderr = FALSE),
      error = function(e) "unknown", warning = function(w) "unknown")
    return(any(grepl(paste0("(^|[^0-9])", pid, "([^0-9]|$)|unknown"), x)))
  }
  tools::pskill(pid, 0L)
}
field_memory_failure <- function(x) {
  text <- if (is.list(x)) rapply(x, as.character, classes = "character", how = "unlist") else as.character(x)
  any(grepl("cannot allocate|bad_alloc|memory exhausted|\u65e0\u6cd5\u5206\u914d|\u4e0d\u80fd\u5206\u914d", as.character(text)))
}
# A task short of memory gives its place back, waits ten minutes, queues for a place and is tried again,
# fifteen times at most. The fit continues from its saved iterate. Then the report stops with an error, so
# a lack of memory is never taken for a failed model.
field_with_slot <- function(task) {
  if (nzchar(Sys.getenv("KL_SLOT_HELD"))) return(task())
  pause <- as.numeric(Sys.getenv("KL_MEMORY_PAUSE", "600"))
  for (attempt in 0:15) {
    answer <- tryCatch(list(value = field_in_slot(task)), error = function(e) list(error = e))
    if (!field_memory_failure(answer)) break
    invisible(gc(verbose = FALSE))
    try(cat(format(Sys.time()), "  report ", Sys.getenv("KAILUAN_STAGE"), "  PID ", Sys.getpid(), ": not enough memory, ",
      if (attempt < 15L) paste0("retry ", attempt + 1L, " of 15 follows") else "stopped", "\n", sep = "",
      file = file.path("..", "process_cx8", "run_logs", "memory.txt"), append = TRUE), silent = TRUE)
    if (attempt == 15L) stop("Not enough memory. Finished work is kept: close this window, lower WORKERS in KAILUAN_SETTINGS.R and start again.")
    Sys.sleep(pause)
  }
  if (!is.null(answer$error)) stop(answer$error)
  answer$value
}
field_in_slot <- function(task) {
  n <- suppressWarnings(as.integer(Sys.getenv("KL_SLOTS", "")))
  if (is.na(n) || n < 1L || nzchar(Sys.getenv("KL_SLOT_HELD"))) return(task())
  root <- file.path("..", "process_cx8", "slots")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  waited <- 0
  slot <- NULL
  stage <- Sys.getenv("KAILUAN_STAGE")
  reservations_path <- Sys.getenv("KL_REPORT_RESERVATIONS")
  allowed <- function() {
    if (!nzchar(reservations_path)) return(seq_len(n))
    reservations <- tryCatch(suppressWarnings(readRDS(reservations_path)), error = function(e) NULL)
    # On Windows the scheduler can be between the two renames. Try again on the next poll.
    if (is.null(reservations)) return(integer())
    c(reservations[[stage]], setdiff(seq_len(n), unlist(reservations, use.names = FALSE)))
  }
  while (is.null(slot)) {
    for (k in allowed()) {
      path <- file.path(root, paste0("slot_", k))
      own <- suppressWarnings(tryCatch(identical(as.integer(readLines(file.path(path, "pid.txt"), warn = FALSE)[1L]), Sys.getpid()),
        error = function(e) FALSE, warning = function(w) FALSE))
      if (own || dir.create(path, showWarnings = FALSE)) {
        if (!k %in% allowed()) {
          unlink(path, recursive = TRUE)
          next
        }
        writeLines(as.character(Sys.getpid()), file.path(path, "pid.txt"))
        slot <- path
        break
      }
    }
    if (!is.null(slot)) break
    Sys.sleep(2)
    waited <- waited + 2
    if (waited %% 60 == 0) for (k in seq_len(n)) {
      path <- file.path(root, paste0("slot_", k))
      note <- file.path(path, "pid.txt")
      pid <- suppressWarnings(tryCatch(as.integer(readLines(note, warn = FALSE)[1L]), error = function(e) NA_integer_, warning = function(w) NA_integer_))
      age <- as.numeric(difftime(Sys.time(), file.info(path)$mtime, units = "secs"))
      # A slot whose owner has died is freed; an unreadable note is given time to be written.
      if ((!is.na(pid) && !field_process_alive(pid)) || (is.na(pid) && isTRUE(age > 300))) unlink(path, recursive = TRUE)
    }
  }
  Sys.setenv(KL_SLOT_HELD = "1")
  on.exit({
    Sys.unsetenv("KL_SLOT_HELD")
    for (attempt in 1:20) {
      unlink(slot, recursive = TRUE)
      if (!dir.exists(slot)) break
      Sys.sleep(0.5)
    }
  }, add = TRUE)
  task()
}

field_run_task <- function(i) globalenv()$field_with_slot(function() globalenv()$field_task(i))
environment(field_run_task) <- baseenv()
field_parallel <- function(ids, f, workers) {
  n <- min(length(ids), workers)
  if (n <= 1L) return(lapply(ids, function(i) field_with_slot(function() f(i))))
  cluster <- field_start_workers(n, f)
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterApplyLB(cluster, ids, field_run_task)
}

# Numerical gradient of the derivative audit with steps scaled to each standard error (2026-12-03).
# Sourced before se_hessian.R, whose wrappers build on it; see gradient_audit.R.
source(file.path(find_project_root(), "gradient_audit.R"), local = TRUE, encoding = "UTF-8")
# Standard errors from the audited Hessian when that is the only failed check (2026-12-02).
# Sourced last so that its wrappers replace the definitions above; see se_hessian.R.
source(file.path(find_project_root(), "se_hessian.R"), local = TRUE, encoding = "UTF-8")
# Memory failures inside msm C code are retried, not recorded as failed fits or draws; see memory_retry.R.
source(file.path(find_project_root(), "memory_retry.R"), local = TRUE, encoding = "UTF-8")
source(file.path(find_project_root(), "report_progress.R"), local = TRUE, encoding = "UTF-8")
