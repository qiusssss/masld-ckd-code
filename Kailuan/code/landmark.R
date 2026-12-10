# Descriptive landmark analysis on the same CKD/death-truncated panel as stage 03.
# The source visit roster is used only to check whether a skipped wave has a record.
landmark_groups <- function(panel, visits) {
  require_columns(panel, c("patientid", "exam_date", "wave", "state"), "landmark panel")
  require_columns(visits, c("patientid", "exam_date", "wave"), "source visit roster")
  p <- panel[, .(patientid, date = exam_date, wave, state)]
  setorder(p, patientid, date)
  if (p[state != 5L, anyNA(wave) || any(!wave %in% 1:8)] ||
      p[, anyNA(date) || anyNA(state)] || anyDuplicated(p, by = c("patientid", "date")))
    stop("Landmark analysis requires ordered person-dates and verified visit waves 1-8.")
  p[, row_no := rowid(patientid)]
  base <- p[row_no == 1L, .(patientid, baseline_date = date, baseline_wave = wave, start = state)]
  stopifnot(all(base$start %in% 1:3))
  end <- p[!duplicated(patientid, fromLast = TRUE),
           .(patientid, end_date = date, subsequent_ckd = state == 4L)]
  # Death is an exact censoring time for the original descriptive 1-KM estimator.
  stopifnot(all(p[state %in% 4:5, date] == end[p[state %in% 4:5], on = "patientid", end_date]))
  candidates <- base[p[row_no > 1L & state %in% 1:3], on = "patientid"]
  candidates[, wave_gap := wave - baseline_wave]
  modes <- list(adjacent = candidates[wave_gap == 1L],
                available = candidates)
  # Match the old S1 rule literally as a separate reconciliation, including
  # exclusion if row 2 is coarsened and a later row could be classified.
  legacy <- candidates[row_no == 2L & start == 1L]
  roster <- unique(visits[, .(patientid, wave, visit_date = exam_date)])
  next_roster <- roster[base[, .(patientid, wave = baseline_wave + 1L, baseline_date)],
                       on = .(patientid, wave), nomatch = 0L]
  next_visits <- next_roster[visit_date > baseline_date, .(patientid, next_visit_date = visit_date)]
  setorder(next_visits, patientid, next_visit_date)
  next_visits <- unique(next_visits, by = "patientid")
  follow <- function(d) {
    d <- end[d[!duplicated(patientid)], on = "patientid"]
    d[, `:=`(interval_years = as.numeric(date - baseline_date) / 365.25,
             followup_years = as.numeric(end_date - date) / 365.25,
             trajectory = sprintf("S%d to S%d", start, state))]
    if (d[start == 3L & state != 3L, .N]) stop("Diabetes carry-forward violated.")
    d
  }
  selected <- rbindlist(lapply(modes, follow), idcol = "rule")
  selected[next_visits, on = "patientid", next_visit_date := i.next_visit_date]
  people <- selected[followup_years > 0]
  people[, next_wave_on_file := !is.na(next_visit_date) & next_visit_date < date]
  # Use all intermediate scheduled waves, including the second skipped wave and later.
  skipped <- people[rule == "available" & wave_gap >= 2L,
                    .(patientid, baseline_wave, group_wave = wave, baseline_date, group_date = date)]
  records <- roster[skipped, on = "patientid", nomatch = 0L][
    wave > baseline_wave & wave < group_wave & visit_date > baseline_date & visit_date < group_date,
    .(recorded_intermediate = uniqueN(wave)), by = patientid]
  people[, recorded_intermediate := 0L]
  people[records, on = "patientid", recorded_intermediate := i.recorded_intermediate]
  legacy <- follow(legacy)[followup_years > 0]
  legacy[next_visits, on = "patientid", next_visit_date := i.next_visit_date]
  legacy[, next_wave_on_file := !is.na(next_visit_date) & next_visit_date < date]
  legacy[, recorded_intermediate := 0L]
  legacy[records, on = "patientid", recorded_intermediate := i.recorded_intermediate]
  flows <- rbindlist(lapply(names(modes), function(mode) {
    indexed <- selected[rule == mode]
    # One mutually exclusive disposition for each content1 baseline participant.
    reason <- indexed[, .(patientid, reason = fifelse(followup_years > 0, "included",
                                                       "no_positive_post_landmark_followup"))][base, on = "patientid"]
    if (mode == "adjacent") {
      reason[is.na(reason) & baseline_wave == 8L, reason := "no_next_scheduled_wave"]
      reason[is.na(reason) & !patientid %in% next_visits$patientid, reason := "no_next_wave_visit_on_file"]
      reason[is.na(reason), reason := "next_wave_on_file_no_eligible_landmark"]
    } else reason[is.na(reason), reason := "no_eligible_followup_exam"]
    reason[, rule := mode]
    reason[, .(persons = .N), by = .(rule, start, reason)]
  }))
  list(people = people, flow = flows, legacy = legacy)
}

landmark_summary <- function(d) {
  expected <- data.table(start = c(rep(1:2, each = 3L), 3L), state = c(rep(1:3, 2L), 3L))
  rows <- lapply(seq_len(nrow(expected)), function(i) {
    group <- d[start == expected$start[i] & state == expected$state[i]]
    n <- nrow(group)
    events <- sum(group$subsequent_ckd)
    py <- sum(group$followup_years)
    ci <- if (py > 0) stats::poisson.test(events, py)$conf.int * 1000 else c(NA_real_, NA_real_)
    gap <- stats::quantile(group$interval_years, c(.25, .50, .75), names = FALSE)
    skip <- group$wave_gap >= 2L
    data.table(persons = n, subsequent_ckd = events, person_years = py,
               rate_per_1000_person_years = if (n) 1000 * events / py else NA_real_,
               rate_lower_95 = ci[1L], rate_upper_95 = ci[2L],
               interval_p25_years = gap[1L], interval_median_years = gap[2L], interval_p75_years = gap[3L],
               earlier_wave_persons = sum(group$wave_gap < 0L), same_wave_persons = sum(group$wave_gap == 0L),
               skipped_any_intermediate_record = sum(skip & group$recorded_intermediate > 0L),
               skipped_no_intermediate_record = sum(skip & group$recorded_intermediate == 0L), skipped_persons = sum(skip),
               skipped_percent = if (n) 100 * sum(skip) / n else NA_real_,
               skipped_next_wave_recorded = sum(skip & group$next_wave_on_file),
               skipped_next_wave_no_record = sum(skip & !group$next_wave_on_file))
  })
  out <- cbind(expected, rbindlist(rows))
  out[, trajectory := sprintf("S%d to S%d", start, state)]
  out
}

landmark_curve <- function(d, horizon = 10) {
  # Use event times for the steps and stop at each group's observed support.
  d[, {
    fit <- survival::survfit(survival::Surv(followup_years, subsequent_ckd) ~ 1)
    last <- min(horizon, max(followup_years))
    times <- unique(c(0, fit$time[fit$n.event > 0 & fit$time <= last], last))
    idx <- findInterval(times, fit$time) + 1L
    point <- data.table(time = times, risk = 1 - c(1, fit$surv)[idx],
                        lower = 1 - c(1, fit$upper)[idx], upper = 1 - c(1, fit$lower)[idx])
    # Repeat each event time to draw both the estimate and its CI as step functions.
    row <- rep(seq_len(nrow(point)), each = 2L)
    step <- point[head(row, -1L)]
    step[, time := point$time[tail(row, -1L)]]
    step
  }, by = .(rule, start, state)]
}

landmark_panel_plot <- function(s, curve, mode, ymax, panel_title) {
  colors <- c("S1 to S1" = "#346AA3", "S1 to S2" = "#A26508", "S1 to S3" = "#C54223",
              "S2 to S1" = "#087C75", "S2 to S2" = "#865B9E", "S2 to S3" = "#AA3865",
              "S3 to S3" = "#465669")
  cdata <- curve[start == s$start[1L] & rule == mode]
  cdata[, trajectory := sprintf("S%d to S%d", start, state)]
  plot <- ggplot2::ggplot(cdata, ggplot2::aes(time, risk, group = state, colour = trajectory)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper, fill = trajectory),
                         colour = NA, alpha = .12, na.rm = TRUE) +
    ggplot2::geom_line(linewidth = .85) +
    ggplot2::scale_colour_manual(values = colors) + ggplot2::scale_fill_manual(values = colors) +
    ggplot2::scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10), expand = c(.01, 0)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(5)(c(0, ymax)),
                                labels = scales::label_percent(accuracy = 1)) +
    ggplot2::coord_cartesian(ylim = c(0, ymax)) +
    ggplot2::labs(title = panel_title, x = "Years since the grouping examination",
                  y = "Subsequent CKD (1 - KM)") + theme_project() +
    ggplot2::theme(legend.position = "none")
  if (!nrow(cdata)) plot <- plot + ggplot2::annotate("text", x = 5, y = ymax/2,
                                                      label = "No eligible participants", colour = "#526778")
  # Table below the axes doubles as the trajectory key and is embedded in every PNG.
  table <- copy(s)
  table[, y := 4L - seq_len(.N)]
  table[, interval := fifelse(persons > 0, sprintf("%.2f (%.2f-%.2f)", interval_median_years,
                                                   interval_p25_years, interval_p75_years), "-")]
  table[, skipped := fifelse(persons > 0, sprintf("%s (%.1f%%)", scales::comma(skipped_persons),
                                                   skipped_percent), "-")]
  wide <- mode == "available"
  xpos <- if (wide) c(.01, .39, .59, .995) else c(.01, .43, .90)
  tab <- ggplot2::ggplot(table, ggplot2::aes(y = y)) +
    ggplot2::geom_text(ggplot2::aes(x = xpos[1], label = trajectory, colour = trajectory),
                       hjust = 0, size = 3.6, fontface = "bold") +
    ggplot2::geom_text(ggplot2::aes(x = xpos[2], label = scales::comma(persons)), hjust = 1, size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(x = xpos[3], label = interval), size = 3.5, hjust = if (wide) .5 else 1) +
    ggplot2::scale_colour_manual(values = colors) + ggplot2::guides(colour = "none") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(.6, 4.55), expand = FALSE) +
    ggplot2::theme_void() + ggplot2::theme(plot.margin = ggplot2::margin(0, 10, 0, 10))
  header <- c("Trajectory", "N", "Interval, years\nmedian (Q1-Q3)", if (wide) "Skipped wave(s)\nn (%)")
  if (wide) tab <- tab + ggplot2::geom_text(ggplot2::aes(x = xpos[4], label = skipped), hjust = 1, size = 3.5)
  for (i in seq_along(header)) {
    tab <- tab + ggplot2::annotate("text", x = xpos[i], y = 4.1, label = header[i], size = 3.3,
                                  hjust = c(0, 1, if (wide) .5 else 1, 1)[i], fontface = "bold",
                                  lineheight = .95, colour = "#344A5E")
  }
  patchwork::wrap_plots(plot, tab, ncol = 1, heights = c(3, 1.35))
}

save_landmark_png <- function(plot, path, width, height) {
  tmp <- tempfile("landmark-", dirname(path), fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  ggplot2::ggsave(tmp, plot, width = width, height = height, dpi = 300, bg = "white")
  commit_output_file(tmp, path)
}

prepare_landmark_figures <- function(panel, visits) {
  groups <- landmark_groups(panel, visits)
  d <- groups$people
  old <- groups$legacy
  old[, rule := "available"]
  same <- fsetequal(old[, .(patientid, date)], d[rule == "available" & start == 1L, .(patientid, date)])
  empty_curve <- data.table(rule = character(), start = integer(), state = integer(), time = numeric(),
                            risk = numeric(), lower = numeric(), upper = numeric())
  list(curve = if (nrow(d)) landmark_curve(d) else empty_curve,
       summaries = lapply(split(d, factor(d$rule, levels = c("adjacent", "available")), drop = FALSE),
                          landmark_summary),
       flow = groups$flow, legacy_matches = same, legacy_summary = landmark_summary(old),
       legacy_curve = if (!same && nrow(old)) landmark_curve(old) else empty_curve)
}

write_landmark_figures <- function(prepared, config, definition, ymax, data_label = NULL) {
  cfg <- config
  cfg$glycemia_state$primary_key <- definition
  threshold <- selected_glycemia_state_definition(cfg)$single_visit_ifg_low
  subdir <- if (definition == "ada_single_fpg") "ifg56" else ""
  fig <- file.path(config$paths$results_dir, "figures", subdir)
  trajectory_dir <- file.path(fig, "landmark")
  tables <- file.path(config$paths$results_dir, "tables", subdir)
  for (path in c(trajectory_dir, tables)) dir.create(path, showWarnings = FALSE, recursive = TRUE)
  curve <- prepared$curve
  rules <- c(adjacent = "Next scheduled examination", available = "First available examination")
  labels <- c("Baseline S1 | Normoglycemia", "Baseline S2 | Impaired fasting glucose", "Baseline S3 | Diabetes")
  all_summary <- list()
  combined_files <- character()
  for (rule_name in names(rules)) {
    summary <- copy(prepared$summaries[[rule_name]])
    summary[, `:=`(rule = rule_name, ifg_cutoff = threshold)]
    all_summary[[rule_name]] <- summary
    subtitle <- paste(c(data_label, rules[[rule_name]],
                        sprintf("IFG %.1f mmol/L (%s)", threshold, if (definition == "ada_single_fpg") "sensitivity" else "primary threshold")), collapse = "   |   ")
    foot <- paste("Interval = baseline to grouping examination. Shading = 95% CI.",
                  if (rule_name == "available") "Skipped = one or more scheduled waves between examinations.",
                  "Death censored.")
    annotation <- patchwork::plot_annotation(title = "Glycemic trajectories and subsequent CKD",
      subtitle = subtitle, caption = paste(strwrap(foot, width = 90L), collapse = "\n"),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 15, colour = "#19324A"),
                             plot.subtitle = ggplot2::element_text(size = 10),
                             plot.caption = ggplot2::element_text(size = 9, hjust = 0)))
    panels <- lapply(1:3, function(i) landmark_panel_plot(summary[start == i], curve, rule_name, ymax, labels[i]))
    slug <- paste0("content1_landmark_", rule_name, "_")
    for (i in 1:3) {
      name <- paste0(slug, "S", i, ".png")
      save_landmark_png(panels[[i]] + annotation, file.path(trajectory_dir, name), 7, 5.8)
    }
    combined <- patchwork::wrap_plots(lapply(panels, function(p) patchwork::wrap_elements(full = p)), nrow = 1)
    path <- file.path(trajectory_dir, paste0(slug, "combined.png"))
    save_landmark_png(combined + annotation, path, 18, 5.9)
    combined_files <- c(combined_files, path)
  }
  totals <- rbindlist(all_summary)
  save_csv_utf8(totals, file.path(tables, "content1_landmark_groups.csv"))
  save_csv_utf8(prepared$flow, file.path(tables, "content1_landmark_flow.csv"))
  # Preserve the original S1 table population for a direct comparison with prior exports.
  old_summary <- prepared$legacy_summary
  legacy_path <- file.path(fig, "content1_s1_trajectory_ckd_landmark.png")
  if (!prepared$legacy_matches) {
    old_curve <- prepared$legacy_curve
    old_plot <- landmark_panel_plot(old_summary[start == 1L], old_curve, "available",
      min(1, max(ymax, old_curve$upper, old_curve$risk, na.rm = TRUE)), labels[1L])
    old_plot <- old_plot + patchwork::plot_annotation(title = "Historical S1 trajectory analysis",
      subtitle = paste(c(data_label, "Second observed panel record", paste("IFG", threshold, "mmol/L")), collapse = " | "),
      caption = "Interval = baseline to grouping examination. Death censored. Shading = 95% CI.")
    save_landmark_png(old_plot, legacy_path, 7, 5.8)
  } else {
    tmp <- tempfile("legacy-", fig, fileext = ".png")
    on.exit(unlink(tmp), add = TRUE)
    stopifnot(file.copy(file.path(trajectory_dir, "content1_landmark_available_S1.png"), tmp))
    commit_output_file(tmp, legacy_path)
  }
  legacy <- old_summary[start == 1L & persons > 0, .(trajectory, persons, subsequent_ckd,
    person_years, rate_per_1000_person_years, rate_lower_95, rate_upper_95)]
  save_csv_utf8(legacy, file.path(tables, "content1_first_followup_glycemic_trajectories.csv"))
  list(figures = combined_files, groups = totals)
}


observed_pair_counts <- function(panel) {
  pair_data <- panel[, .(patientid, state)]
  pair_data[, observed_state_label := data.table::fcase(
    state == 1L, "S1", state == 2L, "S2", state == 3L, "S3", state == 4L, "S4", state == 5L, "S5",
    state == 91L, "S1 or S4 (coarsened)",
    state == 92L, "S2 or S4 (coarsened)",
    state == 93L, "S3 or S4 (coarsened)"
  )]
  pair_data[, next_observed_state_label := data.table::shift(
    observed_state_label, type = "lead"
  ), by = patientid]
  observed_transitions <- data.table::dcast(
    pair_data[!is.na(next_observed_state_label),
              .N, by = .(observed_state_label, next_observed_state_label)],
    observed_state_label ~ next_observed_state_label,
    value.var = "N", fill = 0
  )
  data.table::setnames(observed_transitions, "observed_state_label", "from_state")
  observed_transitions
}

observed_pair_heatmap <- function(observed_transitions, threshold) {
  observed_long <- data.table::melt(
    observed_transitions, id.vars = "from_state", variable.name = "to_state",
    value.name = "intervals"
  )
  observed_heatmap <- ggplot2::ggplot(
    observed_long,
    ggplot2::aes(to_state, from_state, fill = log10(intervals + 1))
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.8) +
    ggplot2::geom_text(ggplot2::aes(
      label = scales::comma(intervals),
      color = log10(intervals + 1) >= 0.70 * max(log10(intervals + 1))
    ), size = 3.5) +
    ggplot2::scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "#172B3A"), guide = "none") +
    ggplot2::scale_x_discrete(labels = function(x) wrap_plot_labels(x, 13)) +
    ggplot2::scale_fill_gradientn(
      colours = c("#F3F6F8", "#9DB9C8", "#315A7D"), name = "log10(count + 1)"
    ) +
    project_labs(
      title = "State pairs in consecutive observed records",
      subtitle = paste("IFG threshold", threshold, "mmol/L | Consecutive observed records, including registered deaths"),
      x = "State at next examination", y = "State at current examination"
    ) + theme_project()
  observed_heatmap
}

# Both normal stage 03 and the figure-only entry use this method.
render_landmark_definitions <- function(config, visits, panel_for, data_label = NULL) {
  definitions <- unique(c(config$glycemia_state$primary_key,
                          intersect("ada_single_fpg", config$glycemia_state$sensitivity_keys)))
  result <- list()
  for (definition in definitions) {
    panel <- panel_for(definition)
    stopifnot(identical(attr(panel, "glycemia_state_definition_key"), definition),
              identical(attr(panel, "ckd_endpoint_key"), config$ckd_endpoint$primary_key))
    result[[definition]] <- prepare_landmark_figures(panel, visits)
    if (definition == "ada_single_fpg" && nrow(panel)) {
      counts <- observed_pair_counts(panel)
      fig <- file.path(config$paths$results_dir, "figures", "ifg56", "content1_observed_transition_heatmap.png")
      dir.create(dirname(fig), recursive = TRUE, showWarnings = FALSE)
      dir.create(file.path(config$paths$results_dir, "tables", "ifg56"), recursive = TRUE, showWarnings = FALSE)
      save_landmark_png(observed_pair_heatmap(counts, 5.6), fig, 8.8, 6)
      save_csv_utf8(counts, file.path(config$paths$results_dir, "tables", "ifg56",
                                      "content1_observed_interval_transitions.csv"))
    }
  }
  # Derive one common scale from all curves and confidence limits through year 10.
  top <- max(.05, vapply(result, function(x) max(0, x$curve$risk, x$curve$upper,
                                                  na.rm = TRUE), numeric(1)))
  ymax <- min(1, ceiling(top * 20) / 20)
  for (definition in definitions) {
    result[[definition]] <- write_landmark_figures(result[[definition]], config, definition, ymax, data_label)
  }
  result
}
