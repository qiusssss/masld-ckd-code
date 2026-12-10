# Deterministic regression cases; run with Rscript tests/test_landmark.R.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE)
setwd(file.path(dirname(normalizePath(script)), "..", "code"))
suppressPackageStartupMessages(library(data.table))
source("functions.R")
source("landmark.R")
case <- function(id, waves, states, days)
  data.table(patientid = id, exam_date = as.Date("2006-05-01") + days,
             wave = as.integer(waves), state = as.integer(states))
p <- rbindlist(list(
  case("on_time", 1:4, c(1, 3, 3, 4), c(0, 718, 1480, 2240)),
  case("skip", c(1, 3, 5), c(1, 3, 4), c(0, 1463, 2924)),
  case("unknown_renal", 1:4, c(1, 91, 2, 4), c(0, 700, 1420, 2100)),
  case("no_glycemia", c(2, 4, 5), c(2, 1, 4), c(0, 1470, 2190)),
  case("ckd_at_landmark", 2:3, c(1, 4), c(0, 731)),
  case("death_before", c(2, 2), c(2, 5), c(0, 100)),
  case("death_after", c(3, 4, 4), c(3, 3, 5), c(0, 690, 1000)),
  case("no_post_followup", 1:2, c(2, 2), c(0, 710)),
  case("same_wave", c(2, 2, 3, 4), c(2, 1, 2, 4), c(0, 40, 730, 1330)),
  case("last_wave", c(8, 8), c(1, 5), c(0, 400))
))
visits <- rbind(p[state != 5L], case("no_glycemia", 3, NA, 725))
x <- landmark_groups(p[sample(.N)], visits)
main <- x$people[rule == "adjacent"]
wide <- x$people[rule == "available"]
stopifnot(setequal(main$patientid, c("on_time", "death_after", "same_wave")),
          setequal(wide$patientid, c(main$patientid, "skip", "unknown_renal", "no_glycemia")),
          main[patientid == "on_time", interval_years] == 718/365.25,
          main[patientid == "on_time", followup_years] == (2240-718)/365.25,
          main[patientid == "same_wave", state] == 2,
          !main[patientid == "death_after", subsequent_ckd],
          main[patientid == "death_after", followup_years] == 310/365.25,
          wide[patientid == "skip", followup_years] == (2924-1463)/365.25,
          wide[patientid == "skip", wave_gap] == 2L,
          !wide[patientid == "skip", next_wave_on_file],
          all(wide[patientid %in% c("no_glycemia", "unknown_renal"), next_wave_on_file]),
          setequal(x$legacy$patientid, c("on_time", "skip")),
          all(x$flow[, sum(persons), by = rule]$V1 == uniqueN(p$patientid)))
summary <- landmark_summary(wide)
stopifnot(summary[start == 1 & state == 3, skipped_percent] == 50,
          summary[start == 1 & state == 3, persons] == 2L,
          summary[start == 1 & state == 2, skipped_next_wave_recorded] == 1L,
          all(summary$skipped_persons == summary$skipped_next_wave_recorded + summary$skipped_next_wave_no_record),
          all(landmark_summary(main)$skipped_persons == 0),
          nrow(landmark_summary(wide[0])) == 7L)
curve <- landmark_curve(x$people)
stopifnot(curve[, all(min(time) == 0), by = .(rule, start, state)][, all(V1)],
          all(curve[start == 3, risk] == 0),
          curve[rule == "adjacent" & start == 1, tail(risk, 1L)] == 1)
# If two scheduled waves were skipped, the one immediately after baseline can
# be absent even when the other skipped wave had a non-classifiable visit.
multi <- case("multi", c(2, 4, 5, 6), c(2, 92, 3, 4), c(0, 1440, 2190, 2920))
z <- landmark_groups(multi, multi)
info <- landmark_summary(z$people[rule == "available"])[start == 2L & state == 3L]
stopifnot(z$people[rule == "adjacent", .N] == 0L, info$skipped_persons == 1L,
          info$skipped_next_wave_no_record == 1L, info$skipped_any_intermediate_record == 1L)
none <- p[patientid == "ckd_at_landmark"]
prepared <- prepare_landmark_figures(none, none)
stopifnot(all(vapply(prepared$summaries, nrow, integer(1)) == 7L),
          all(vapply(prepared$summaries, function(x) sum(x$persons), integer(1)) == 0L))
cat("PASS: scheduled waves, two time origins, missing visits, insufficient states, landmark CKD, death, positive follow-up, empty groups and legacy S1.\n")
