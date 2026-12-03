#!/usr/bin/env Rscript
# 09_harm_signal_diagnostics.R
#
# Diagnostics for the unexpected harm signal (positive risk difference,
# negative RMST difference) in the 07/08 results. Run AFTER 01--08:
#
#   Rscript 09_harm_signal_diagnostics.R RUN_ROOT [CLIF_DATA_DIR]
#
# Reads saved outputs under RUN_ROOT; earlier outputs are never modified.
# CLIF_DATA_DIR (argument 2 or environment variable) is optional and is used
# only to build a time-varying vasopressor indicator from
# clif_medication_admin_continuous.parquet.
#
# Part A (descriptive, no refitting)
#   A1  What the comparison arm actually received (later vs never initiation)
#   A2  Timing of primary events relative to the first qualifying dose
#   A3  First qualifying drug among initiators (hydrocortisone ~ shock?)
#   A4  COVID-19 and calendar era by initiation group
#   A5  Baseline (interval 1) characteristics by early initiation, with SMDs
#   A6  Direction of the unweighted imbalances saved by 07
#   A7  Use of future measurements to fill covariates (post-treatment leakage)
#   A8  Vasopressor exposure (optional; needs CLIF_DATA_DIR)
#   A9  Positivity: fitted initiation hazards in the primary refit
# Part B (CCW refits with the 07 specification; one change per scenario)
#   S00 reproduction of 07, S01 + COVID covariate, S02 exclude COVID,
#   S03 COVID only, S04 pre-pandemic, S05 pandemic-era non-COVID,
#   S06 exclude steroid exposure in the 48 h before time zero,
#   S07 events in the initiation interval assumed to precede treatment,
#   S08 prior-only covariates (future adjacent fills removed),
#   S09 + time-varying vasopressor indicator, S10 S01+S06+S07+S08(+S09),
#   S11 exclude U07.1 without a J12-J18 pneumonia code, S12 S11 + S06,
#   S13-S15 IMV / NIPPV / HFNO at time zero, S16 pneumonia principal diagnosis.
# A10 cross-tabulates COVID coding type, early initiation and any steroid use.
#
# Outputs: RUN_ROOT/aggregate/harm_diagnostics/ (CSV, PNG, report) and
# RUN_ROOT/sensitive/harm_diagnostics/ (patient-level flags; keep on server).

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(dplyr)
  library(ggplot2)
})
data.table::setDTthreads(1L)

args <- commandArgs(trailingOnly = TRUE)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(gsub("~+~", " ", script_file, fixed = TRUE)))
for (helper in c("06_generalized_five_methods.R", "variable_rules.R",
                 "sf_pairing_helpers.R", "outcome_helpers.R", "site_helpers.R")) {
  source(file.path(root, helper))
}

run_root <- if (length(args) >= 1L && nzchar(args[1L])) args[1L] else Sys.getenv("RUN_ROOT", "")
data_dir <- if (length(args) >= 2L && nzchar(args[2L])) args[2L] else Sys.getenv("CLIF_DATA_DIR", "")
if (!nzchar(run_root) || !dir.exists(run_root)) {
  stop("Supply the RUN_ROOT of a completed 01--08 run as argument 1.", call. = FALSE)
}
run_root <- normalizePath(run_root)

cohort_dir   <- file.path(run_root, "sensitive", "cohort")
treat_dir    <- file.path(run_root, "sensitive", "steroid_treatment")
analysis_in  <- file.path(run_root, "sensitive", "analysis")
aggregate_in <- file.path(run_root, "aggregate", "analysis")
meta_in      <- file.path(run_root, "aggregate", "local_ccw_meta")
out          <- file.path(run_root, "aggregate", "harm_diagnostics")
sens_out     <- file.path(run_root, "sensitive", "harm_diagnostics")

required <- c(
  file.path(analysis_in, c("pneumonia_ccw_long.parquet", "pneumonia_ccw_cohort.parquet",
                           "analysis_design.rds")),
  file.path(aggregate_in, c("five_method_results.csv", "COMPLETE.txt")),
  file.path(treat_dir, "qualifying_steroid_administrations.parquet")
)
if (any(!file.exists(required))) {
  stop("07 must have finished for this RUN_ROOT. Missing:\n  ",
       paste(required[!file.exists(required)], collapse = "\n  "), call. = FALSE)
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(sens_out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, "COMPLETE.txt"))

threshold <- suppressWarnings(as.integer(Sys.getenv("SUMMARY_SMALL_CELL_THRESHOLD", "1")))
if (!is.finite(threshold) || threshold < 1L) threshold <- 1L
cnt <- function(x) {
  x <- as.integer(x)
  fifelse(x > 0L & x < threshold, NA_integer_, x)
}
pct <- function(num, den) {
  ifelse(den <= 0 | den < threshold | (num > 0 & num < threshold), NA_real_, 100 * num / den)
}
write_out <- function(x, filename) {
  x <- as.data.table(x)
  if (any(c("patient_id", "hospitalization_id", "hospital_block_id", ".uid") %in% names(x))) {
    stop("Identifier in aggregate output: ", filename, call. = FALSE)
  }
  fwrite(x, file.path(out, filename), na = "")
}
q_num <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else as.numeric(quantile(x, p, names = FALSE))
}
log_lines <- character()
note <- function(...) {
  msg <- paste0(...)
  log_lines <<- c(log_lines, msg)
  message(msg)
}

# ---- Inputs -----------------------------------------------------------------

design <- readRDS(file.path(analysis_in, "analysis_design.rds"))
tau <- as.integer(design$tau_intervals)
M <- as.integer(design$horizon_intervals)
step_hours <- as.numeric(design$step_hours)
grace_hours <- as.numeric(design$grace_hours)
baseline_07 <- design$baseline_covariates
tv_07 <- design$time_varying_covariates
note("Design: grace ", grace_hours, " h (tau=", tau, "), horizon ", M,
     " intervals of ", step_hours, " h; outcome: ", design$outcome)

utc <- function(x) as.POSIXct(x, tz = "UTC")
long <- as.data.table(read_parquet(file.path(analysis_in, "pneumonia_ccw_long.parquet")))
cohort <- as.data.table(read_parquet(file.path(analysis_in, "pneumonia_ccw_cohort.parquet")))
long[, hospital_block_id := as.character(hospital_block_id)]
cohort[, hospital_block_id := as.character(hospital_block_id)]
for (v in intersect(c("index_dttm", "decision_dttm", "discharge_dttm", "event_dttm",
                      "admission_dttm"), names(long))) set(long, j = v, value = utc(long[[v]]))
for (v in intersect(c("index_dttm", "discharge_dttm", "event_dttm", "treatment_dttm",
                      "admission_dttm"), names(cohort))) set(cohort, j = v, value = utc(cohort[[v]]))
assert_mapped_sites(long$site)
setorder(long, site, hospital_block_id, m)

unit_cols <- intersect(c(
  "hospital_block_id", "site", "index_dttm", "discharge_dttm", "event_dttm", "event_hours",
  "event_type", "delta", "S", "A_tau", "T_event", "T_censor", "treatment_dttm",
  "treatment_hours", "age_at_admission", "respiratory_support_category",
  "ordinary_alive_discharge", "early_alive_discharge_untreated", "discharge_category",
  "pneumonia_codes", "pneumonia_primary"), names(cohort))
u <- unique(cohort[, ..unit_cols], by = "hospital_block_id")
if (!setequal(u$hospital_block_id, unique(long$hospital_block_id))) {
  stop("Cohort and longitudinal analysis files contain different hospital blocks.", call. = FALSE)
}
u[, group := fcase(S <= tau, "Early (within grace)",
                   S <= M, "Later initiation",
                   default = "No initiation through day 28")]
u[, early := as.integer(S <= tau)]
group_levels <- c("Early (within grace)", "Later initiation", "No initiation through day 28")
note("Units: ", nrow(u), "; early initiators: ", sum(u$early), "; sites: ", uniqueN(u$site))

# COVID-19: U07.1 / J12.82 any time; B97.29 only for 2020 admissions.
normalize_code <- function(x) toupper(gsub("[^A-Za-z0-9]", "", as.character(x)))
covid_ids <- character()
covid_sources <- character()
pneumonia_code_ids <- character()
dx_j1282_ids <- character()
diagnosis_path <- file.path(cohort_dir, "adult_pneumonia_diagnoses.parquet")
if (file.exists(diagnosis_path)) {
  dx <- as.data.table(read_parquet(diagnosis_path))
  code_col <- intersect(c("diagnosis_code_clean", "diagnosis_code"), names(dx))[1L]
  if (!is.na(code_col) && "hospital_block_id" %in% names(dx)) {
    poa_col <- intersect(c("poa_present_binary", "poa_present"), names(dx))[1L]
    dx <- dx[, .(hospital_block_id = as.character(hospital_block_id),
                 code = normalize_code(get(code_col)),
                 poa = if (!is.na(poa_col)) tolower(trimws(as.character(get(poa_col)))) else NA_character_)]
    dx <- merge(dx, u[, .(hospital_block_id, index_dttm)], by = "hospital_block_id")
    covid_ids <- unique(dx[code %in% c("U071", "J1282") |
                             (code == "B9729" & format(index_dttm, "%Y") == "2020"),
                           hospital_block_id])
    covid_sources <- c(covid_sources, "adult_pneumonia_diagnoses.parquet")
    dx_j1282_ids <- unique(dx[code == "J1282", hospital_block_id])
    pneumonia_code_ids <- unique(dx[grepl("^J1[2-8]", code) &
                                      (is.na(poa) | poa %in% c("1", "true", "t", "yes", "y")),
                                    hospital_block_id])
  }
}
if ("pneumonia_codes" %in% names(u)) {
  pc <- normalize_code(u$pneumonia_codes)
  from_codes <- u$hospital_block_id[grepl("U071|J1282", pc) |
                                      (grepl("B9729", pc) & format(u$index_dttm, "%Y") == "2020")]
  covid_ids <- union(covid_ids, from_codes)
  covid_sources <- c(covid_sources, "cohort pneumonia_codes")
}
u[, covid := as.integer(hospital_block_id %in% covid_ids)]
if ("pneumonia_codes" %in% names(u)) {
  pneumonia_code_ids <- union(pneumonia_code_ids,
                              u$hospital_block_id[grepl("J1[2-8]", normalize_code(u$pneumonia_codes))])
}
u[, has_j12_j18_code := as.integer(hospital_block_id %in% pneumonia_code_ids)]
pc_norm <- if ("pneumonia_codes" %in% names(u)) normalize_code(u$pneumonia_codes) else rep("", nrow(u))
u[, covid_type := fcase(covid == 0L, "Non-COVID",
                        grepl("J1282", pc_norm) | hospital_block_id %in% dx_j1282_ids,
                        "U07.1 + J12.82 (COVID pneumonia)",
                        has_j12_j18_code == 1L, "U07.1 + other J12-J18 code",
                        default = "U07.1 without a J12-J18 pneumonia code")]
note("COVID blocks without a J12-J18 pneumonia code: ", sum(u$covid_type == "U07.1 without a J12-J18 pneumonia code"))
u[, pandemic_era := as.integer(index_dttm >= as.POSIXct("2020-03-01", tz = "UTC"))]
note("COVID-19 flag source: ", if (length(covid_sources)) paste(covid_sources, collapse = " + ") else
  "NONE FOUND (all set to 0)", "; COVID blocks: ", sum(u$covid))

# Qualifying administrations (all times, including before time zero).
qual <- as.data.table(read_parquet(file.path(treat_dir, "qualifying_steroid_administrations.parquet")))
qual[, `:=`(hospital_block_id = as.character(hospital_block_id), admin_dttm = utc(admin_dttm))]
qual <- merge(qual, u[, .(hospital_block_id, index_dttm, treatment_dttm, S)], by = "hospital_block_id")
qual[, hours := as.numeric(difftime(admin_dttm, index_dttm, units = "hours"))]
drug_col <- intersect(c("med_category_clean", "med_category"), names(qual))[1L]
qual[, drug := tolower(trimws(as.character(get(drug_col))))]
if (!"dose_mg" %in% names(qual)) qual[, dose_mg := NA_real_]

prior_q <- qual[is.finite(hours) & hours < 0,
                .(prior_qualifying_48h = as.integer(any(hours >= -48)),
                  prior_qualifying_any = 1L), by = hospital_block_id]
u <- merge(u, prior_q, by = "hospital_block_id", all.x = TRUE)
setnafill(u, "const", 0L, cols = c("prior_qualifying_48h", "prior_qualifying_any"))

eligibility_path <- file.path(treat_dir, "steroid_administrations_with_treatment_eligibility.parquet")
u[, prior_any_systemic_48h := NA_integer_]
u[, any_systemic_steroid_in_block := NA_integer_]
if (file.exists(eligibility_path)) {
  el <- as.data.table(read_parquet(eligibility_path))
  needed <- c("hospital_block_id", "admin_dttm", "mar_action_clean", "med_route_clean", "med_group_clean")
  if (all(needed %in% names(el))) {
    el <- el[mar_action_clean == "given" & med_route_clean %in% c("enteral", "iv") &
               med_group_clean == "steroid",
             .(hospital_block_id = as.character(hospital_block_id), admin_dttm = utc(admin_dttm))]
    el <- merge(el, u[, .(hospital_block_id, index_dttm)], by = "hospital_block_id")
    el[, hours := as.numeric(difftime(admin_dttm, index_dttm, units = "hours"))]
    ids <- unique(el[is.finite(hours) & hours < 0 & hours >= -48, hospital_block_id])
    u[, prior_any_systemic_48h := as.integer(hospital_block_id %in% ids)]
    u[, any_systemic_steroid_in_block := as.integer(hospital_block_id %in% el$hospital_block_id)]
  }
}
u[, prior_steroid_48h := as.integer(prior_qualifying_48h == 1L |
                                      (!is.na(prior_any_systemic_48h) & prior_any_systemic_48h == 1L))]

# Drug given at the analysis initiation time (the first qualifying dose used
# to define S in analysis_preparation.R).
init_drug <- qual[!is.na(treatment_dttm) & S <= M &
                    abs(as.numeric(admin_dttm) - as.numeric(treatment_dttm)) < 1,
                  .(first_drug = if (uniqueN(drug) > 1L) "multiple drugs at first dose" else drug[1L],
                    first_dose_mg = suppressWarnings(max(dose_mg, na.rm = TRUE))),
                  by = hospital_block_id]
init_drug[!is.finite(first_dose_mg), first_dose_mg := NA_real_]
u <- merge(u, init_drug, by = "hospital_block_id", all.x = TRUE)
u[S <= M & is.na(first_drug), first_drug := "unmatched"]
u[, hours_dose_to_event := fifelse(S <= M & delta == 1L, event_hours - treatment_hours, NA_real_)]

# ---- A8 (built early): vasopressor indicator at each decision time ---------

vaso_available <- FALSE
vaso_status <- "CLIF_DATA_DIR not supplied"
pressor_drugs <- c("norepinephrine", "epinephrine", "vasopressin", "phenylephrine",
                   "dopamine", "angiotensin")
continuous_path <- if (nzchar(data_dir)) file.path(data_dir, "clif_medication_admin_continuous.parquet") else ""
crosswalk_path <- file.path(analysis_in, "sampled_hospital_block_crosswalk.parquet")
if (!file.exists(crosswalk_path)) crosswalk_path <- file.path(cohort_dir, "adult_pneumonia_hospitalization_crosswalk.parquet")
if (nzchar(continuous_path) && file.exists(continuous_path) && file.exists(crosswalk_path)) {
  vaso_try <- tryCatch({
    xw <- as.data.table(read_parquet(crosswalk_path))
    xw <- unique(xw[, .(hospitalization_id = as.character(hospitalization_id),
                        hospital_block_id = as.character(hospital_block_id))])
    xw <- xw[hospital_block_id %in% u$hospital_block_id]
    ds <- open_dataset(continuous_path)
    available_cols <- names(ds)
    keep <- intersect(c("hospitalization_id", "admin_dttm", "med_category", "med_dose",
                        "mar_action_category", "mar_action_name"), available_cols)
    if (!all(c("hospitalization_id", "admin_dttm", "med_category", "med_dose") %in% keep)) {
      stop("continuous medication table lacks hospitalization_id/admin_dttm/med_category/med_dose")
    }
    hosp_ids <- unique(xw$hospitalization_id)
    drug_labels <- unique(c(pressor_drugs, tools::toTitleCase(pressor_drugs), toupper(pressor_drugs)))
    pr <- ds |>
      filter(.data$hospitalization_id %in% hosp_ids, .data$med_category %in% drug_labels) |>
      select(all_of(keep)) |>
      collect() |>
      as.data.table()
    pr[, hospitalization_id := as.character(hospitalization_id)]
    pr <- merge(pr, xw, by = "hospitalization_id")
    if (!"mar_action_category" %in% names(pr)) pr[, mar_action_category := NA_character_]
    if (!"mar_action_name" %in% names(pr)) pr[, mar_action_name := NA_character_]
    pr[, `:=`(
      drug = tolower(trimws(as.character(med_category))),
      rsec = as.numeric(utc(admin_dttm)),
      dose = suppressWarnings(as.numeric(med_dose)),
      action = gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(
        fifelse(!is.na(mar_action_category), as.character(mar_action_category),
                as.character(mar_action_name))))))
    )]
    pr[, active := fcase(
      !is.na(action) & grepl("stop|discontinu|hold|held|pause|cancel|not_given|missed", action), 0L,
      is.finite(dose) & dose <= 0, 0L,
      is.finite(dose) & dose > 0, 1L,
      default = NA_integer_)]
    pr <- pr[is.finite(rsec)]
    g <- long[, .(hospital_block_id, m, dsec = as.numeric(decision_dttm),
                  disc = as.numeric(discharge_dttm))]
    vaso <- integer(nrow(g))
    for (d in intersect(pressor_drugs, unique(pr$drug))) {
      x <- pr[drug == d, .(hospital_block_id, rsec, rtime = rsec, active)]
      setorder(x, hospital_block_id, rsec, active)
      setkey(x, hospital_block_id, rsec)
      j <- x[g, on = .(hospital_block_id, rsec <= dsec), mult = "last",
             .(active = x.active, rtime = x.rtime, dsec = i.dsec, disc = i.disc)]
      hit <- !is.na(j$active) & j$active == 1L & (j$dsec - j$rtime) <= 24 * 3600 &
        (is.na(j$disc) | j$dsec <= j$disc)
      vaso <- pmax(vaso, as.integer(hit))
    }
    long[, vasopressor_active := vaso]
    fwrite(pr[, .(records = .N, active = sum(active == 1L, na.rm = TRUE),
                  inactive = sum(active == 0L, na.rm = TRUE),
                  indeterminate = sum(is.na(active))), by = .(drug, action)],
           file.path(out, "A8_vasopressor_record_audit.csv"), na = "")
    TRUE
  }, error = function(e) conditionMessage(e))
  if (isTRUE(vaso_try)) {
    vaso_available <- TRUE
    vaso_status <- "built from clif_medication_admin_continuous (latest record per drug within 24 h)"
  } else vaso_status <- paste("failed:", vaso_try)
} else if (nzchar(data_dir)) {
  vaso_status <- "continuous medication table or crosswalk not found"
}
note("Vasopressor indicator: ", vaso_status)
if (vaso_available) {
  vflags <- long[, .(
    vaso_at_time_zero = as.integer(any(vasopressor_active[m == 1L] == 1L)),
    vaso_any_grace = as.integer(any(vasopressor_active[m <= tau] == 1L)),
    vaso_new_after_time_zero = as.integer(!any(vasopressor_active[m == 1L] == 1L) &
                                            any(vasopressor_active[m > 1L & m <= M] == 1L)),
    vaso_at_initiation = as.integer(any(vasopressor_active[m == S[1L]] == 1L))
  ), by = hospital_block_id]
  u <- merge(u, vflags, by = "hospital_block_id", all.x = TRUE)
  u[S > M, vaso_at_initiation := NA_integer_]
}

write_parquet(as.data.frame(u[, intersect(c(
  "hospital_block_id", "site", "group", "early", "covid", "pandemic_era", "prior_qualifying_48h",
  "prior_qualifying_any", "prior_any_systemic_48h", "prior_steroid_48h", "first_drug",
  "first_dose_mg", "hours_dose_to_event", "covid_type", "has_j12_j18_code", "pneumonia_primary",
  "any_systemic_steroid_in_block", "vaso_at_time_zero", "vaso_any_grace",
  "vaso_new_after_time_zero", "vaso_at_initiation"), names(u)), with = FALSE]),
  file.path(sens_out, "harm_diagnostic_unit_flags.parquet"))

# ---- A1: comparison-arm composition -----------------------------------------

summarize_groups <- function(x) {
  x[, .(
    patients = .N,
    early = sum(S <= tau),
    later = sum(S > tau & S <= M),
    never = sum(S > M),
    later_start_hours_median = q_num(treatment_hours[S > tau & S <= M], 0.5),
    later_start_hours_q1 = q_num(treatment_hours[S > tau & S <= M], 0.25),
    later_start_hours_q3 = q_num(treatment_hours[S > tau & S <= M], 0.75),
    events_early = sum(delta[S <= tau]),
    events_later = sum(delta[S > tau & S <= M]),
    events_never = sum(delta[S > M])
  )]
}
a1 <- rbindlist(list(
  data.table(site = "All sites", summarize_groups(u)),
  u[, summarize_groups(.SD), by = site]
), use.names = TRUE)
a1[, `:=`(
  percent_early = pct(early, patients),
  percent_of_comparison_arm_later_initiation = pct(later, later + never),
  crude_risk_early = pct(events_early, early),
  crude_risk_later = pct(events_later, later),
  crude_risk_never = pct(events_never, never)
)]
for (v in c("patients", "early", "later", "never", "events_early", "events_later", "events_never")) {
  set(a1, j = v, value = cnt(a1[[v]]))
}
write_out(a1, "A1_comparison_arm_composition.csv")

timing_bins <- c(0, 6, 12, 18, 24, 48, 72, 168, 672)
start_bins <- u[S <= M, .(bin = cut(treatment_hours, timing_bins, include.lowest = TRUE, right = TRUE))][
  , .(patients = .N), by = bin][order(bin)]
start_bins[, `:=`(patients = cnt(patients), percent_of_initiators = pct(patients, sum(patients, na.rm = TRUE)))]
write_out(start_bins, "A1_first_dose_timing_bins.csv")

# ---- A2: event timing relative to the first qualifying dose -----------------

treated_events <- u[S <= M & delta == 1L]
treated_events[, gap_bin := fcase(
  S == T_event, "same 6-h analysis interval as first dose",
  hours_dose_to_event <= 12, "next interval, <=12 h after dose",
  hours_dose_to_event <= 24, "12-24 h after dose",
  hours_dose_to_event <= 48, "24-48 h after dose",
  hours_dose_to_event <= 96, "48-96 h after dose",
  default = ">96 h after dose")]
a2 <- treated_events[, .(events = .N), by = .(initiation_group = group, gap_bin)]
a2[, percent_of_group_events := pct(events, sum(events)), by = initiation_group]
a2[, events := cnt(events)]
setorder(a2, initiation_group, gap_bin)
write_out(a2, "A2_event_timing_after_first_dose.csv")
a2_key <- u[, .(
  early_initiators = sum(S <= tau),
  early_initiator_events = sum(delta[S <= tau]),
  early_events_same_interval_as_dose = sum(delta[S <= tau] == 1L & S[S <= tau] == T_event[S <= tau]),
  early_events_within_24h_of_dose = sum(delta[S <= tau] == 1L & hours_dose_to_event[S <= tau] <= 24, na.rm = TRUE),
  all_events_during_grace = sum(delta == 1L & event_hours <= grace_hours, na.rm = TRUE),
  grace_events_untreated_at_event = sum(delta == 1L & event_hours <= grace_hours & S > T_event, na.rm = TRUE)
)]
a2_key[, `:=`(
  percent_early_events_same_interval = pct(early_events_same_interval_as_dose, early_initiator_events),
  percent_early_events_within_24h = pct(early_events_within_24h_of_dose, early_initiator_events)
)]
write_out(a2_key, "A2_event_timing_key_numbers.csv")

# ---- A3: first drug ------------------------------------------------------------

drug_summary <- function(x) {
  base <- x[, .(
    initiators = .N,
    median_hours_to_first_dose = q_num(treatment_hours, 0.5),
    median_first_dose_mg = q_num(first_dose_mg, 0.5),
    events_28d = sum(delta),
    events_within_24h_of_dose = sum(delta == 1L & hours_dose_to_event <= 24, na.rm = TRUE),
    covid = sum(covid),
    prior_steroid_48h = sum(prior_steroid_48h)
  ), by = .(initiation_group = group, first_drug)]
  if (vaso_available) {
    vaso <- x[, .(vaso_at_initiation = sum(vaso_at_initiation == 1L, na.rm = TRUE),
                  vaso_any_grace = sum(vaso_any_grace == 1L, na.rm = TRUE)),
              by = .(initiation_group = group, first_drug)]
    base <- merge(base, vaso, by = c("initiation_group", "first_drug"))
  }
  base
}
a3 <- drug_summary(u[S <= M])
a3[, `:=`(
  percent_of_group = pct(initiators, sum(initiators)),
  crude_risk_28d = pct(events_28d, initiators),
  percent_events_within_24h_of_dose = pct(events_within_24h_of_dose, events_28d),
  percent_covid = pct(covid, initiators),
  percent_prior_steroid_48h = pct(prior_steroid_48h, initiators)
), by = initiation_group]
if (vaso_available) a3[, percent_vaso_at_initiation := pct(vaso_at_initiation, initiators)]
for (v in intersect(c("initiators", "events_28d", "events_within_24h_of_dose", "covid",
                      "prior_steroid_48h", "vaso_at_initiation", "vaso_any_grace"), names(a3))) {
  set(a3, j = v, value = cnt(a3[[v]]))
}
setorder(a3, initiation_group, -initiators)
write_out(a3, "A3_first_drug_among_initiators.csv")

# ---- A4: COVID and era -----------------------------------------------------------

strata <- function(x, by_var, label) {
  z <- x[, .(patients = .N, early = sum(early), events = sum(delta),
             events_early = sum(delta[early == 1L]), events_not_early = sum(delta[early == 0L])),
         by = c(by_var)]
  setnames(z, by_var, "level")
  z[, `:=`(stratifier = label, level = as.character(level),
           percent_early = pct(early, patients),
           crude_risk_early = pct(events_early, early),
           crude_risk_not_early = pct(events_not_early, patients - early))]
  z[, crude_rd_percentage_points := crude_risk_early - crude_risk_not_early]
  z
}
u[, covid_by_era := fcase(covid == 1L, "COVID-19",
                          pandemic_era == 1L, "Non-COVID, pandemic era (>= 2020-03-01)",
                          default = "Non-COVID, pre-pandemic")]
u[, year := format(index_dttm, "%Y")]
strata_spec <- c(covid = "COVID-19 (1 = yes)", covid_by_era = "COVID / era",
                 year = "Calendar year of time zero",
                 prior_steroid_48h = "Qualifying or systemic steroid in 48 h before time zero",
                 respiratory_support_category = "Support at time zero", site = "Site")
strata_spec <- strata_spec[names(strata_spec) %in% names(u)]
a4 <- rbindlist(Map(function(v, lab) strata(u, v, lab), names(strata_spec), strata_spec),
                use.names = TRUE, fill = TRUE)
setcolorder(a4, c("stratifier", "level"))
for (v in c("patients", "early", "events", "events_early", "events_not_early")) set(a4, j = v, value = cnt(a4[[v]]))
write_out(a4, "A4_crude_risk_by_covid_era_and_other_strata.csv")

# ---- A10: COVID coding type ------------------------------------------------------

a10 <- u[, .(patients = .N, early = sum(early), events = sum(delta),
             events_early = sum(delta[early == 1L]), events_not_early = sum(delta[early == 0L]),
             no_systemic_steroid_in_block = sum(any_systemic_steroid_in_block == 0L, na.rm = TRUE)),
         by = covid_type]
a10[, `:=`(percent_early = pct(early, patients),
           percent_no_systemic_steroid = pct(no_systemic_steroid_in_block, patients),
           crude_risk_early = pct(events_early, early),
           crude_risk_not_early = pct(events_not_early, patients - early))]
for (v in c("patients", "early", "events", "events_early", "events_not_early", "no_systemic_steroid_in_block")) {
  set(a10, j = v, value = cnt(a10[[v]]))
}
write_out(a10, "A10_covid_coding_type.csv")

# ---- A5: baseline characteristics at interval 1 ------------------------------

base_rows <- long[m == 1L]
base_rows <- merge(base_rows, u[, intersect(c("hospital_block_id", "covid", "pandemic_era",
                                              "prior_steroid_48h", "age_at_admission"), names(u)),
                                with = FALSE], by = "hospital_block_id", all.x = TRUE,
                   suffixes = c("", ".unit"))
base_rows[, early := as.integer(S <= tau)]
if ("support_category" %in% names(base_rows)) {
  for (lev in unique(base_rows$support_category)) {
    base_rows[, (paste0("support_at_time_zero__", lev)) := as.integer(support_category == lev)]
  }
}
if ("sf_category" %in% names(base_rows)) {
  for (lev in unique(base_rows$sf_category)) {
    base_rows[, (paste0("sf_category__", lev)) := as.integer(sf_category == lev)]
  }
}
a5_vars <- intersect(c(
  "age_at_admission", "female", "covid", "pandemic_era", "prior_steroid_48h",
  "baseline_support_imv", "baseline_support_nippv", "initial_location_icu", "initial_location_ed",
  "chronic_lung", "uncontrolled_diabetes", "immunosuppressed", "metastatic_solid_tumor",
  "hematologic_malignancy", "heart_failure", "chronic_kidney_disease",
  "temperature", "map_value", "wbc", "glucose", "albumin", "platelet", "bilirubin",
  "creatinine", "gcs", "nonresp_sofa_proxy", "sofa_components_observed", "spo2", "fio2",
  "sf_ratio", "vasopressor_active",
  grep("^support_at_time_zero__|^sf_category__", names(base_rows), value = TRUE)
), names(base_rows))
a5 <- rbindlist(lapply(a5_vars, function(v) {
  x <- suppressWarnings(as.numeric(base_rows[[v]]))
  x1 <- x[base_rows$early == 1L]; x0 <- x[base_rows$early == 0L]
  f1 <- x1[is.finite(x1)]; f0 <- x0[is.finite(x0)]
  sd_pool <- sqrt((if (length(f1) > 1) var(f1) else NA_real_) / 2 +
                    (if (length(f0) > 1) var(f0) else NA_real_) / 2)
  smd <- if (is.finite(sd_pool) && sd_pool > 0) (mean(f1) - mean(f0)) / sd_pool else NA_real_
  data.table(variable = v,
             early_mean = if (length(f1)) mean(f1) else NA_real_,
             not_early_mean = if (length(f0)) mean(f0) else NA_real_,
             early_median = q_num(f1, 0.5), not_early_median = q_num(f0, 0.5),
             early_missing_percent = 100 * mean(!is.finite(x1)),
             not_early_missing_percent = 100 * mean(!is.finite(x0)),
             smd_early_minus_not_early = smd)
}))
a5[, direction := fcase(is.na(smd_early_minus_not_early), "",
                        smd_early_minus_not_early > 0, "higher in early initiators",
                        default = "lower in early initiators")]
a5 <- a5[order(-abs(smd_early_minus_not_early))]
write_out(a5, "A5_time_zero_characteristics_by_early_initiation.csv")

# ---- A6: direction of the imbalances saved by 07 -----------------------------

balance_path <- file.path(aggregate_in, "covariate_balance_by_method_and_interval.csv")
if (file.exists(balance_path)) {
  bal <- fread(balance_path)
  pp1 <- bal[method_key == "perprotocol_naive" & interval == 1L,
             .(variable, unweighted_smd_interval1 = smd_before)]
  pp_grace <- bal[method_key == "perprotocol_naive" & interval <= tau,
                  .(unweighted_smd_grace_mean = mean(smd_before, na.rm = TRUE)), by = variable]
  ccw_grace <- bal[method_key == "ccw" & interval <= tau,
                   .(ccw_weighted_smd_worst_abs = suppressWarnings(max(abs(smd_after), na.rm = TRUE))),
                   by = variable]
  a6 <- Reduce(function(x, y) merge(x, y, by = "variable", all = TRUE), list(pp1, pp_grace, ccw_grace))
  a6[!is.finite(ccw_weighted_smd_worst_abs), ccw_weighted_smd_worst_abs := NA_real_]
  a6[, direction_before_weighting := fcase(is.na(unweighted_smd_interval1), "",
                                           unweighted_smd_interval1 > 0, "higher in early initiators",
                                           default = "lower in early initiators")]
  a6 <- a6[order(-abs(unweighted_smd_interval1))]
  write_out(a6, "A6_saved_balance_direction_summary.csv")
} else note("A6 skipped: ", balance_path, " not found")

# ---- A7: future adjacent fills (possible post-treatment leakage) ------------

fill_vars <- c("temperature", "map_value", "wbc", "glucose", "albumin", "platelet",
               "bilirubin", "creatinine", "gcs", "support_code")
fill_rows <- list()
for (v in fill_vars) {
  path <- file.path(analysis_in, paste0("adjacent_fill_rows_", v, ".parquet"))
  if (!file.exists(path)) next
  z <- as.data.table(read_parquet(path))
  if (!all(c("hospital_block_id", "m", "filled", "future") %in% names(z))) next
  z <- z[filled == TRUE & future == TRUE,
         .(hospital_block_id = as.character(hospital_block_id), m = as.integer(m),
           distance_hours = as.numeric(distance_hours))]
  z[, variable := v]
  fill_rows[[v]] <- z
}
fill_rows <- rbindlist(fill_rows, use.names = TRUE)
if (nrow(fill_rows)) {
  dec <- long[m <= tau & m <= S & m <= adherence_end_m,
              .(hospital_block_id, m, init_m, dsec = as.numeric(decision_dttm))]
  dec <- merge(dec, u[, .(hospital_block_id, tsec = as.numeric(treatment_dttm))],
               by = "hospital_block_id")
  a7 <- rbindlist(lapply(unique(fill_rows$variable), function(v) {
    z <- merge(dec, fill_rows[variable == v], by = c("hospital_block_id", "m"), all.x = TRUE)
    z[, future_filled := !is.na(distance_hours)]
    z[, post_treatment_value := future_filled & is.finite(tsec) &
        (dsec + distance_hours * 3600) > tsec]
    z[, .(variable = v,
          decision_rows = .N,
          percent_future_filled = 100 * mean(future_filled),
          initiation_rows = sum(init_m == 1L),
          percent_initiation_rows_future_filled = if (any(init_m == 1L)) 100 * mean(future_filled[init_m == 1L]) else NA_real_,
          percent_initiation_rows_with_post_dose_value = if (any(init_m == 1L)) 100 * mean(post_treatment_value[init_m == 1L]) else NA_real_,
          percent_noninitiation_rows_future_filled = if (any(init_m == 0L)) 100 * mean(future_filled[init_m == 0L]) else NA_real_,
          median_future_fill_hours = q_num(distance_hours[future_filled], 0.5))]
  }))
  write_out(a7, "A7_future_fill_leakage_in_initiation_model_rows.csv")
} else note("A7 skipped: no adjacent_fill_rows_*.parquet files with future fills in ", analysis_in)

if (vaso_available) {
  a8 <- u[, .(patients = .N,
              vaso_at_time_zero = sum(vaso_at_time_zero == 1L, na.rm = TRUE),
              vaso_any_grace = sum(vaso_any_grace == 1L, na.rm = TRUE),
              vaso_new_after_time_zero = sum(vaso_new_after_time_zero == 1L, na.rm = TRUE),
              events = sum(delta)), by = .(initiation_group = group)]
  a8[, `:=`(percent_vaso_at_time_zero = pct(vaso_at_time_zero, patients),
            percent_vaso_any_grace = pct(vaso_any_grace, patients),
            percent_vaso_new_after_time_zero = pct(vaso_new_after_time_zero, patients))]
  for (v in c("patients", "vaso_at_time_zero", "vaso_any_grace", "vaso_new_after_time_zero", "events")) {
    set(a8, j = v, value = cnt(a8[[v]]))
  }
  write_out(a8, "A8_vasopressor_exposure_by_initiation_group.csv")
}

# ---- Part B: CCW refits --------------------------------------------------------

informative <- function(x, vars) {
  vars[vapply(vars, function(v) v %in% names(x) && uniqueN(x[[v]]) > 1L, logical(1))]
}
weights_at <- function(components, arm, interval, raw = FALSE) {
  unlist(lapply(components, function(cmp) {
    W <- if (arm == 1L) { if (raw) cmp$raw_W1 else cmp$W1 } else { if (raw) cmp$raw_W0 else cmp$W0 }
    R <- if (arm == 1L) cmp$R1 else cmp$R0
    W[R[, interval], interval]
  }), use.names = FALSE)
}
ess <- function(w) if (length(w) && sum(w^2) > 0) sum(w)^2 / sum(w^2) else NA_real_
method_labels <- c(fed_ccw = "Federated CCW", pooled_ccw_site_stratified = "Pooled CCW: site-stratified",
                   landmark_ipw = "Federated landmark IPW", ipcw_no_clone = "IPCW without cloning",
                   perprotocol_naive = "Per-protocol, unweighted")

primary_analysis <- NULL
run_scenario <- function(key, label, x, baseline, tv, change = "") {
  x <- as.data.table(x)
  units <- unique(x[, .(hospital_block_id, site, S, delta)])
  info <- data.table(scenario = key, label = label, change = change, patients = nrow(units),
                     sites = uniqueN(units$site), early_initiators = sum(units$S <= tau),
                     later_or_never = sum(units$S > tau), events_28d = sum(units$delta))
  if (nrow(units) < 30L || info$early_initiators < 5L || info$later_or_never < 5L ||
      info$events_28d < 5L) {
    info[, status := "skipped: <30 patients, <5 per group, or <5 events"]
    note(key, " skipped (", info$status, ")")
    return(list(info = info, rows = NULL))
  }
  b <- informative(x, baseline)
  t <- informative(x, tv)
  warnings_seen <- character()
  started <- Sys.time()
  fit <- tryCatch(withCallingHandlers(
    run_pneumonia_five_methods(
      data = as.data.frame(x), id_col = "hospital_block_id", site_col = "site",
      time_col = "m", event_col = "event_m", censor_col = "censor_m", initiation_col = "init_m",
      baseline_covariates = b, time_varying_covariates = t, grace_period = tau, horizon = M,
      weight_truncation = c(0.01, 0.99), include_lagged_tv = TRUE, lag_initial = 0,
      model_terms = list(
        initiation_denominator = c(".time", b, t, paste0("lag_", t)),
        initiation_numerator = ".time",
        censoring_denominator = c(".time", b, ".trt"),
        censoring_numerator = ".time"),
      verbose = FALSE),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
  if (inherits(fit, "error")) {
    info[, status := paste("failed:", conditionMessage(fit))]
    note(key, " failed: ", conditionMessage(fit))
    return(list(info = info, rows = NULL))
  }
  if (key == "S00") primary_analysis <<- fit
  comps <- fit$site_components
  post <- min(tau + 1L, M)
  info[, `:=`(
    status = "ok", baseline_terms = length(b), time_varying_terms = length(t),
    warnings = length(warnings_seen), distinct_warnings = paste(head(unique(warnings_seen), 3), collapse = " | "),
    max_raw_weight_early_arm = suppressWarnings(max(unlist(lapply(comps, function(cm) cm$raw_W1[cm$R1])))),
    max_raw_weight_comparison_arm = suppressWarnings(max(unlist(lapply(comps, function(cm) cm$raw_W0[cm$R0])))),
    at_risk_early_arm_first_post_grace = length(weights_at(comps, 1L, post)),
    ess_early_arm_first_post_grace = ess(weights_at(comps, 1L, post)),
    at_risk_comparison_arm_first_post_grace = length(weights_at(comps, 0L, post)),
    ess_comparison_arm_first_post_grace = ess(weights_at(comps, 0L, post)),
    minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2)
  )]
  rows <- rbindlist(lapply(names(fit$fits), function(mk) {
    f <- fit$fits[[mk]]
    data.table(
      scenario = key, label = label, method_key = mk, method = unname(method_labels[mk]),
      risk_early = f$psi1, risk_comparison = f$psi0,
      risk_by_grace_end_early = 1 - f$S1[tau + 1L], risk_by_grace_end_comparison = 1 - f$S0[tau + 1L],
      risk_difference = f$RD, risk_difference_lower = f$CI_RD[1L], risk_difference_upper = f$CI_RD[2L],
      risk_ratio = f$RR, risk_ratio_lower = f$CI_RR[1L], risk_ratio_upper = f$CI_RR[2L],
      rmst_difference_days = f$RMST_diff * step_hours / 24,
      rmst_difference_lower_days = f$CI_RMSTdiff[1L] * step_hours / 24,
      rmst_difference_upper_days = f$CI_RMSTdiff[2L] * step_hours / 24)
  }))
  rows[, risk_difference_after_grace_end :=
         (risk_early - risk_by_grace_end_early) - (risk_comparison - risk_by_grace_end_comparison)]
  note(sprintf("%s %-45s RD(fed CCW) = %+.4f [%+.4f, %+.4f]  (%.1f min)", key, label,
               rows[method_key == "fed_ccw", risk_difference],
               rows[method_key == "fed_ccw", risk_difference_lower],
               rows[method_key == "fed_ccw", risk_difference_upper], info$minutes))
  list(info = info, rows = rows)
}

# Scenario data builders --------------------------------------------------------

with_units <- function(x, ids) x[hospital_block_id %in% ids]
add_unit_flag <- function(x, flag) {
  x <- copy(x)
  x[, (flag) := u[[flag]][match(hospital_block_id, u$hospital_block_id)]]
  x
}
lag_same_interval <- function(x) {
  x <- copy(x)
  ids <- unique(x[S <= M & delta == 1L & S == T_event, hospital_block_id])
  x[hospital_block_id %in% ids, `:=`(init_m = 0L, S = M + 1L)]
  if ("A_tau" %in% names(x)) x[hospital_block_id %in% ids, A_tau := 0L]
  attr(x, "reclassified") <- length(ids)
  x
}
reprocess_numeric <- function(x) {
  rules <- measurement_rules()
  processing <- x$m <= tau & x$m <= x$S & x$m <= x$adherence_end_m
  for (vname in c("temperature", "wbc", "glucose", "albumin", "nonresp_sofa_proxy")) {
    if (!vname %in% names(x)) next
    r <- rules[rules$variable == vname]
    z <- suppressWarnings(as.numeric(x[[vname]]))
    z[!is.finite(z) | z < r$lower | z > r$upper] <- NA_real_
    observed <- is.finite(z)
    fill <- if (any(observed & processing)) median(z[observed & processing]) else 0
    set(x, j = paste0(vname, "_missing"), value = as.integer(!observed))
    z[!observed] <- fill
    if (vname %in% c("wbc", "glucose")) z <- log1p(z)
    scale_value <- sd(z[processing])
    if (!is.finite(scale_value) || scale_value <= 0) scale_value <- 1
    center_value <- mean(z[processing])
    set(x, j = paste0(vname, "_model"),
        value = if (vname == "nonresp_sofa_proxy") z else (z - center_value) / scale_value)
  }
  x
}
recompute_sofa <- function(x) {
  needed <- c("platelet", "bilirubin", "map_value", "creatinine", "gcs")
  if (!all(needed %in% names(x))) return(x)
  x[, sofa_platelet := fcase(platelet < 20, 4, platelet < 50, 3, platelet < 100, 2,
                             platelet < 150, 1, is.finite(platelet), 0, default = NA_real_)]
  x[, sofa_bilirubin := fcase(bilirubin >= 12, 4, bilirubin >= 6, 3, bilirubin >= 2, 2,
                              bilirubin >= 1.2, 1, is.finite(bilirubin), 0, default = NA_real_)]
  x[, sofa_map := fcase(map_value < 70, 1, is.finite(map_value), 0, default = NA_real_)]
  x[, sofa_creatinine := fcase(creatinine >= 5, 4, creatinine >= 3.5, 3, creatinine >= 2, 2,
                               creatinine >= 1.2, 1, is.finite(creatinine), 0, default = NA_real_)]
  x[, sofa_gcs := fcase(gcs < 6, 4, gcs < 10, 3, gcs < 13, 2, gcs < 15, 1,
                        is.finite(gcs), 0, default = NA_real_)]
  parts <- c("sofa_platelet", "sofa_bilirubin", "sofa_map", "sofa_creatinine", "sofa_gcs")
  x[, nonresp_sofa_proxy := rowSums(.SD), .SDcols = parts]
  x
}
recompute_support <- function(x) {
  if (!"support_category" %in% names(x)) return(x)
  for (category in SUPPORT_LEVELS[-1]) {
    x[, (paste0("support_", category)) := as.integer(support_category == category)]
  }
  x[, support_unknown := as.integer(support_category == "Unknown")]
  x
}
remove_future_fills <- function(x) {
  x <- copy(x)
  removed <- 0L
  if (!nrow(fill_rows)) return(NULL)
  for (v in unique(fill_rows$variable)) {
    idx <- x[fill_rows[variable == v, .(hospital_block_id, m)], on = .(hospital_block_id, m),
             which = TRUE, nomatch = 0L]
    if (!length(idx)) next
    removed <- removed + length(idx)
    if (v == "support_code") {
      if ("support_category" %in% names(x)) x[idx, support_category := "Unknown"]
    } else if (v %in% names(x)) {
      x[idx, (v) := NA]
    }
  }
  x <- recompute_sofa(x)
  x <- reprocess_numeric(x)
  x <- recompute_support(x)
  attr(x, "removed") <- removed
  x
}

# Sanity check: reprocessing without removals must reproduce 07's model columns.
reprocess_check <- tryCatch({
  y <- reprocess_numeric(recompute_support(recompute_sofa(copy(long))))
  cols <- intersect(c(paste0(c("temperature", "wbc", "glucose", "albumin", "nonresp_sofa_proxy"), "_model"),
                      paste0(c("temperature", "wbc", "glucose", "albumin", "nonresp_sofa_proxy"), "_missing"),
                      paste0("support_", SUPPORT_LEVELS[-1]), "support_unknown"), names(long))
  max(vapply(cols, function(v) max(abs(as.numeric(y[[v]]) - as.numeric(long[[v]])), na.rm = TRUE), numeric(1)))
}, error = function(e) NA_real_)
note("Covariate reprocessing reproduces 07 model columns: max abs difference = ", signif(reprocess_check, 3))

prior_ids <- u[prior_steroid_48h == 0L, hospital_block_id]
covid_yes <- u[covid == 1L, hospital_block_id]
covid_no <- u[covid == 0L, hospital_block_id]
pre_ids <- u[pandemic_era == 0L, hospital_block_id]
pand_noncovid <- u[pandemic_era == 1L & covid == 0L, hospital_block_id]

scenarios <- list()
add <- function(key, label, builder, baseline = baseline_07, tv = tv_07, change = "") {
  scenarios[[key]] <<- list(key = key, label = label, builder = builder,
                            baseline = baseline, tv = tv, change = change)
}
add("S00", "Reproduction of 07", function() long, change = "none")
add("S01", "+ COVID-19 baseline covariate", function() add_unit_flag(long, "covid"),
    baseline = c(baseline_07, "covid"), change = "adds COVID-19 indicator to initiation/censoring models")
add("S02", "Exclude COVID-19", function() with_units(long, covid_no), change = "drops COVID-19 blocks")
add("S03", "COVID-19 only", function() with_units(long, covid_yes), change = "keeps COVID-19 blocks")
add("S04", "Pre-pandemic (time zero < 2020-03-01)", function() with_units(long, pre_ids),
    change = "keeps pre-pandemic blocks")
add("S05", "Pandemic era, non-COVID", function() with_units(long, pand_noncovid),
    change = "keeps non-COVID blocks from 2020-03-01 onward")
add("S06", "Exclude steroid in 48 h before time zero", function() with_units(long, prior_ids),
    change = "drops blocks with a given systemic steroid dose in the 48 h before time zero")
add("S07", "Initiation-interval events precede treatment", function() lag_same_interval(long),
    change = "first dose in the same 6-h interval as the event is treated as after the event")
if (nrow(fill_rows)) {
  add("S08", "Prior-only covariates (no future fills)", function() remove_future_fills(long),
      change = "values filled from later measurements set to missing; imputation redone")
}
if (vaso_available) {
  add("S09", "+ time-varying vasopressor indicator", function() long,
      tv = c(tv_07, "vasopressor_active"), change = "adds current and lagged vasopressor indicator")
}
combined_tv <- if (vaso_available) c(tv_07, "vasopressor_active") else tv_07
add("S10", "Combined: S01 + S06 + S07 + S08 (+ S09)", function() {
  x <- with_units(long, prior_ids)
  x <- lag_same_interval(x)
  if (nrow(fill_rows)) x <- remove_future_fills(x)
  add_unit_flag(x, "covid")
}, baseline = c(baseline_07, "covid"), tv = combined_tv, change = "all available adjustments together")

true_pneumonia_ids <- u[covid_type != "U07.1 without a J12-J18 pneumonia code", hospital_block_id]
add("S11", "Exclude U07.1 without J12-J18 pneumonia code", function() with_units(long, true_pneumonia_ids),
    change = "drops COVID-19 blocks with no coded pneumonia (likely incidental COVID-19)")
add("S12", "S11 + exclude steroid in 48 h before time zero",
    function() with_units(long, intersect(true_pneumonia_ids, prior_ids)),
    change = "coded pneumonia and steroid-naive for 48 h before time zero")
if ("respiratory_support_category" %in% names(u)) {
  support_labels <- c(imv = "IMV", nippv = "NIPPV", high_flow_nc = "HFNO")
  for (k in seq_along(support_labels)) {
    lev <- names(support_labels)[k]
    ids_k <- u[tolower(respiratory_support_category) == lev, hospital_block_id]
    local({
      ids_local <- ids_k
      add(sprintf("S%02d", 12L + k), paste(support_labels[[k]], "at time zero only"),
          function() with_units(long, ids_local),
          baseline = setdiff(baseline_07, c("baseline_support_imv", "baseline_support_nippv")),
          change = paste("keeps blocks whose qualifying support at time zero was", support_labels[[k]]))
    })
  }
}
if ("pneumonia_primary" %in% names(u) && any(u$pneumonia_primary == 1L, na.rm = TRUE)) {
  primary_ids <- u[pneumonia_primary == 1L, hospital_block_id]
  add("S16", "Pneumonia as principal diagnosis", function() with_units(long, primary_ids),
      change = "keeps blocks with a qualifying pneumonia code flagged as principal/primary")
}

results <- list()
for (sc in scenarios) {
  message("Running ", sc$key, ": ", sc$label)
  x <- tryCatch(sc$builder(), error = function(e) e)
  if (inherits(x, "error") || is.null(x)) {
    results[[sc$key]] <- list(info = data.table(scenario = sc$key, label = sc$label, change = sc$change,
                                                status = paste("data build failed:",
                                                               if (inherits(x, "error")) conditionMessage(x) else "no data")),
                              rows = NULL)
    next
  }
  extra <- c(if (!is.null(attr(x, "reclassified"))) paste0("reclassified blocks: ", attr(x, "reclassified")),
             if (!is.null(attr(x, "removed"))) paste0("future-filled values removed: ", attr(x, "removed")))
  results[[sc$key]] <- run_scenario(sc$key, sc$label, x, sc$baseline, sc$tv,
                                    paste(c(sc$change, extra), collapse = "; "))
  rm(x); invisible(gc(verbose = FALSE))
}
scenario_info <- rbindlist(lapply(results, `[[`, "info"), fill = TRUE)
scenario_rows <- rbindlist(lapply(results, `[[`, "rows"), fill = TRUE)
for (v in c("patients", "early_initiators", "later_or_never", "events_28d")) {
  if (v %in% names(scenario_info)) set(scenario_info, j = v, value = cnt(scenario_info[[v]]))
}
write_out(scenario_info, "B_scenario_status_and_weights.csv")
write_out(scenario_rows, "B_scenario_estimates_all_methods.csv")

# Reproduction check against the saved 07 result.
saved <- fread(file.path(aggregate_in, "five_method_results.csv"))
reproduction_difference <- NA_real_
if (nrow(scenario_rows) && "S00" %in% scenario_rows$scenario) {
  reproduction_difference <- abs(scenario_rows[scenario == "S00" & method_key == "fed_ccw", risk_difference] -
                                   saved[method_key == "fed_ccw", risk_difference])
}
note("Reproduction of saved 07 federated CCW RD: absolute difference = ", signif(reproduction_difference, 3))

# ---- A9: positivity in the primary refit ----------------------------------------

if (!is.null(primary_analysis)) {
  d <- as.data.table(primary_analysis$data)[
    .time <= pmin(.S, tau) & .time <= adherence_end_m,
    .(.site, .uid = as.character(.uid), .time, .init, hospital_block_id)]
  d[, probability := NA_real_]
  for (s in names(primary_analysis$site_components)) {
    cm <- primary_analysis$site_components[[s]]
    rows <- which(d$.site == s)
    d[rows, probability := cm$Hden[cbind(match(.uid, cm$uid), .time)]]
  }
  d <- merge(d, u[, .(hospital_block_id, covid, early)], by = "hospital_block_id")
  a9 <- d[, .(decision_rows = .N, initiations = sum(.init),
              observed_initiation_rate = mean(.init),
              mean_predicted = mean(probability),
              p01 = q_num(probability, 0.01), median = q_num(probability, 0.5),
              p99 = q_num(probability, 0.99),
              percent_below_0_01 = 100 * mean(probability < 0.01),
              percent_above_0_50 = 100 * mean(probability > 0.50)),
          by = .(covid, interval = .time)]
  setorder(a9, covid, interval)
  a9[, `:=`(decision_rows = cnt(decision_rows), initiations = cnt(initiations))]
  write_out(a9, "A9_initiation_hazard_positivity_by_covid.csv")
}

# ---- Figure ----------------------------------------------------------------------

if (nrow(scenario_rows)) {
  show <- scenario_rows[method_key %in% c("fed_ccw", "landmark_ipw", "perprotocol_naive")]
  plot_dt <- rbindlist(list(
    show[, .(label, scenario, method, estimand = "28-day risk difference",
             estimate = risk_difference, lower = risk_difference_lower, upper = risk_difference_upper)],
    show[, .(label, scenario, method, estimand = "28-day RMST difference (days)",
             estimate = rmst_difference_days, lower = rmst_difference_lower_days,
             upper = rmst_difference_upper_days)]))
  order_labels <- unique(scenario_rows[order(scenario), paste(scenario, label)])
  plot_dt[, row_label := factor(paste(scenario, label), levels = rev(order_labels))]
  plot_dt[, estimand := factor(estimand, levels = c("28-day risk difference", "28-day RMST difference (days)"))]
  offsets <- c("Federated CCW" = 0.22, "Federated landmark IPW" = 0, "Per-protocol, unweighted" = -0.22)
  plot_dt[, y := as.integer(row_label) + offsets[method]]
  p <- ggplot(plot_dt, aes(estimate, y, color = method)) +
    geom_vline(xintercept = 0, linetype = 3, color = "grey45") +
    geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.12, orientation = "y", na.rm = TRUE) +
    geom_point(size = 2, na.rm = TRUE) +
    scale_y_continuous(breaks = seq_along(levels(plot_dt$row_label)),
                       labels = levels(plot_dt$row_label)) +
    scale_color_manual(values = c("Federated CCW" = "#2878A5", "Federated landmark IPW" = "#E69F00",
                                  "Per-protocol, unweighted" = "#7F7F7F")) +
    facet_wrap(~estimand, scales = "free_x") +
    labs(title = "Harm-signal diagnostics: one change per scenario",
         subtitle = paste0(PRIMARY_OUTCOME, "; positive RD / negative RMST difference = worse with early initiation"),
         x = "Estimate and 95% CI (nuisance models treated as fixed)", y = NULL, color = NULL) +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(out, "B_scenario_forest.png"), p, width = 13,
         height = max(5, 0.45 * length(order_labels) + 2.5), dpi = 200, limitsize = FALSE)
}

# ---- Report ------------------------------------------------------------------------

fmt <- function(x, d = 1) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
fmt_rd <- function(k) {
  if (!nrow(scenario_rows)) return("not run")
  r <- scenario_rows[scenario == k & method_key == "fed_ccw"]
  if (!nrow(r)) return("not run")
  sprintf("%+.3f (%+.3f to %+.3f); by grace end %+.3f, after grace %+.3f",
          r$risk_difference, r$risk_difference_lower, r$risk_difference_upper,
          r$risk_by_grace_end_early - r$risk_by_grace_end_comparison, r$risk_difference_after_grace_end)
}
all_row <- a1[site == "All sites"]
early_drugs <- a3[initiation_group == "Early (within grace)"]
covid_rows <- a4[stratifier == "COVID-19 (1 = yes)"]
report <- c(
  "# Harm-signal diagnostics (script 09)", "",
  paste0("Run root: `", run_root, "`  "),
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "  "),
  paste0("Grace period: ", grace_hours, " h; outcome: ", design$outcome), "",
  "## Checks",
  paste0("- Reproduction of the saved 07 federated CCW RD: absolute difference ", signif(reproduction_difference, 3),
         " (should be ~0)."),
  paste0("- Covariate reprocessing reproduces 07 model columns: max abs difference ", signif(reprocess_check, 3), "."),
  paste0("- COVID-19 flag source: ", if (length(covid_sources)) paste(covid_sources, collapse = " + ") else "none", "."),
  paste0("- Vasopressor indicator: ", vaso_status, "."), "",
  "## A. Descriptive findings",
  paste0("- Comparison arm: ", fmt(all_row$percent_of_comparison_arm_later_initiation),
         "% of later-or-never patients started a qualifying steroid later (median ",
         fmt(all_row$later_start_hours_median), " h after time zero). If this is high, the contrast is early vs delayed, not steroid vs none."),
  paste0("- Event timing: ", fmt(a2_key$percent_early_events_same_interval), "% of early-initiator events occurred in the same 6-h interval as the first dose and ",
         fmt(a2_key$percent_early_events_within_24h), "% within 24 h of it. A large share points to rescue/terminal treatment (reverse causation)."),
  paste0("- First drug among early initiators: ",
         paste(sprintf("%s %s%% (crude risk %s%%)", early_drugs$first_drug, fmt(early_drugs$percent_of_group),
                       fmt(early_drugs$crude_risk_28d)), collapse = "; "), "."),
  paste0("- COVID-19: early-initiation share ",
         paste(sprintf("%s = %s%%", ifelse(covid_rows$level == "1", "COVID", "non-COVID"),
                       fmt(covid_rows$percent_early)), collapse = ", "),
         "; crude RD (percentage points) ",
         paste(sprintf("%s = %s", ifelse(covid_rows$level == "1", "COVID", "non-COVID"),
                       fmt(covid_rows$crude_rd_percentage_points)), collapse = ", "), "."),
  paste0("- COVID coding: ", paste(sprintf("%s n=%s (early %s%%, no steroid in block %s%%)", a10$covid_type,
                                           a10$patients, fmt(a10$percent_early), fmt(a10$percent_no_systemic_steroid)),
                                   collapse = "; "), "."),
  "- Largest time-zero differences (early minus not early, SMD):",
  paste0("  - ", head(a5[!is.na(smd_early_minus_not_early),
                          sprintf("%s: %s (%s)", variable, fmt(smd_early_minus_not_early, 2), direction)], 8)),
  "",
  "## B. Federated CCW risk difference by scenario (95% CI)",
  vapply(names(scenarios), function(k) paste0("- ", k, " ", scenarios[[k]]$label, ": ", fmt_rd(k)), character(1)),
  "",
  "## How to read the scenarios",
  "- S01-S05 move toward zero or reverse: COVID-19 (near-universal dexamethasone, distinct mortality) is confounding the pooled estimate.",
  "- S06 moves toward zero: patients already on steroids who still progressed (steroid failures / prevalent users) drive the harm.",
  "- S07 moves toward zero: deaths shortly after a rescue dose are being attributed to early treatment.",
  "- S08 changes materially: values measured after treatment are leaking into the initiation model.",
  "- S09 moves toward zero (and hydrocortisone dominates A3 with vasopressors at initiation): shock developing after time zero is an unmeasured time-varying confounder.",
  "- 'By grace end' vs 'after grace' split: harm that accrues mostly after the grace period is a between-group difference in later risk, not an artefact of the grace-period handling.",
  "- S11/S12 move toward zero: patients without coded pneumonia (incidental COVID-19, other causes of respiratory failure) were driving the contrast; fix eligibility in 01.",
  "- S13-S15 differ: the signal is concentrated in one support stratum (look for unmeasured severity there, e.g., oxygenation on IMV).",
  "- S16 moves toward zero: secondary-position pneumonia codes admit respiratory failure from other causes.",
  "- If nothing moves the estimate, the remaining candidates are unmeasured severity (e.g., lactate, vasopressor dose) and the contrast itself (early vs delayed).",
  "",
  "## Notes",
  "- CIs treat fitted nuisance models and truncation cutoffs as fixed, as in 07.",
  "- Subgroup scenarios refit site-specific models within the subgroup; sites with too few initiators contribute constant-probability models.",
  "- Crude risks ignore administrative censoring; they are descriptive only.",
  paste0("- Small-cell threshold applied to counts: ", threshold, " (1 = no suppression).")
)
writeLines(report, file.path(out, "HARM_DIAGNOSTICS_REPORT.md"))
writeLines(log_lines, file.path(out, "run_log.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "SESSION_INFO.txt"))
writeLines("Complete", file.path(out, "COMPLETE.txt"))
cat("\n09 complete. Aggregate outputs: ", out, "\n", sep = "")
