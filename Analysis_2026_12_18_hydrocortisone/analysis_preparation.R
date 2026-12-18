# Shared preparation for this standalone dated analysis only.
prepare_analysis_inputs <- function(data_dir, cohort_dir, treatment_dir, sensitive_dir,
                               shareable_dir, grace_hours, cutoff_text, max_patients, write_eda_outputs=TRUE) {
  step_hours <- 6L; horizon_days <- 28L
  tau <- as.integer(grace_hours / step_hours)
  M <- as.integer(horizon_days * 24 / step_hours)
  sample_seed <- 20260814L
  data_cutoff_dttm <- as.POSIXct(paste0(as.Date(cutoff_text), " 23:59:59"), tz="UTC")
  if (is.na(data_cutoff_dttm)) stop("DATA_CUTOFF_DATE must be YYYY-MM-DD")
  cohort_path <- file.path(cohort_dir, "adult_pneumonia_cohort.parquet")
  crosswalk_path <- file.path(cohort_dir, "adult_pneumonia_hospitalization_crosswalk.parquet")
  steroid_path <- file.path(treatment_dir, "qualifying_steroid_administrations.parquet")
  for (f in c(cohort_path, crosswalk_path, steroid_path))
    if (!file.exists(f)) stop("Missing upstream output: ", f, "; run scripts 01--04 first.")
  write_shareable_csv <- function(x, filename) {
    forbidden <- intersect(c("patient_id", "hospitalization_id", "hospital_block_id"), names(x))
    if (length(forbidden)) stop("Identifier in aggregate preparation output")
    fwrite(as.data.table(x), file.path(shareable_dir, filename), na="")
  }
  write_sensitive_csv <- function(x, filename) fwrite(as.data.table(x), file.path(sensitive_dir, filename), na="")
required_file <- function(filename) {
  path <- file.path(data_dir, filename)
  if (!file.exists(path)) stop("Required CLIF file not found: ", path)
  path
}

read_selected <- function(filename, columns) {
  path <- required_file(filename)
  dataset <- open_dataset(path)
  schema_names <- dataset$schema$names
  missing <- setdiff(columns, schema_names)
  if (length(missing)) {
    stop(filename, " is missing: ", paste(missing, collapse = ", "))
  }
  query <- dataset |> select(all_of(columns))
  if ("hospitalization_id" %in% columns && exists("crosswalk", inherits = TRUE)) {
    ids <- unique(get("crosswalk", inherits = TRUE)$hospitalization_id)
    query <- query |> filter(.data$hospitalization_id %in% ids)
  }
  if ("patient_id" %in% columns && !"hospitalization_id" %in% columns &&
      exists("cohort", inherits = TRUE)) {
    ids <- unique(get("cohort", inherits = TRUE)$patient_id)
    query <- query |> filter(.data$patient_id %in% ids)
  }
  query |> collect() |> as.data.table()
}

clean_code <- function(x) toupper(gsub("[^A-Z0-9]", "", as.character(x)))

to_interval <- function(hours) {
  result <- rep.int(M + 1L, length(hours))
  observed <- is.finite(hours)
  result[observed] <- pmin(
    M + 1L,
    pmax(1L, as.integer(ceiling(hours[observed] / step_hours)))
  )
  result
}

# ---- Hospitalization, demographics, outcome, comorbidities ------------------

message("Building baseline hospital-block cohort and 28-day in-hospital death/hospice outcome...")
cohort <- as.data.table(read_parquet(cohort_path, as_data_frame = TRUE))
support_subset <- Sys.getenv("SUPPORT_SUBGROUP", "all")
if (!support_subset %in% c("all", "imv", "nippv", "high_flow_nc")) stop("Invalid SUPPORT_SUBGROUP")
if (support_subset != "all") {
 cohort <- cohort[respiratory_support_category == support_subset]
 if (!nrow(cohort)) stop("Empty respiratory-support subgroup: ", support_subset)
}

assert_mapped_sites(cohort$source_site_id)
required_cohort_columns <- c(
  "hospital_block_id", "patient_id", "admission_dttm", "discharge_dttm",
  "age_at_admission", "respiratory_failure_start",
  "respiratory_support_category", "source_site_id"
)
missing_cohort_columns <- setdiff(required_cohort_columns, names(cohort))
if (length(missing_cohort_columns)) {
  stop(
    "The cohort is not the revised block-level output; missing: ",
    paste(missing_cohort_columns, collapse = ", "),
    "\nRerun 01_build_adult_pneumonia_cohort.R."
  )
}
cohort[, `:=`(
  hospital_block_id = as.character(hospital_block_id),
  patient_id = as.character(patient_id),
  admission_dttm = as.POSIXct(admission_dttm, tz = "UTC"),
  discharge_dttm = as.POSIXct(discharge_dttm, tz = "UTC"),
  respiratory_failure_start = as.POSIXct(respiratory_failure_start, tz = "UTC"),
  index_dttm = as.POSIXct(respiratory_failure_start, tz = "UTC")
)]
if (anyDuplicated(cohort$patient_id)) {
  stop("The revised cohort must contain exactly one block per patient.")
}

crosswalk <- as.data.table(read_parquet(crosswalk_path, as_data_frame = TRUE))
required_crosswalk_columns <- c(
  "patient_id", "hospital_block_id", "hospitalization_id"
)
missing_crosswalk_columns <- setdiff(required_crosswalk_columns, names(crosswalk))
if (length(missing_crosswalk_columns)) {
  stop(
    "Hospital-block crosswalk is missing: ",
    paste(missing_crosswalk_columns, collapse = ", ")
  )
}
crosswalk[, `:=`(
  patient_id = as.character(patient_id),
  hospital_block_id = as.character(hospital_block_id),
  hospitalization_id = as.character(hospitalization_id)
)]
crosswalk <- unique(crosswalk)
if (support_subset != "all") crosswalk <- crosswalk[hospital_block_id %in% cohort$hospital_block_id]
if (!all(crosswalk$hospital_block_id %in% cohort$hospital_block_id)) {
  stop("Crosswalk contains blocks absent from the selected cohort.")
}
if (crosswalk[, uniqueN(hospital_block_id), by = hospitalization_id][V1 > 1L, .N]) {
  stop("A hospitalization_id maps to more than one selected hospital block.")
}

# Sampling occurs before auxiliary CLIF tables are loaded or the longitudinal
# grid is built. Because 01 already selected one block per patient, the sampled
# patient, block, and independent analysis-unit counts are identical.
full_patients <- uniqueN(cohort$patient_id)
full_blocks <- uniqueN(cohort$hospital_block_id)
full_component_hospitalizations <- uniqueN(crosswalk$hospitalization_id)
if (max_patients > 0L && full_patients > max_patients) {
  set.seed(sample_seed)
  sampled_patient_ids <- sample(
    sort(unique(cohort$patient_id)),
    size = max_patients,
    replace = FALSE
  )
  cohort <- cohort[patient_id %in% sampled_patient_ids]
  crosswalk <- crosswalk[patient_id %in% sampled_patient_ids]
  message(
    "Random sample retained ", uniqueN(cohort$patient_id),
    " patients, ", uniqueN(cohort$hospital_block_id), " hospital blocks, and ",
    uniqueN(crosswalk$hospitalization_id), " component hospitalization IDs."
  )
} else {
  message(
    "Full cohort retained because it contains only ", full_patients,
    " patients."
  )
}

sampling_summary <- data.table(
  measure = c(
    "sample_seed", "maximum_patients_requested", "full_cohort_patients",
    "full_cohort_hospital_blocks", "full_component_hospitalizations",
    "sampled_patients", "sampled_hospital_blocks",
    "sampled_component_hospitalizations"
  ),
  value = c(
    sample_seed, max_patients, full_patients, full_blocks,
    full_component_hospitalizations, uniqueN(cohort$patient_id),
    uniqueN(cohort$hospital_block_id), uniqueN(crosswalk$hospitalization_id)
  )
)
write_shareable_csv(sampling_summary, "analysis_sampling_summary.csv")

map_to_selected_blocks <- function(x) {
  x[, hospitalization_id := as.character(hospitalization_id)]
  x <- x[hospitalization_id %in% crosswalk$hospitalization_id]
  merge(
    x,
    crosswalk[, .(hospitalization_id, hospital_block_id)],
    by = "hospitalization_id",
    all = FALSE,
    sort = FALSE
  )
}

patient <- read_selected(
  "clif_patient.parquet",
  c(
    "patient_id", "sex_category", "race_category", "ethnicity_category",
    "death_dttm"
  )
)
patient[, patient_id := as.character(patient_id)]
patient <- unique(patient, by = "patient_id")

new_patient_columns <- setdiff(names(patient), names(cohort))
cohort <- merge(
  cohort,
  patient[, c("patient_id", new_patient_columns), with = FALSE],
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

diagnosis <- read_selected(
  "clif_hospital_diagnosis.parquet",
  c("hospitalization_id", "diagnosis_code", "diagnosis_code_format",
    "poa_present")
)
diagnosis[, `:=`(
  hospitalization_id = as.character(hospitalization_id),
  code = clean_code(diagnosis_code),
  format = toupper(gsub("[^A-Z0-9]", "", as.character(diagnosis_code_format)))
)]
diagnosis <- diagnosis[
  tolower(trimws(as.character(poa_present))) %chin%
    c("1", "true", "t", "yes", "y")
]
diagnosis <- map_to_selected_blocks(diagnosis)

# User-supplied AHRQ v2027-1-based mappings with the requested custom definitions.
# Immunosuppression uses the supplied AHRQ QI v6.0 IMMUNID list.
diagnosis[, chronic_lung := as.integer(fcoalesce(
  (format == "ICD10CM" & grepl("^(J(4[0-7]|6[0-7])|I27[0-9]|I28[0-9])", code)) |
    (format == "ICD9CM" & grepl("^(49[0-6]|50[0-5])", code)), FALSE
))]

icd10_pattern <- paste0(
  "^(",
  "E08(0[01]|1[01]|9)|",
  "E09(0[01]|1[01]|9)|",
  "E10(1[01]|9)|",
  "E11(0[01]|1[01]|9|A)|",
  "E13(0[01]|1[01]|9)|",
  "O24(0(1[1239]|[23])|1(1[1239]|[23])|3(1[1239]|[23])|4[123](0|4|5|9)|8(1[1239]|[23])|9(1[1239]|[23]))",
  ")$"
)
diagnosis[, uncontrolled_diabetes := as.integer(fcoalesce(
  (format == "ICD10CM" & grepl(icd10_pattern, code)) |
    (format == "ICD9CM" & grepl("^250[0-9][23]$", code)), FALSE
))]

immunid_codes <- c(
  "B20", "B59", "C802", "C888", "C9440", "C9441", "C9442", "C946",
  "D4622", "D471", "D479", "D47Z1",
  "I1311", "I132", "K912", "M359", "N185", "N186",
  "T8600", "T8601", "T8602", "T8603", "T8609", "T8610",
  "D47Z9", "D6109", "D61810", "D61811", "D61818",
  "D700", "D701", "D702", "D704", "D708", "D709", "D71", "D720", "D72810",
  "T8611", "T8612", "T8613", "T8619",
  "T8620", "T8621", "T8622", "T8623", "T86290", "T86298",
  "T8630", "T8631", "T8632", "T8633",
  "D72818", "D72819", "D7381", "D7581", "D761", "D762", "D763",
  "D800", "D801", "D802", "D803", "D804", "D805", "D806",
  "T8639", "T8640", "T8641", "T8642", "T8643", "T8649", "T865",
  "T86810", "T86811", "T86812", "T86818", "T86819", "T86830", "T86831",
  "D807", "D808", "D809",
  "D810", "D811", "D812", "D814", "D816", "D817", "D8189", "D819",
  "D820", "D821", "D822",
  "T86832", "T86838", "T86839",
  "T86850", "T86851", "T86852", "T86858", "T86859",
  "T86890", "T86891", "T86892", "T86898", "T86899", "T8690",
  "D823", "D824", "D828", "D829",
  "D830", "D831", "D832", "D838", "D839",
  "D840", "D841", "D848", "D849", "D893",
  "T8691", "T8692", "T8693", "T8699",
  "Z4821", "Z4822", "Z4823", "Z4824", "Z48280", "Z48290", "Z48298",
  "Z4901", "Z4902", "Z4931",
  "D89810", "D89811", "D89812", "D89813", "D8982", "D8989", "D899",
  "E40", "E41", "E42", "E43", "I120",
  "Z940", "Z941", "Z942", "Z943", "Z944",
  "Z9481", "Z9482", "Z9483", "Z9484", "Z9489", "Z992"
)
diagnosis[, immunosuppressed_dx := as.integer(fcoalesce(
  (format == "ICD10CM" & code %in% immunid_codes) |
    (format == "ICD9CM" & grepl("^(042|279|V42|V5865)", code)), FALSE
))]
diagnosis[, immunosuppressed := immunosuppressed_dx]

diagnosis[, metastatic_solid_tumor := as.integer(fcoalesce(
  (format == "ICD10CM" & grepl("^C(7[7-9]|80)", code)) |
    (format == "ICD9CM" & grepl("^19[6-9]", code)), FALSE
))]
diagnosis[, hematologic_malignancy := as.integer(fcoalesce(
  (format == "ICD10CM" & grepl("^(C8[1-9]|C9[0-6]|D47Z9)", code)) |
    (format == "ICD9CM" & grepl("^(20[0-8]|2387)", code)), FALSE
))]
hf_icd10_codes <- c(
  "I0981", "I110", "I130", "I132", "I501",
  "I5020", "I5021", "I5022", "I5023",
  "I5030", "I5031", "I5032", "I5033",
  "I5040", "I5041", "I5042", "I5043",
  "I50810", "I50811", "I50812", "I50813", "I50814",
  "I5082", "I5083", "I5084", "I5089", "I509", "I5181",
  "I97130", "I97131", "O29121", "O29122", "O29123", "O29129",
  "R570", "Z95811", "Z95812"
)
diagnosis[, heart_failure := as.integer(fcoalesce(
  (format == "ICD10CM" & code %in% hf_icd10_codes) |
    (format == "ICD9CM" & grepl("^428", code)), FALSE
))]
ckd_elixhauser_icd10 <- c(
  "I120", "I1311", "I132", "N184", "N185", "N186",
  "Z4901", "Z4902", "Z4931", "Z4932",
  "Z9115", "Z91151", "Z91158", "Z940", "Z992"
)
diagnosis[, chronic_kidney_disease := as.integer(fcoalesce(
  (format == "ICD10CM" & (grepl("^N(18|19)", code) | code %in% ckd_elixhauser_icd10)) |
    (format == "ICD9CM" & grepl("^585", code)), FALSE
))]

comorbidities <- diagnosis[
  ,
  .(
    chronic_lung = max(chronic_lung),
    uncontrolled_diabetes = max(uncontrolled_diabetes),
    immunosuppressed = max(immunosuppressed),
    metastatic_solid_tumor = max(metastatic_solid_tumor),
    hematologic_malignancy = max(hematologic_malignancy),
    heart_failure = max(heart_failure),
    chronic_kidney_disease = max(chronic_kidney_disease)
  ),
  by = hospital_block_id
]
cohort <- merge(
  cohort,
  comorbidities,
  by = "hospital_block_id",
  all.x = TRUE,
  sort = FALSE
)
comorbidity_names <- c(
  "chronic_lung", "uncontrolled_diabetes", "immunosuppressed",
  "metastatic_solid_tumor", "hematologic_malignancy", "heart_failure",
  "chronic_kidney_disease"
)
for (variable in comorbidity_names) setnafill(cohort, "const", 0, cols = variable)

# The primary endpoint excludes deaths after the selected hospital block.
cohort <- derive_primary_outcome(cohort,"index_dttm")
write_outcome_definition(cohort,shareable_dir,data_cutoff_dttm)
cohort[, censor_hours := as.numeric(difftime(
  data_cutoff_dttm, index_dttm, units = "hours"
))]
if (any(cohort$censor_hours < 0, na.rm = TRUE)) {
  stop("At least one cohort time zero occurs after the data cutoff.")
}
cohort[, delta := as.integer(
  is.finite(event_hours) & event_hours <= horizon_days * 24 &
    event_hours <= censor_hours
)]
cohort[, T_event := fifelse(delta == 1L, to_interval(event_hours), M + 1L)]
cohort[, T_censor := fifelse(
  censor_hours < horizon_days * 24,
  pmin(M, pmax(1L, as.integer(floor(censor_hours / step_hours)) + 1L)),
  M + 1L
)]
cohort[, T_obs := pmin(T_event, T_censor, M)]

cohort[, `:=`(
  age_z = (as.numeric(age_at_admission) - 65) / 10,
  female = fifelse(tolower(sex_category) == "female", 1L, 0L, 0L),
  sex_missing = as.integer(
    is.na(sex_category) | !tolower(sex_category) %in% c("female", "male")
  ),
  baseline_support_imv = as.integer(respiratory_support_category == "imv"),
  baseline_support_nippv = as.integer(respiratory_support_category %chin% c("nippv", "cpap")),
  admission_year_z = (as.integer(format(index_dttm, "%Y")) - 2021) / 5,
  admission_season_sin = sin(2 * pi * as.integer(format(index_dttm, "%m")) / 12),
  admission_season_cos = cos(2 * pi * as.integer(format(index_dttm, "%m")) / 12)
)]

# Initial location proxies. Hospital identity is the federating/site-stratifying
# variable and therefore is not duplicated as a patient-level model covariate.
adt <- read_selected(
  "clif_adt.parquet",
  c("hospitalization_id", "in_dttm", "out_dttm", "location_category")
)
adt <- map_to_selected_blocks(adt)
adt <- merge(
  adt,
  cohort[, .(hospital_block_id, index_dttm)],
  by = "hospital_block_id",
  all.x = TRUE,
  sort = FALSE
)
adt[, `:=`(
  in_dttm = as.POSIXct(in_dttm, tz = "UTC"),
  out_dttm = as.POSIXct(out_dttm, tz = "UTC")
)]
adt[, `:=`(
  contains_index = as.integer(
    !is.na(in_dttm) & in_dttm <= index_dttm &
      (is.na(out_dttm) | out_dttm >= index_dttm)
  ),
  prior_to_index = as.integer(!is.na(in_dttm) & in_dttm <= index_dttm),
  distance = abs(as.numeric(difftime(in_dttm, index_dttm, units = "hours")))
)]
setorder(adt, hospital_block_id, -contains_index, -prior_to_index, distance)
initial_location <- adt[, .SD[1L], by = hospital_block_id]
initial_location[, location_text := tolower(as.character(location_category))]
initial_location[, `:=`(
  initial_location_icu = as.integer(grepl("icu|intensive", location_text)),
  initial_location_ed = as.integer(grepl("emerg|ed", location_text))
)]
cohort <- merge(
  cohort,
  initial_location[, .(
    hospital_block_id,
    initial_location_icu,
    initial_location_ed
  )],
  by = "hospital_block_id",
  all.x = TRUE,
  sort = FALSE
)
setnafill(
  cohort,
  "const",
  0,
  cols = c("initial_location_icu", "initial_location_ed")
)

# ---- Qualifying glucocorticoid initiation -----------------------------------

message("Reading qualifying systemic glucocorticoid administrations...")
steroid <- as.data.table(read_parquet(steroid_path, as_data_frame = TRUE))
required_steroid <- c("hospital_block_id", "admin_dttm")
missing_steroid <- setdiff(required_steroid, names(steroid))
if (length(missing_steroid)) {
  stop("Qualifying steroid file is missing: ",
       paste(missing_steroid, collapse = ", "))
}
target_drug <- "hydrocortisone"
allowed_drugs <- c("dexamethasone","hydrocortisone","prednisone","methylprednisolone","prednisolone")
if (!target_drug %in% c("all",allowed_drugs)) stop("Invalid TARGET_STEROID")
if (!"med_category_clean" %in% names(steroid)) stop("Rebuild 04 with drug-specific metadata")
if (target_drug != "all" && any(is.na(steroid$med_category_clean) | steroid$med_category_clean != target_drug))
  stop("04 outputs do not match TARGET_STEROID; use the matching drug treatment folder")
definition <- fread(file.path(treatment_dir,"steroid_treatment_definition.csv"))
if (!identical(definition[parameter=="target_drug",value],target_drug))
  stop("Treatment metadata do not match TARGET_STEROID; rebuild 04")
steroid[, `:=`(
  hospital_block_id = as.character(hospital_block_id),
  admin_dttm = as.POSIXct(admin_dttm, tz = "UTC")
)]
steroid <- unique(steroid[
  hospital_block_id %in% cohort$hospital_block_id,
  .(hospital_block_id, admin_dttm)
])
steroid <- merge(
  steroid,
  cohort[, .(hospital_block_id, index_dttm, discharge_dttm, event_dttm)],
  by = "hospital_block_id", all.x = TRUE, sort = FALSE
)
steroid[, treatment_hours := as.numeric(difftime(
  admin_dttm, index_dttm, units = "hours"
))]
steroid <- steroid[
  is.finite(treatment_hours) & treatment_hours >= 0 &
    treatment_hours <= horizon_days * 24 & admin_dttm <= discharge_dttm &
    admin_dttm <= data_cutoff_dttm &
    (is.na(event_dttm) | admin_dttm <= event_dttm)
]
first_steroid <- steroid[order(admin_dttm), .SD[1L], by = hospital_block_id]
cohort <- merge(
  cohort,
  first_steroid[, .(hospital_block_id, treatment_dttm = admin_dttm,
                     treatment_hours)],
  by = "hospital_block_id", all.x = TRUE, sort = FALSE
)
cohort[, S := to_interval(treatment_hours)]
cohort[S > T_event | S > T_censor, S := M + 1L]
cohort[, A_tau := as.integer(S <= tau)]
cohort[, discharge_hours := as.numeric(difftime(discharge_dttm,index_dttm,units="hours"))]
cohort[, ordinary_alive_discharge := is.na(event_dttm) & is.finite(discharge_hours) & discharge_hours >= 0 &
  discharge_dttm <= data_cutoff_dttm & !is.na(outcome_discharge_category) &
  !outcome_discharge_category %in% c("", "expired", "still admitted", "still_admitted", "unknown", "unspecified", "na", "n/a")]
cohort[, adherence_end_m := fifelse(ordinary_alive_discharge,
  pmin(M,pmax(0L,as.integer(ceiling(discharge_hours/step_hours)))),M)]
cohort[ordinary_alive_discharge == TRUE, `:=`(T_censor = M + 1L, T_obs = M)]
cohort[, early_alive_discharge_untreated := ordinary_alive_discharge & discharge_hours <= grace_hours &
  (!is.finite(treatment_hours) | treatment_hours > discharge_hours)]
write_shareable_csv(cohort[,.(patients=.N,
  untreated_alive_discharge_by_grace=sum(early_alive_discharge_untreated),
  alive_discharge_by_grace_after_initiation=sum(ordinary_alive_discharge & discharge_hours<=grace_hours & !early_alive_discharge_untreated)),
  by=.(site=source_site_id)],"early_alive_discharge_strategy_audit.csv")

# Raw outcome counts. These are descriptive cohort quantities, not adjusted
# causal estimates. In particular, treatment-group comparisons can be affected
# by treatment-confounding and by primary events that occur before the grace period ends.
events_within_grace <- cohort[
  delta == 1L & is.finite(event_hours) & event_hours <= grace_hours,
  .N
]
events_after_grace <- cohort[
  delta == 1L & is.finite(event_hours) & event_hours > grace_hours,
  .N
]
events_28d <- cohort[delta == 1L, .N]
cohort_outcome_summary <- data.table(
  measure = c(
    "final sampled cohort",
    paste0("primary event within ", grace_hours, " hours of time zero"),
    paste0("primary event after ", grace_hours, " hours through day ", horizon_days),
    paste0("all primary events within ", horizon_days, " days"),
    paste0("no observed primary event within ", horizon_days, " days")
  ),
  n = c(
    nrow(cohort),
    events_within_grace,
    events_after_grace,
    events_28d,
    nrow(cohort) - events_28d
  )
)
cohort_outcome_summary[, percent_of_cohort := 100 * n / nrow(cohort)]
write_shareable_csv(cohort_outcome_summary, "cohort_outcome_summary.csv")

outcome_by_observed_treatment <- cohort[
  ,
  .(
    hospital_blocks = .N,
    events_within_grace = sum(
      delta == 1L & is.finite(event_hours) & event_hours <= grace_hours
    ),
    events_28d = sum(delta == 1L)
  ),
  by = .(glucocorticoid_within_grace = A_tau)
]
outcome_by_observed_treatment[, `:=`(
  events_within_grace_percent = 100 * events_within_grace / hospital_blocks,
  events_28d_percent = 100 * events_28d / hospital_blocks,
  interpretation = paste(
    "Descriptive only; observed treatment groups are not baseline randomized",
    "groups and an early primary event can prevent treatment initiation."
  )
)]
write_shareable_csv(
  outcome_by_observed_treatment,
  "cohort_outcome_by_observed_grace_period_treatment.csv"
)

# ---- Actual Hopkins hospitals as sites --------------------------------------

cohort[, site := as.character(source_site_id)]
if (anyNA(cohort$site) || any(!nzchar(cohort$site))) {
  stop("Every analysis unit must have a nonmissing source_site_id.")
}
if (uniqueN(cohort$site) < 2L) stop("At least two hospitals are required.")
patient_sites <- unique(cohort[, .(patient_id, site)])

# ---- Person-interval grid ----------------------------------------------------

grid <- cohort[
  ,
  .(m = seq_len(T_obs)),
  by = .(
    hospital_block_id,
    patient_id,
    site,
    index_dttm,
    admission_dttm,
    discharge_dttm,
    adherence_end_m,
    early_alive_discharge_untreated,
    event_dttm,
    S,
    A_tau,
    T_event,
    T_censor,
    T_obs,
    delta,
    age_z,
    female,
    sex_missing,
    admission_year_z,
    admission_season_sin,
    admission_season_cos,
    baseline_support_imv,
    baseline_support_nippv,
    initial_location_icu,
    initial_location_ed,
    chronic_lung,
    uncontrolled_diabetes,
    immunosuppressed,
    metastatic_solid_tumor,
    hematologic_malignancy,
    heart_failure,
    chronic_kidney_disease
  )
]
grid[, decision_dttm := index_dttm + (m - 1L) * step_hours * 3600]

rolling_last <- function(measurement, time_col, value_col, output_col,
                         lookback_hours = 24) {
  if (!nrow(measurement)) {
    answer <- unique(grid[, .(hospital_block_id, m)])
    answer[, (output_col) := NA_real_]
    return(answer)
  }
  measurement <- copy(measurement)
  block <- match(measurement$hospital_block_id,cohort$hospital_block_id)
  measured <- as.numeric(as.POSIXct(measurement[[time_col]],tz="UTC"))
  end <- pmin(as.numeric(cohort$discharge_dttm[block]),as.numeric(data_cutoff_dttm))
  death <- as.numeric(cohort$event_dttm[block]); end[is.finite(death)] <- pmin(end[is.finite(death)],death[is.finite(death)])
  keep <- is.finite(measured)&measured>=as.numeric(cohort$admission_dttm[block])&measured<=end
  measurement <- measurement[which(keep)]
  measurement[, (value_col) := screen_measurements(get(value_col), output_col)]
  x <- measurement[
    !is.na(get(time_col)) & is.finite(as.numeric(get(value_col))),
    .(
      hospital_block_id = as.character(hospital_block_id),
      recorded_dttm = as.POSIXct(get(time_col), tz = "UTC"),
      measurement_seconds = as.numeric(get(time_col)),
      value = as.numeric(get(value_col))
    )
  ]
  if(output_col=="support_code") {
    setorder(x,hospital_block_id,recorded_dttm,value)
    x <- unique(x,by=c("hospital_block_id","recorded_dttm"),fromLast=TRUE)
  }
  setkey(x, hospital_block_id, recorded_dttm)
  answer <- x[
    grid[, .(hospital_block_id, m, decision_dttm)],
    on = .(hospital_block_id, recorded_dttm <= decision_dttm),
    mult = "last",
    .(
      hospital_block_id = i.hospital_block_id,
      m = i.m,
      decision_dttm = i.decision_dttm,
      measurement_seconds = x.measurement_seconds,
      value = x.value
    )
  ]
  answer[, age_hours := as.numeric(decision_dttm) / 3600 - measurement_seconds / 3600]
  answer[!is.finite(age_hours) | age_hours < 0 | age_hours > lookback_hours,
         value := NA_real_]
  answer <- fill_adjacent_measurements(answer,x,grid,output_col,tau,shareable_dir,sensitive_dir)
  answer[, c("decision_dttm", "measurement_seconds", "age_hours") := NULL]
  setnames(answer, "value", output_col)
  answer
}

# ---- Vitals ------------------------------------------------------------------

message("Aligning temperature, SpO2, and MAP...")
vitals <- read_selected(
  "clif_vitals.parquet",
  c("hospitalization_id", "recorded_dttm", "vital_category", "vital_value")
)
vitals <- map_to_selected_blocks(vitals)
vitals[, vital_category := gsub(
  "[^a-z0-9]+", "_", tolower(trimws(as.character(vital_category)))
)]
vitals <- vitals[
  vital_category %chin% c(
    "temperature", "temperature_c", "temp_c", "spo2", "map",
    "mean_arterial_pressure"
  )
]
# Raw range audit precedes cleaning; invalid readings never hide older valid ones.
raw_screen_audit <- list()
audit_raw <- function(x, value_col, variable) {
  y <- merge(x, cohort[,.(hospital_block_id,site,index_dttm)], by="hospital_block_id")
  y[, hours := as.numeric(difftime(recorded_dttm,index_dttm,units="hours"))]
  y <- y[is.finite(hours) & hours >= -24 & hours <= 672]
  raw_screen_audit[[variable]] <<- y[, {
    z <- as.numeric(get(value_col)); cleaned <- screen_measurements(z,variable)
    .(records=.N, finite_records=sum(is.finite(z)), rejected=sum(is.finite(z)&!is.finite(cleaned)),
      raw_min=if(any(is.finite(z)))min(z[is.finite(z)]) else NA_real_,
      raw_max=if(any(is.finite(z)))max(z[is.finite(z)]) else NA_real_)
  }, by=site][,variable:=variable]
}
audit_raw(vitals[vital_category %chin% c("temperature","temperature_c","temp_c")],"vital_value","temperature")
audit_raw(vitals[vital_category=="spo2"],"vital_value","spo2")
audit_raw(vitals[vital_category %chin% c("map","mean_arterial_pressure")],"vital_value","map_value")
temperature <- rolling_last(
  vitals[vital_category %chin% c("temperature", "temperature_c", "temp_c")],
  "recorded_dttm", "vital_value", "temperature", 12
)
sf_spo2_source <- copy(vitals[vital_category=="spo2"])
map_value <- rolling_last(
  vitals[vital_category %chin% c("map", "mean_arterial_pressure")],
  "recorded_dttm", "vital_value", "map_value", 12
)
rm(vitals); gc(verbose = FALSE)

# ---- Labs --------------------------------------------------------------------

message("Aligning laboratory covariates...")
lab_path <- required_file("clif_labs.parquet")
lab_dataset <- open_dataset(lab_path)
lab_schema <- lab_dataset$schema$names
lab_time_column <- if ("lab_collect_dttm" %in% lab_schema) {
  "lab_collect_dttm"
} else if ("lab_result_dttm" %in% lab_schema) {
  "lab_result_dttm"
} else stop("clif_labs.parquet lacks lab_collect_dttm/lab_result_dttm.")
lab_categories <- lab_dataset |>
  distinct(lab_category) |>
  collect() |>
  pull(lab_category) |>
  as.character()

normalize_lab_category <- function(x) {
  gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(x))))
}
# Explicit blood/serum aliases: do not combine venous and arterial blood gases,
# bilirubin fractions, or urine and serum measurements through broad regexes.
lab_aliases <- list(
  wbc = c("wbc", "white_blood_cell_count", "white_blood_cells"),
  glucose = c("glucose_serum", "serum_glucose", "glucose", "blood_glucose"),
  albumin = c("albumin", "albumin_serum", "serum_albumin"),
  platelet = c("platelet_count", "platelets", "platelet"),
  bilirubin = c("bilirubin_total", "total_bilirubin", "bilirubin"),
  creatinine = c("creatinine", "creatinine_serum", "serum_creatinine")
)
lab_map <- lapply(lab_aliases, function(aliases) {
  lab_categories[normalize_lab_category(lab_categories) %in% aliases]
})
lab_mapping_audit <- rbindlist(lapply(names(lab_map), function(variable) {
  matched <- lab_map[[variable]]
  data.table(
    variable = variable,
    matched_lab_category = if (length(matched)) paste(matched, collapse = ";") else NA_character_,
    mapping_available = length(matched) > 0L,
    definition = if (variable %in% c("ph", "paco2")) "arterial only" else "blood/serum"
  )
}))
write_shareable_csv(lab_mapping_audit, "laboratory_category_mapping.csv")
selected_lab_categories <- unique(unlist(lab_map, use.names = FALSE))
if (length(selected_lab_categories)) {
  labs <- lab_dataset |>
    filter(
      .data$hospitalization_id %in% crosswalk$hospitalization_id,
      .data$lab_category %in% selected_lab_categories
    ) |>
    select(
      hospitalization_id,
      all_of(lab_time_column),
      lab_category,
      lab_value_numeric
    ) |>
    collect() |>
    as.data.table()
  labs[, hospitalization_id := as.character(hospitalization_id)]
  setnames(labs, lab_time_column, "lab_dttm")
  labs <- map_to_selected_blocks(labs)
} else {
  labs <- data.table(
    hospitalization_id = character(),
    hospital_block_id = character(),
    lab_dttm = as.POSIXct(character()),
    lab_category = character(),
    lab_value_numeric = numeric()
  )
}

lab_roll <- function(name, lookback = 24) {
  rolling_last(
    labs[lab_category %in% lab_map[[name]]],
    "lab_dttm",
    "lab_value_numeric",
    name,
    lookback
  )
}
for (v in names(lab_map)) {
 z <- copy(labs[lab_category %in% lab_map[[v]]]); setnames(z,"lab_dttm","recorded_dttm")
 audit_raw(z,"lab_value_numeric",v)
}
wbc <- lab_roll("wbc")
glucose <- lab_roll("glucose")
albumin <- lab_roll("albumin", 48)
platelet <- lab_roll("platelet", 48)
bilirubin <- lab_roll("bilirubin", 48)
creatinine <- lab_roll("creatinine", 48)
rm(labs); gc(verbose = FALSE)

# ---- Respiratory support and GCS --------------------------------------------

message("Aligning respiratory support and GCS...")
respiratory <- read_selected(
  "clif_respiratory_support.parquet",
  c("hospitalization_id", "recorded_dttm", "device_category", "fio2_set")
)
respiratory <- map_to_selected_blocks(respiratory)
respiratory[, device_category_clean := gsub(
  "[^a-z0-9]+", "_", tolower(trimws(as.character(device_category)))
)]
respiratory[, support_code := match(map_support(device_category_clean), SUPPORT_LEVELS)]
audit_raw(respiratory,"fio2_set","fio2")
sf_links <- cohort[,.(hospital_block_id,admission_dttm,discharge_dttm,event_dttm)]
clip_sf <- function(z) {
 z<-merge(z,sf_links,by="hospital_block_id")
 z[recorded_dttm>=admission_dttm & recorded_dttm<=discharge_dttm & recorded_dttm<=data_cutoff_dttm &
   (is.na(event_dttm)|recorded_dttm<=event_dttm)]
}
sf_pairs <- build_sf_pairs(clip_sf(sf_spo2_source),clip_sf(respiratory))
sf_inputs <- sf_pairs_to_grid(sf_pairs,grid)
write_parquet(sf_pairs,file.path(sensitive_dir,"sf_measurement_pairs.parquet"))
sf_pairs <- merge(sf_pairs,cohort[,.(hospital_block_id,site,index_dttm)],by="hospital_block_id")
sf_pairs[,hours:=(spo2_seconds-as.numeric(index_dttm))/3600]
write_shareable_csv(sf_pairs[hours>=0 & hours<=672,.(measurements=.N,time_device_paired=sum(sf_reason%in%c("Eligible","SpO2 >97%")),eligible=sum(is.finite(sf_ratio))),by=.(site,sf_reason)],"sf_measurement_pairing_coverage.csv")
first_day<-sf_pairs[hours>=0 & hours<=24,.(patients_with_spo2=uniqueN(hospital_block_id),
 patients_with_eligible_sf=uniqueN(hospital_block_id[is.finite(sf_ratio)])),by=site]
first_day<-merge(cohort[,.(cohort_patients=.N),by=site],first_day,by="site",all.x=TRUE)
for(v in c("patients_with_spo2","patients_with_eligible_sf"))setnafill(first_day,"const",0,cols=v)
first_day[,eligible_percent:=100*patients_with_eligible_sf/cohort_patients]
write_shareable_csv(first_day,"sf_any_first_day_coverage.csv")
rm(sf_spo2_source)
support <- rolling_last(respiratory, "recorded_dttm", "support_code", "support_code", 12)
rm(respiratory); gc(verbose = FALSE)

assessment <- read_selected(
  "clif_patient_assessments.parquet",
  c("hospitalization_id", "recorded_dttm", "assessment_category", "numerical_value")
)
assessment <- map_to_selected_blocks(assessment)
assessment <- assessment[
  assessment_category == "gcs_total"
]
audit_raw(assessment,"numerical_value","gcs")
gcs <- rolling_last(
  assessment,
  "recorded_dttm",
  "numerical_value",
  "gcs",
  24
)
rm(assessment); gc(verbose = FALSE)

# ---- Merge and construct analysis covariates --------------------------------

message("Constructing longitudinal covariates and SOFA proxy...")
long <- copy(grid)
for (object_name in c(
  "temperature", "sf_inputs", "map_value", "wbc", "glucose", "albumin",
  "platelet", "bilirubin", "creatinine", "support", "gcs"
)) {
  long <- merge(
    long,
    get(object_name),
    by = c("hospital_block_id", "m"),
    all.x = TRUE,
    sort = FALSE
  )
}
setorder(long, site, hospital_block_id, m)

long[fio2 > 1.5, fio2 := fio2 / 100]
long[fio2 < 0.21 | fio2 > 1, fio2 := NA_real_]
long[spo2 < 70 | spo2 > 100, spo2 := NA_real_]
# sf_ratio is constructed at actual SpO2 times using strictly prior same-episode FiO2.
for(j in seq_along(SF_DUMMIES)) {
 level <- c("Undefined","250-300","200-250","120-200","<=120")[j]
 long[,(SF_DUMMIES[j]):=as.integer(sf_category==level)]
}
sf_coverage<-rbindlist(list(
 long[,.(scope="all_observed_rows",rows=.N,eligible=sum(is.finite(sf_ratio))),by=.(site,m,sf_reason)],
 long[m<=tau & m<=S & m<=adherence_end_m,.(scope="untreated_decisions_during_grace",rows=.N,eligible=sum(is.finite(sf_ratio))),by=.(site,m,sf_reason)]))
write_shareable_csv(sf_coverage,"sf_decision_time_coverage.csv")
write_shareable_csv(long[,.(patients=.N),by=.(site,m,sf_category)],"sf_category_counts_by_interval.csv")
write_shareable_csv(data.table(category=SF_LEVELS,
 definition=c("No eligible prior pair",">300","250 < SF <=300","200 < SF <=250","120 < SF <=200","SF <=120"),
 model_role=c("Indicator","Reference",rep("Indicator",4))),"sf_category_definition.csv")
write_shareable_csv(long[m==1,.(patients=.N,eligible=sum(is.finite(sf_ratio))),by=.(site,sf_category)],"sf_baseline_coverage.csv")
long[, support_category := SUPPORT_LEVELS[as.integer(support_code)]]
long[is.na(support_category),support_category:="Unknown"]
for (category in SUPPORT_LEVELS[-1]) {
  column <- paste0("support_",category)
  long[, (column) := as.integer(support_category==category)]
}
long[,support_unknown:=as.integer(support_category=="Unknown")]
long[,support_code:=NULL]
write_shareable_csv(rbindlist(raw_screen_audit,fill=TRUE),"raw_measurement_screening_counts.csv")
write_shareable_csv(measurement_rules(),"screening_ranges.csv")
write_shareable_csv(data.table(variable=c("arterial_pH","arterial_PaCO2"),
 reason="Excluded a priori because of severe missingness; no values, missingness indicators or lags enter models"),
 "excluded_covariates.csv")

# Simplified non-respiratory SOFA: coagulation, liver, cardiovascular MAP,
# renal creatinine, and neurologic GCS. Vasopressor dose and urine-output
# criteria are not available in this first-pass construction.
long[, sofa_platelet := fcase(
  platelet < 20, 4, platelet < 50, 3, platelet < 100, 2,
  platelet < 150, 1, is.finite(platelet), 0, default = NA_real_
)]
long[, sofa_bilirubin := fcase(
  bilirubin >= 12, 4, bilirubin >= 6, 3, bilirubin >= 2, 2,
  bilirubin >= 1.2, 1, is.finite(bilirubin), 0, default = NA_real_
)]
long[, sofa_map := fcase(
  map_value < 70, 1, is.finite(map_value), 0, default = NA_real_
)]
long[, sofa_creatinine := fcase(
  creatinine >= 5, 4, creatinine >= 3.5, 3, creatinine >= 2, 2,
  creatinine >= 1.2, 1, is.finite(creatinine), 0, default = NA_real_
)]
long[, sofa_gcs := fcase(
  gcs < 6, 4, gcs < 10, 3, gcs < 13, 2, gcs < 15, 1,
  is.finite(gcs), 0, default = NA_real_
)]

sofa_parts <- c(
  "sofa_platelet", "sofa_bilirubin", "sofa_map",
  "sofa_creatinine", "sofa_gcs"
)
long[, sofa_components_observed := rowSums(is.finite(as.matrix(.SD))), .SDcols=sofa_parts]
long[, nonresp_sofa_proxy := rowSums(.SD), .SDcols = sofa_parts]

# POA-coded disease phenotype proxies; these are not timestamped diagnoses.
phenotype <- diagnosis[, .(
 covid_poa=as.integer(any(format=="ICD10CM" & code=="U071")),
 copd_exacerbation_poa=as.integer(any(format=="ICD10CM" & grepl("^J441",code))),
 asthma_exacerbation_poa=as.integer(any(format=="ICD10CM" & grepl("^J45.*[12]$",code)))
),by=hospital_block_id]
long <- merge(long,phenotype,by="hospital_block_id",all.x=TRUE,sort=FALSE)
for(v in c("covid_poa","copd_exacerbation_poa","asthma_exacerbation_poa"))long[is.na(get(v)),(v):=0L]
severity <- add_severity_confounders(long,cohort,data_dir,map_to_selected_blocks,shareable_dir,grace_hours)
long <- severity$long
raw_tv <- c(
  "temperature", "wbc", "glucose", "albumin",
  "nonresp_sofa_proxy", severity$variables
)

plausible_limits <- lapply(setNames(raw_tv,raw_tv),function(v) {
 r <- measurement_rules()[variable==v]; if(nrow(r)) c(r$lower,r$upper) else c(-Inf,Inf)
})
# Estimate transformations/imputation from untreated decision rows during grace,
# so post-discharge follow-up does not dominate those choices.
processing_rows <- long$m <= tau & long$m <= long$S & long$m <= long$adherence_end_m

covariate_qa <- rbindlist(lapply(raw_tv, function(variable) {
  limits <- plausible_limits[[variable]]
  x <- as.numeric(long[[variable]])
  x[x < limits[1L] | x > limits[2L]] <- NA_real_
  observed <- is.finite(x)
  observed_fraction <- mean(observed)
  if (any(observed & processing_rows)) {
    winsor <- c(NA_real_,NA_real_) # Chad bounds only; no additional winsorization
    fill <- median(x[observed & processing_rows], na.rm = TRUE)
  } else {
    winsor <- c(NA_real_, NA_real_)
    fill <- 0
  }
  missing_name <- paste0(variable, "_missing")
  long[, (missing_name) := as.integer(!observed)]
  x[!observed] <- fill
  if (variable %in% c("wbc", "glucose")) x <- log1p(x)
  scale_value <- sd(x[processing_rows])
  if (!is.finite(scale_value) || scale_value <= 0) scale_value <- 1
  center_value <- mean(x[processing_rows])
  model_name <- paste0(variable, "_model")
  if (variable == "nonresp_sofa_proxy") {
    long[, (model_name) := x]
  } else {
    long[, (model_name) := (x - center_value) / scale_value]
  }
  data.table(
    variable = variable,
    processing_rule = "Chad screening bounds; adjacent fallback; no winsorization",
    observed_fraction = observed_fraction,
    observed_fraction_untreated_during_grace = mean(observed[processing_rows]),
    imputation_value = fill,
    winsor_lower = winsor[1L],
    winsor_upper = winsor[2L],
    model_variable = model_name,
    usable = any(observed & processing_rows) && uniqueN(x[processing_rows]) > 1L
  )
}))
write_shareable_csv(covariate_qa, "covariate_availability_and_processing.csv")
write_shareable_csv(
  data.table(
    target = names(lab_map),
    matched_clif_categories = vapply(
      lab_map,
      function(x) paste(x, collapse = ";"),
      character(1)
    )
  ),
  "matched_lab_categories.csv"
)

baseline_covariates <- c(
  "age_z", "female", "sex_missing", "baseline_support_imv",
  "baseline_support_nippv", "initial_location_icu", "initial_location_ed",
  "admission_year_z", "admission_season_sin", "admission_season_cos",
  comorbidity_names, "covid_poa", "copd_exacerbation_poa", "asthma_exacerbation_poa"
)
baseline_covariates <- baseline_covariates[
  vapply(long[, ..baseline_covariates], function(x) uniqueN(x) > 1L, logical(1))
]
usable_tv <- covariate_qa[usable == TRUE, variable]
time_varying_covariates <- c(
  covariate_qa[usable == TRUE, model_variable],
  paste0(usable_tv, "_missing"),
  paste0("support_",SUPPORT_LEVELS[-1]), "support_unknown", SF_DUMMIES
)
time_varying_covariates <- time_varying_covariates[
  vapply(long[, ..time_varying_covariates], function(x) uniqueN(x) > 1L,
         logical(1))
]

if (!length(time_varying_covariates)) {
  stop("No requested time-varying covariates passed availability checks.")
}

# Restore the December 2 initiation specification; retain enhanced EDA/other components.
initiation_baseline_covariates <- setdiff(baseline_covariates,
 c("covid_poa","copd_exacerbation_poa","asthma_exacerbation_poa"))
initiation_raw_tv <- c("temperature","wbc","glucose","albumin","nonresp_sofa_proxy")
initiation_tv_covariates <- intersect(time_varying_covariates,c(
 covariate_qa[usable==TRUE & variable %chin% initiation_raw_tv,model_variable],
 paste0(initiation_raw_tv,"_missing"),paste0("support_",SUPPORT_LEVELS[-1]),
 "support_unknown",SF_DUMMIES))
initiation_terms <- c(".time",initiation_baseline_covariates,initiation_tv_covariates,
 paste0("lag_",initiation_tv_covariates))

# Record the exact, post-availability-check terms used to estimate the
# stabilized IPCW components. This is more informative than the candidate list
# because constant baseline variables and poorly observed longitudinal
# variables have already been removed.
ipcw_terms <- list(
  initiation_denominator = initiation_terms,
  initiation_numerator = ".time",
  censoring_denominator = c(".time", baseline_covariates, ".trt"),
  censoring_numerator = ".time"
)
ipcw_model_specification <- rbindlist(lapply(
  names(ipcw_terms),
  function(component) {
    data.table(
      model_component = component,
      term = ipcw_terms[[component]],
      term_type = fcase(
        ipcw_terms[[component]] == ".time", "interval time",
        ipcw_terms[[component]] == ".trt", "current treatment",
        ipcw_terms[[component]] %chin% baseline_covariates, "baseline",
        grepl("^lag_", ipcw_terms[[component]]), "lagged time-varying",
        default = "current time-varying"
      ),
      note = if (grepl("^censoring", component)) {
        paste(
          "Administrative censoring occurs only when the 28-day horizon",
          "extends beyond the prespecified data cutoff."
        )
      } else {
        paste(
          "The analysis uses the centrally aggregated interval-specific",
          "initiation numerator broadcast to all sites; denominator models",
          "are hospital-specific for both federated and pooled",
          "site-stratified CCW."
        )
      }
    )
  }
))
write_shareable_csv(ipcw_model_specification, "ipcw_model_specification.csv")

long[, init_m := as.integer(S == m & S <= M)]
long[, event_m := as.integer(delta == 1L & T_event == m)]
long[, censor_m := as.integer(
  T_censor <= M & T_censor == m & (delta == 0L | T_event > T_censor)
)]

required_analysis <- c(baseline_covariates, time_varying_covariates)
if (anyNA(long[, ..required_analysis]) ||
    any(!is.finite(as.matrix(long[, ..required_analysis])))) {
  stop("Non-finite values remain in analysis covariates.")
}
stopifnot(
  all(long$event_m + long$censor_m <= 1L),
  all(long[, .N, by = hospital_block_id]$N <= M),
  uniqueN(cohort$patient_id) == uniqueN(patient_sites$patient_id)
)

# ---- Save prepared data and diagnostics -------------------------------------

design <- list(
  source = "Hopkins multisite EHR data in CLIF 2.1 format",
  analysis_version = "Analysis_2026_12_18_hydrocortisone",
  covid_policy = fread(file.path(cohort_dir,"adult_pneumonia_cohort_design.csv"))[parameter=="covid_policy",value],
  confounder_specification = "initiation_dec12_2_other_components_enhanced",
  initiation_confounder_specification = "Analysis_2026_12_2",
  initiation_terms = initiation_terms,
  sf_definition = SF_DEFINITION,
  measurement_processing = "Chad bounds; nearest same-block fallback; no winsorization",
  analysis_unit = "one eligible hospitalization block per patient",
  time_zero = "respiratory-failure start",
  treatment = paste("first qualifying given administration:",target_drug),
  target_drug = target_drug,
  steroid_washout = "None; December 2 cohort construction",
  strategy_1 = "initiate qualifying target drug within grace unless discharged alive untreated by the deadline",
  discharge_rule = "untreated_alive_discharge_by_grace_compatible_both_v1",
  strategy_0 = "do not initiate qualifying target drug within the grace period; later initiation allowed",
  outcome = PRIMARY_OUTCOME,
  alive_discharge = "Other alive discharge is event-free, not censoring; subsequent post-discharge death excluded",
  step_hours = step_hours,
  support_subgroup = support_subset,
  grace_hours = grace_hours,
  tau_intervals = tau,
  horizon_days = horizon_days,
  horizon_intervals = M,
  data_cutoff = format(data_cutoff_dttm, "%Y-%m-%d"),
  observed_hospitals = sort(unique(cohort$site)),
  maximum_sampled_patients = max_patients,
  sample_seed = sample_seed,
  full_cohort_patients = full_patients,
  full_cohort_hospital_blocks = full_blocks,
  full_component_hospitalizations = full_component_hospitalizations,
  sampled_patients = uniqueN(cohort$patient_id),
  sampled_hospital_blocks = uniqueN(cohort$hospital_block_id),
  sampled_component_hospitalizations = uniqueN(crosswalk$hospitalization_id),
  baseline_covariates = baseline_covariates,
  time_varying_covariates = time_varying_covariates,
  omitted_requested_features = c(
    "Arterial pH and PaCO2 excluded a priori for severe missingness",
    "full non-respiratory SOFA: vasopressor dose and urine-output components omitted"
  )
)

  if(write_eda_outputs) write_covariate_eda(long, cohort, shareable_dir, tau, step_hours)
  write_parquet(as.data.frame(cohort), file.path(sensitive_dir, "pneumonia_ccw_cohort.parquet"))
  write_parquet(as.data.frame(long), file.path(sensitive_dir, "pneumonia_ccw_long.parquet"))
  write_parquet(as.data.frame(crosswalk), file.path(sensitive_dir, "sampled_hospital_block_crosswalk.parquet"))
  saveRDS(design, file.path(sensitive_dir, "analysis_design.rds"))
  list(design=design, long=as.data.frame(long), cohort=cohort,
       baseline_covariates=baseline_covariates, time_varying_covariates=time_varying_covariates,
       initiation_terms=initiation_terms,
       tau=tau, M=M, step_hours=step_hours, horizon_days=horizon_days,
       cohort_outcome_summary=cohort_outcome_summary)
}
