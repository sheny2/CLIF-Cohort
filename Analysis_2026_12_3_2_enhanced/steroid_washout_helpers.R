# Any recorded systemic steroid, irrespective of drug-specific treatment dose.
# Lookback is [-48 hours, 0); a dose exactly at time zero is not prior exposure.
flag_prior_systemic_steroids <- function(blocks, administrations, hospitalizations) {
  blocks <- data.table::copy(data.table::as.data.table(blocks))
  med <- data.table::copy(data.table::as.data.table(administrations))
  ids <- unique(data.table::as.data.table(hospitalizations)[,
    .(hospitalization_id = as.character(hospitalization_id), patient_id = as.character(patient_id))])
  if (anyDuplicated(ids$hospitalization_id)) stop("Ambiguous hospitalization-to-patient mapping")
  normalize <- function(x) tolower(trimws(as.character(x)))
  med <- med[normalize(med_group) == "steroid" &
    normalize(med_route_category) %in% c("enteral", "iv") &
    normalize(mar_action_category) == "given" & !is.na(admin_dttm)]
  med[, hospitalization_id := as.character(hospitalization_id)]
  med <- merge(med, ids, by = "hospitalization_id", all = FALSE)
  med[, dose_seconds := as.numeric(as.POSIXct(admin_dttm, tz = "UTC"))]
  windows <- blocks[, .(hospital_block_id, patient_id = as.character(patient_id),
    lower = as.numeric(respiratory_failure_start) - 48 * 3600,
    upper = as.numeric(respiratory_failure_start))]
  hits <- med[windows, on = .(patient_id, dose_seconds >= lower, dose_seconds < upper),
    nomatch = 0L, allow.cartesian = TRUE, .(hospital_block_id = i.hospital_block_id)]
  blocks[, prior_systemic_steroid_48h := as.integer(hospital_block_id %in% hits$hospital_block_id)]
  blocks
}
