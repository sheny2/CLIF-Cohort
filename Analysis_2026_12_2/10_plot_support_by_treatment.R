#!/usr/bin/env Rscript
# Descriptive, unweighted trajectories in observed treatment groups; no cloning.
# Usage: Rscript 10_plot_support_by_treatment.R /path/to/completed/run [OUTPUT_DIR]
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

plot_support_by_treatment <- function(cohort, long, design, out) {
  cohort <- copy(as.data.table(cohort))
  long <- as.data.table(long)
  required <- c("hospital_block_id", "site", "index_dttm", "discharge_dttm",
                "event_hours", "event_type", "delta", "censor_hours",
                "ordinary_alive_discharge", "S")
  stopifnot(all(required %in% names(cohort)),
            all(c("hospital_block_id", "m", "support_category") %in% names(long)),
            !anyDuplicated(cohort$hospital_block_id),
            !anyDuplicated(long[, .(hospital_block_id, m)]),
            !anyNA(cohort$S), !anyNA(cohort$site))
  step <- design$step_hours
  horizon <- design$horizon_intervals
  grace <- design$grace_hours
  stopifnot(length(step) == 1L, step > 0, length(horizon) == 1L,
            horizon > 0, length(grace) == 1L, grace > 0)
  groups <- c("Early treated", "Comparison")
  cohort[, treatment_group := fifelse(S <= design$tau_intervals, groups[1], groups[2])]
  # Same state precedence and six-hour time grid as analysis_eda_helpers.R.
  g <- cohort[, .(m = seq_len(horizon)), by = c(required, "treatment_group")]
  g[, hours := (m - 1L) * step]
  g <- merge(g, long[, .(hospital_block_id, m, support_category)],
             by = c("hospital_block_id", "m"), all.x = TRUE, sort = FALSE)
  g[, state := fcase(
    delta == 1L & is.finite(event_hours) & event_hours <= hours &
      event_type == "in_hospital_death", "In-hospital death",
    delta == 1L & is.finite(event_hours) & event_hours <= hours &
      event_type == "hospice_discharge", "Hospice discharge",
    ordinary_alive_discharge & as.numeric(index_dttm) + hours * 3600 >=
      as.numeric(discharge_dttm), "Discharged alive",
    is.finite(censor_hours) & censor_hours <= hours, "Administratively censored",
    !is.na(support_category), as.character(support_category), default = "Unknown")]
  colors <- c(room_air = "#66C2A5", conventional_oxygen = "#3288BD", hfno = "#FEE08B",
    nippv_cpap = "#FDAE61", imv = "#D53E4F", Unknown = "#999999",
    `Discharged alive` = "#ABD9E9", `In-hospital death` = "#333333",
    `Hospice discharge` = "#AA4499", `Administratively censored` = "#DDDDDD")
  labels <- c("Room air", "Conventional oxygen", "HFNO", "NIPPV/CPAP", "IMV",
              "Unknown", "Discharged alive", "In-hospital death", "Hospice discharge",
              "Administratively censored")
  stopifnot(all(g$state %in% names(colors)))
  counts <- g[, .(patients = .N), by = .(site, treatment_group, hours, state)]
  pooled <- g[, .(patients = .N), by = .(treatment_group, hours, state)]
  pooled[, site := "All sites"]
  counts <- rbindlist(list(pooled, counts), use.names = TRUE)
  denominators <- rbindlist(list(
    cohort[, .(denominator = .N), by = treatment_group][, site := "All sites"],
    cohort[, .(denominator = .N), by = .(site, treatment_group)]), use.names = TRUE)
  complete <- denominators[, CJ(hours = (seq_len(horizon) - 1L) * step,
                                state = names(colors)), by = .(site, treatment_group, denominator)]
  complete <- merge(complete, counts,
                    by = c("site", "treatment_group", "hours", "state"), all.x = TRUE)
  complete[is.na(patients), patients := 0L]
  complete[, proportion := patients / denominator]
  stopifnot(all(abs(complete[, sum(proportion),
                            by = .(site, treatment_group, hours)]$V1 - 1) < 1e-10))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  fwrite(complete, file.path(out, "respiratory_support_by_treatment.csv"))
  fwrite(denominators, file.path(out, "treatment_group_denominators.csv"))
  complete[, state := factor(state, levels = names(colors))]
  complete[, treatment_group := factor(treatment_group, levels = groups)]
  complete[, site := factor(site, levels = c("All sites", sort(unique(cohort$site))))]
  for (window in c(96, horizon * step)) {
    for (scope in c("overall", "by_site")) {
      d <- complete[hours < window]
      if (scope == "overall") d <- d[site == "All sites"]
      d[, panel := paste0(as.character(treatment_group), " (n = ",
                          format(denominator, big.mark = ",", trim = TRUE), ")")]
      if (scope == "overall") d[, panel := factor(panel, levels = unique(panel[order(treatment_group)]))]
      p <- ggplot(d, aes(hours / 24, proportion, fill = state)) +
        geom_area(position = "stack") +
        scale_fill_manual(values = colors, breaks = names(colors), labels = labels, drop = FALSE) +
        geom_vline(xintercept = unique(c(grace, 96)) / 24, linetype = 3) +
        scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
        coord_cartesian(xlim = c(0, window / 24), ylim = c(0, 1), expand = FALSE) +
        guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
        labs(title = "Respiratory support over time by observed treatment group",
          subtitle = paste0("Unweighted; one state per original patient; fixed denominator within each group\n",
            "Early treated: initiation within ", grace, " h; comparison: no initiation within ",
            grace, " h, with later initiation allowed"),
          x = "Days since time zero", y = "Patient proportion", fill = "Support / observation state") +
        theme_minimal(base_size = 11) + theme(legend.position = "bottom")
      if (scope == "overall") {
        p <- p + facet_wrap(~panel, ncol = 2)
      } else {
        p <- p + facet_grid(site ~ treatment_group)
      }
      stem <- paste0("respiratory_support_by_treatment_", scope, "_", window, "h")
      height <- if (scope == "overall") 6 else 16
      ggsave(file.path(out, paste0(stem, ".png")), p, width = 14, height = height, dpi = 180)
      ggsave(file.path(out, paste0(stem, ".pdf")), p, width = 14, height = height)
    }
  }
  invisible(complete)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  if (!length(a)) stop("Usage: Rscript 10_plot_support_by_treatment.R RUN_ROOT [OUTPUT_DIR]")
  run <- normalizePath(a[1], mustWork = TRUE)
  input <- file.path(run, "sensitive", "analysis")
  files <- file.path(input, c("pneumonia_ccw_cohort.parquet", "pneumonia_ccw_long.parquet", "analysis_design.rds"))
  if (!all(file.exists(files))) stop("Missing saved patient-level analysis inputs: ",
    paste(files[!file.exists(files)], collapse = ", "))
  out <- if (length(a) >= 2L) a[2] else file.path(run, "aggregate", "support_by_treatment")
  plot_support_by_treatment(arrow::read_parquet(files[1]),
    arrow::read_parquet(files[2], col_select = c("hospital_block_id", "m", "support_category")),
    readRDS(files[3]), out)
  message("Saved descriptive plots and aggregate tables to: ", out)
}
