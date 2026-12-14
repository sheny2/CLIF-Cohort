# Previous hospitalization for pneumonia: historical negative control

```bash
Rscript NCO/09_prior_pneumonia_nco.R /path/to/completed/run /projects/emulate_icu/rclif_2_1
```

This replaces the prior systemic-steroid NCO. It reads a completed December 9
step 07 run and does not require step 08/local meta-analysis.

## Definition

At least one separate completed hospitalization block starting in
[index block admission -365 days, index block admission), with a present-on-admission
pneumonia code in any diagnosis position: ICD-10-CM J12–J18 or ICD-9-CM 480–486.
The historical admission does not need ICU care or respiratory support. This
pneumonia-specific definition excludes respiratory failure alone, U07.1 alone,
influenza codes J09–J11, aspiration J69 and VAP J95.851.

Merge overlapping encounters and gaps <=6 hours before counting episodes.
Exclude the entire index-connected block, ongoing admissions and future episodes.
Count each prior block once. Recency is days from its admission to index admission.
The lower lookback boundary is inclusive. Episodes starting before the window
are excluded even if discharge occurs inside the window.

A positive episode remains positive if other diagnosis rows are ambiguous.
Otherwise missing historical diagnosis records, unknown code format, or uncertain
POA for a pneumonia code make an observed negative unknown. An explicitly non-POA
pneumonia code does not count. Invalid potentially historical encounter dates are
audited and can make a negative unknown. No observed prior encounter is zero only
within the supported source window; it does not establish no outside-system care.
Diagnosis assignment may be retrospective.

## Historical sources and coverage

Defaults: `clif_hospitalization.parquet` and `clif_hospital_diagnosis.parquet` in
the CLIF data directory. Both must contain historical encounters, not just index
admissions. Optional overrides:

```bash
export NCO_HOSPITALIZATION_PATH=/path/to/historical_hospitalization.parquet
export NCO_DIAGNOSIS_PATH=/path/to/historical_diagnosis.parquet
# Only set when independently verified for BOTH hospitalization and diagnosis capture:
export NCO_COVERAGE_START_DATE=YYYY-MM-DD
```

Without a verified start, source-wide hospitalization date bounds identify the
calendar-supported subset. Diagnosis rows have no event timestamp; those bounds
do not prove complete diagnosis capture. A filtered extract can miss entire prior
admissions. Results explicitly label unverified capture and remain within-system.
Full calendar-window support and a known NCO are required for calibration.
Known positives with incomplete calendar support remain in descriptive all-recorded
summaries, but are excluded from the calibration subset.

## Analysis and outputs

Saved FED-CCW nuisance fits, numerator and clipping cutoffs are held fixed.
The primary outcome and NCO use the same history-supported patients. The NCO
association uses original clone risk sets at the grace deadline, with interval
and raw/clipped diagnostics. Conditioning on survival/adherence can induce an
association even for a historical outcome. The full-cohort primary RR is reported
separately from the supported-subset RR.

Exploratory correction: `log(RR_cal) = log(RR_primary) - lambda * log(PR_NCO)`.
Lambda=0 is uncalibrated; lambda=1 assumes equal bias on these log scales.
Sensitivity multipliers are 0, 0.5, 1, 1.5 and 2. Paired working intervals retain
primary/NCO covariance and dependence between clones of each original patient.
They condition on nuisance fits, clipping and coverage selection. This is a
bias-transport sensitivity analysis, not identified COCA or an empirical-null
mixture. No calibrated RD/RMST is inferred from a log-RR correction.
`NCO_MIN_CELL_N` defaults to 10 (minimum 2); sparse/degenerate contrasts export a
failure status, with no silent fallback or continuity correction.

```text
aggregate/nco_prior_pneumonia/
  summaries/     # prevalence, recency, weighted contrasts, calibration, populations
  diagnostics/   # coverage, linkage, diagnosis-code mapping, eligibility, configuration
  figures/       # clean PNG/PDF pairs and figure_notes.csv
  METHOD_NOTES.txt
  COMPLETE.txt   # completion does not imply an estimable calibration; check status
sensitive/nco_prior_pneumonia/
  prior_pneumonia_cohort.parquet
  prior_pneumonia_admissions.parquet
  historical_blocks.parquet
  paired_calibration.rds
```

Rerunning replaces only this pneumonia NCO's summaries/diagnostics/figures.
Older steroid-NCO outputs are not reused. Existing old result folders are not
migrated or deleted; use a fresh run for an entirely clean output tree.
