# Drug-specific glucocorticoid analyses with enhanced adjustment

Based on Analysis_2026_12_2 steps 01--08. The cohort-construction script is
identical to December 2: no pre-time-zero steroid washout. One eligible hospital
block is selected per patient using the original seed and original eligibility,
pneumonia, respiratory failure, code-status and shock rules. Confounder
construction is retained from the enhanced version.

Run on the server:

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_3_drug_subgroup
bash RUN_PIPELINE_COMMANDS.txt
```

Defaults: source `/projects/emulate_icu/rclif_2_1`, data cutoff 2026-10-31,
24-hour grace, six-hour intervals, 28-day follow-up. `CLIF_DATA_DIR`,
`TREATMENT_GRACE_HOURS`, and `CLIF_DATA_CUTOFF_DATE` may be overridden in the
shell. Required packages: arrow, data.table, dplyr, ggplot2, survival, metafor.

## Five separate treatment definitions

All thresholds are per administration; MAR action must be `given`.

| TARGET_STEROID | Minimum dose | Route |
|---|---:|---|
| dexamethasone | 6 mg | enteral or IV |
| hydrocortisone | 50 mg | IV |
| prednisone | 40 mg | enteral |
| methylprednisolone | 32 mg | enteral or IV |
| prednisolone | 40 mg | enteral or IV |

Each analysis uses the same original cohort. Early treatment means qualifying
initiation of its target drug within grace. Comparison means no qualifying
initiation of that target drug during grace; later target-drug initiation is
allowed. Other steroid drugs are allowed in BOTH groups and do not trigger
censoring. Prior steroid use is allowed. A patient can be an early initiator in
multiple drug analyses. These are overlapping strategy comparisons, not mutually
exclusive drug groups, head-to-head effects, or comparisons with no steroid use.
No adjustment for multiple comparisons is applied to the confidence intervals.

Steps 01--03 execute once. For each drug the runner sets TARGET_STEROID and runs
04 (drug-specific qualifying administrations), 05 (EDA and group trajectories),
07 (all five estimators), and 08 (site-local CCW/meta-analysis). Step 06 is sourced.
04 supports TARGET_STEROID=all for compatibility with testing, but the main
runner always sets one of the five drug names. Treatment metadata are checked
against the target drug to prevent mixing saved outputs. All methods refit their
models for each drug.

## Outputs and sparse groups

Each fresh `results/run_*/` contains shared inputs under `sensitive/` and separate
`drug_subgroups/<drug>/aggregate/`, `sensitive/`, and `logs/` folders. Patient-level
outputs remain on the server. Each drug produces the original five-method and
six-method results, balance/weight diagnostics, forests and descriptive support
plots. The combined results under `aggregate/drug_subgroups/` are:

- `drug_analysis_status.csv`: complete, failed, or explicitly skipped.
- `drug_five_method_results.csv`: all available drug/method estimates.
- `drug_six_method_results.csv`: site-meta results alongside five methods.

If fewer than five patients are assigned to either observed treatment group in
04, model fitting for that drug is skipped and the reason/counts are recorded.
This is only a minimum support check, not evidence of adequate overlap. Failed
drugs do not prevent attempts at the remaining drugs; the overall runner returns
nonzero if any drug fails. Completion markers and status distinguish partial
results. Drug-specific files retain the common legacy steroid filenames.

To rerun one drug using existing shared 01--03 inputs:

```bash
bash RUN_ONE_DRUG.sh /path/to/run hydrocortisone
```

This overwrites that drug's existing outputs; use a fresh overall run for a
fully preserved previous analysis. Use the parent's original data version,
grace and cutoff settings. RUN_SUPPORT_SUBGROUPS.sh is optional for a completed
individual drug run; it inherits that run's target drug.

## Enhanced covariates and limitations

Retains the original baseline/current/lagged confounders and enhanced candidates:
POA COVID/COPD/asthma phenotype indicators; heart rate, respiratory rate, blood
pressure, lactate, BUN, arterial pH/PaCO2/PaO2, creatinine, FiO2, PEEP, HFNO flow,
device-observed respiratory rate, catecholamine activity/maximum recognized
mcg/kg/min dose, vasopressin, time from admission to time zero, and six-hour
FiO2/creatinine changes. New physiological measurements are strictly prior to
each decision; original covariates retain inherited adjacent filling, including
future fills. POA diagnosis codes can be recorded retrospectively. PEEP/HFNO flow
are device-restricted at measurement but can carry forward up to six hours.
Arterial gases are separate measurements, not a manufactured P/F ratio. Lab
result times are preferred; collection times are the fallback. Pressor doses
with unsupported units remain missing, not zero; latest stop/zero overrides
previous activity. The maximum catecholamine dose is not a drug-equivalent sum.

Each new numeric feature requires >=10% observed untreated decision rows and
variation in observed values. Selected terms receive median imputation,
missingness indicators, and current/lagged model terms using inherited rules.
Per-drug `additional_severity_covariate_coverage.csv`,
`additional_severity_covariate_selection.csv`, and `ipcw_model_specification.csv`
record coverage, omissions and exact terms. This is the full enhanced candidate
set, not a guarantee every variable exists in each site's data. Missing optional
fields are audited; no new frailty, home-oxygen, imaging, urine-output/RRT or
symptom-duration features are fabricated.

The expanded unpenalized site-specific logistic models can be unstable with rare
drugs. Check convergence, positivity, truncation sensitivity, ESS and balance.
A converged fit and a completion marker are not validity checks. Landmark uses
near-landmark covariates, which may be post-treatment, and requires particular
caution. Confidence intervals treat fitted nuisance models and cutoffs as fixed.
