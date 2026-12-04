# Drug-specific glucocorticoid analyses with December 2 adjustment

Based on Analysis_2026_12_2 steps 01--08. The cohort-construction script is
identical to December 2: no pre-time-zero steroid washout. One eligible hospital
block is selected per patient using the original seed and original eligibility,
pneumonia, respiratory failure, code-status and shock rules. Confounder
construction is restored exactly to the December 2 specification.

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

## Confounders: restored December 2 specification

Baseline terms: age; female/missing sex; baseline IMV/NIPPV; initial ICU/ED
location; admission year; seasonal sine/cosine; chronic lung disease,
uncontrolled diabetes, immunosuppression, metastatic solid tumor, hematologic
malignancy, heart failure and chronic kidney disease.

Current time-varying terms: temperature, WBC, glucose, albumin, nonrespiratory
SOFA proxy, their missingness indicators, respiratory-support category and
categorical S/F. Each time-varying term also has a one-six-hour-interval lag.
The nonrespiratory SOFA proxy still includes platelets, bilirubin, MAP,
creatinine and GCS. Original transformations, adjacent filling (including
future fills), scaling, model forms and 1st/99th percentile truncation remain.
Original constant/unavailable-term exclusions still apply within subgroups.
The full overall specification generally has 59 nominal coefficients;
subgroup/site rank and available terms can differ.

All enhanced-only severity features, their missingness/lag terms, POA COVID,
COPD-exacerbation and asthma-exacerbation indicators have been removed. The
original chronic-lung-disease adjustment remains. Standalone extra vital signs,
gases, lactate, BUN, pressor terms, FiO2/PEEP/flow, illness timing and change
features are no longer collected for the weighting model.

Run a fresh pipeline to produce the simpler-model results. Existing enhanced
results do not change when scripts are replaced. Prepared designs now record
`confounder_specification = Analysis_2026_12_2`; 08 and subgroup runners reject
older enhanced prepared runs. Regenerate 05/07 before 08 when reusing unchanged
01--04 inputs. Do not mix old enhanced results with new combined summaries.
Fewer covariates may improve stability but do not guarantee overlap or validity;
review convergence, weights, ESS, balance and sensitivity to truncation.
