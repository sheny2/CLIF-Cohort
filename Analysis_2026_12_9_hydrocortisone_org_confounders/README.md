# Hydrocortisone analysis with original December 2 confounders

Standalone version of `Analysis_2026_12_9_hydrocortisone`. It uses the original
`Analysis_2026_12_2` confounder specification throughout 05, 07 and 08. There is
no NCO folder, historical NCO analysis or calibration step in this version.
The full-confounder version remains available separately.

## Run on the server

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_9_hydrocortisone_org_confounders
bash RUN_PIPELINE_COMMANDS.txt
```

Default data: `/projects/emulate_icu/rclif_2_1`. Defaults remain 24-hour grace,
six-hour intervals, 28-day follow-up, 2026-10-31 administrative cutoff, COVID
included, no prior-steroid washout and 1st/99th-percentile weight clipping.
Override `CLIF_DATA_DIR`, `TREATMENT_GRACE_HOURS`, `CLIF_DATA_CUTOFF_DATE` or
`COVID_POLICY` as needed. A fresh `results/run_*` is created for every execution;
an explicitly supplied `RUN_ROOT` must not already exist. To run primary and
COVID-excluded sensitivity cohorts, use `bash RUN_SENSITIVITIES.sh`.

## Original confounders

Baseline candidates match December 2:

- Age, female sex and missing-sex indicator.
- Baseline IMV/NIPPV, initial ICU/ED location, admission year and season.
- Chronic lung disease, uncontrolled diabetes, immunosuppression, metastatic solid
  tumor, hematologic malignancy, heart failure and chronic kidney disease proxies.

Time-varying candidates match December 2:

- Temperature, WBC, glucose, albumin and nonrespiratory SOFA proxy.
- Associated missingness indicators, categorical respiratory support and categorical S/F.
- Current and previous-interval terms in the initiation model; interval time.

Constants/unusable measurements are removed using the original availability rules.
Natural-censoring models retain December 2's interval-time, baseline and treatment
specification. The common initiation numerator is interval-specific across the
network; step 08 independently fits each site's models and numerator for meta-analysis.

COVID, COPD/asthma exacerbation proxies and the added enhanced-severity predictors
are not adjustment terms in this version. COVID remains a cohort-policy variable
and can appear descriptively in Table 1. Exact model terms and processing audits
are exported. Metadata records `confounder_specification = Analysis_2026_12_2`;
08 and the paper exporter reject other specifications or analysis versions.

## Treatment, cohort and endpoint

Treatment is **>=50 mg IV hydrocortisone per recorded given administration** during
the grace period, with recognized mass-unit conversion. The control strategy permits
later initiation. Prior steroids and other steroid drugs are allowed; there is no
cumulative daily-dose, sustained-course or taper requirement.

Cohort construction is unchanged from the full-confounder December 9 version:
ED-admitted adults aged 18 to <120 with qualifying POA pneumonia/etiology codes,
IMV/NIPPV or qualifying HFNO onset within seven days, original pneumonia/code-status/
shock-proxy/site exclusions, <=6-hour encounter merging and one selected eligible
block per patient (seed 2026). HFNO requires S/F <315, FiO2 >0.50 and SpO2 <=97%.
ICU admission and future support duration are not required.

Time zero is qualifying respiratory-failure onset. Untreated ordinary alive discharge
by the grace deadline remains compatible with both clones. Endpoint: in-hospital
death or hospice discharge by day 28 within the selected hospitalization block.
Ordinary alive discharge resolves the endpoint as a non-event; post-discharge deaths
and separate readmissions are excluded. RMST is restricted time free of this endpoint.

## Steps and outputs

01 constructs the cohort; 02 profiles steroid sources; 03 extracts administrations;
04 defines hydrocortisone treatment; 05 generates cohort EDA; 06 is the method
library sourced by 07 and 08; 07 runs the five methods and diagnostics; 08 adds
independent site CCW and REML/Hartung–Knapp meta-analysis. Finally,
`09_prepare_paper_outputs.R` prepares the manuscript bundle.

Shareable outputs under each run's `aggregate/`:

| Directory | Contents |
|---|---|
| eda | Cohort summaries, timing, support trajectories and missingness |
| analysis | Five methods, pooled/federated agreement, model terms, overlap, balance, weights and ESS |
| local_ccw_meta | Site-specific/meta-analysis estimates and six-method comparisons |
| paper | Baseline/effect tables in CSV and LaTeX, cohort/results text, attrition, site summaries, plots and manifest |

Identifiers, patient-level data and fitted weights remain in `sensitive/`.
Each plot is exported as PNG and vector PDF, without subtitles, plot footnotes
or panel tags; explanations are in `figure_notes.csv`. The main method forest
omits landmark; the supplemental forest and tables retain all methods.

Table 1 uses observed initiation groups. Continuous summaries are median [Q1,Q3];
binary summaries are n (% nonmissing); missing counts are in the long table.
Inspect future-fill audits: inherited adjacent measurement filling can use future
measurements. Working intervals fix nuisance models, common numerator and clipping
cutoffs. Review convergence, overlap, balance and ESS before interpreting effects.
Meta-analysis targets an average site effect and landmark a survivor population;
neither must equal participant-pooled FED-CCW.

## Validation

```bash
Rscript tests/test_pipeline.R
```

The synthetic integration test covers 01–08, 24/96-hour configurations, treatment
rules, original-confounder model terms in 07 and 08, paper outputs and clean plot
labels. `VALIDATION.txt` records completed checks. Synthetic outputs are not clinical
findings. The actual CLIF run must be performed on the server.
