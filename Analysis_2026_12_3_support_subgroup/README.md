# Respiratory-support subgroup analysis with December 2 adjustment

A standalone pipeline based on Analysis_2026_12_2 steps 01--08. The cohort
construction script is identical to December 2, with no steroid washout.
The original December 2 confounder specification is used.

## Run on the server

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_3_support_subgroup
bash RUN_PIPELINE_COMMANDS.txt
```

Defaults: source `/projects/emulate_icu/rclif_2_1`, cutoff 2026-10-31, six-hour
intervals, 24-hour grace, 28-day follow-up. The source, cutoff and grace may be
overridden with CLIF_DATA_DIR, CLIF_DATA_CUTOFF_DATE and TREATMENT_GRACE_HOURS.
Required packages: arrow, data.table, dplyr, ggplot2, survival, metafor.

## Cohort and treatment

Original ED adult POA-pneumonia cohort; qualifying respiratory failure starts
within seven days of block admission. All original exclusions, hospital-block
merging and one-eligible-block-per-patient selection are retained. Prior steroid
exposure is allowed. The original patient cohort is selected once, then split
by the qualifying respiratory device AT TIME ZERO:

- IMV: `respiratory_support_category == imv`.
- NIPPV: `respiratory_support_category == nippv`.
- HFNO: `respiratory_support_category == high_flow_nc`.

These three mutually exclusive baseline groups partition the selected cohort.
Patients stay in their assigned baseline subgroup if support later changes.
Current and lagged support remain time-varying covariates where informative.
CPAP alone does not establish cohort eligibility.

Treatment is initiation of ANY qualifying administration among these five drugs:

| Drug | Minimum dose per administration | Route |
|---|---:|---|
| Dexamethasone | 6 mg | enteral or IV |
| Hydrocortisone | 50 mg | IV |
| Prednisone | 40 mg | enteral |
| Methylprednisolone | 32 mg | enteral or IV |
| Prednisolone | 40 mg | enteral or IV |

MAR action must be `given`. Early initiation is within grace; comparison is no
qualifying initiation of any of the five during grace, with later initiation
allowed. This is the combined December 2 treatment definition, not five
separate drug analyses. TARGET_STEROID is forced to `all` by the main runner and
checked in preparation and saved treatment metadata.

Endpoint: in-hospital death or hospice discharge by day 28 in the selected block.
Ordinary alive discharge is a resolved non-event. Early untreated alive discharge
remains compatible with both CCW clones. No future duration of support is required.

## Sequence and outputs

The main runner executes 01--05, 07 and 08 for the overall cohort, then calls
RUN_SUPPORT_SUBGROUPS.sh. That script reuses the same 01--04 outputs and runs
07 and 08 independently within IMV, NIPPV and HFNO. Models are refitted within
each subgroup/site. Step 06 is a sourced library. Overall EDA includes the
integrated descriptive plots by observed treatment group; each subgroup also
gets the 07 preparation/EDA, balance and weight diagnostics.

Results use a fresh `results/run_*/` folder. Overall aggregate results live in
`aggregate/analysis/` and `aggregate/local_ccw_meta/`. A fresh
`support_subgroups_<timestamp>/` inside that run contains:

- `imv/`, `nippv/`, `high_flow_nc/`: each subgroup's aggregate, sensitive and logs.
- `subgroup_five_method_results.csv`: combined five-estimator results.
- `subgroup_six_method_results.csv`: combined results including site-local meta.
- `subgroup_diagnostic_summary.csv`: post-grace CCW ESS and nonconvergence counts.
- `subgroup_ccw_rd_forest.png`: baseline-support CCW RD comparison.

All patient identifiers remain under sensitive/. By default subgroup 08 runs;
set RUN_LOCAL_META=0 only when invoking the subgroup runner separately to omit it.
To repeat subgroups from a completed overall run FROM THIS FOLDER:

```bash
bash RUN_SUPPORT_SUBGROUPS.sh /path/to/completed/run /projects/emulate_icu/rclif_2_1
```

The runner inherits the parent's grace/cutoff and rejects another analysis
version, a drug-specific run, or a parent already restricted to one support type.
A failed subgroup stops the runner; combined tables are written after all three
finish. Inspect logs before interpreting partial results.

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
