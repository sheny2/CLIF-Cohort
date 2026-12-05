# Hydrocortisone TTE with full enhanced confounders

Standalone 01--08 pipeline. Cohort construction matches Analysis_2026_12_2,
with no 48-hour steroid washout. Existing subgroup folders are unchanged.

## Run on the server

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_3_hydrocortisone
bash RUN_PIPELINE_COMMANDS.txt
```

Defaults: CLIF source `/projects/emulate_icu/rclif_2_1`, cutoff 2026-10-31,
24-hour grace, six-hour intervals, 28-day follow-up. Source, cutoff and grace
can be overridden through CLIF_DATA_DIR, CLIF_DATA_CUTOFF_DATE and
TREATMENT_GRACE_HOURS. Required packages: arrow, data.table, dplyr, ggplot2,
survival, metafor. Each pipeline execution creates a fresh results/run_*.
06 is sourced as a method library. This is a single overall hydrocortisone
analysis; no drug/support subgroup runners are included.

## COVID sensitivity

The default primary run includes patients with COVID-19. To run both primary
and COVID-excluded sensitivity analyses, with separate complete result folders:

```bash
bash RUN_SENSITIVITIES.sh
```

To run only the sensitivity: `COVID_POLICY=exclude bash RUN_PIPELINE_COMMANDS.txt`.
COVID is defined as POA ICD-10-CM U07.1 in any encounter within the selected
hospital block, consistent with the enhanced COVID confounder. Non-POA COVID
codes do not trigger exclusion; no laboratory-confirmed infection is inferred.
Exclusion happens after the original seeded block selection, without resampling,
so sensitivity patients are a subset of the primary cohort. All EDA and method
models are rerun using that subset. Cohort metadata and counts record the policy.
Run names contain `covid_include` or `covid_exclude`.

## Treatment, cohort and outcomes

Treatment requires `med_group == steroid`, drug hydrocortisone, IV route,
MAR action `given`, and at least 50 mg PER ADMINISTRATION, with recognized mass-unit conversion. It does not require a cumulative daily dose, sustained
regimen or taper. Early initiation occurs within grace after respiratory-failure
time zero. The comparison allows later hydrocortisone initiation. Other steroids
and prior steroid use are allowed and do not count as target treatment/censoring.

Original December 2 cohort: ED adults with qualifying POA pneumonia/etiology
codes, qualifying IMV/NIPPV or HFNO respiratory failure within seven days,
original code-status/shock exclusions, mapped site, one selected eligible block
per patient. CPAP alone does not establish eligibility. Adjacent encounters
with <=6-hour gaps are merged. No ICU-admission or minimum future support-duration
requirement is added. Endpoint remains in-hospital death or hospice discharge
by day 28 within the selected block; ordinary alive discharge is a non-event.

## Full enhanced adjustment

Original baseline terms: age, female/missing sex, baseline IMV/NIPPV, initial
ICU/ED location, year/season, chronic lung disease, uncontrolled diabetes,
immunosuppression, metastatic solid tumor, hematologic malignancy, heart failure
and CKD. Added baseline disease proxies: POA COVID, COPD exacerbation and asthma
exacerbation. POA codes can be recorded retrospectively.

Original time-varying terms: temperature, WBC, glucose, albumin, nonrespiratory
SOFA proxy, missingness indicators, respiratory-support and S/F categories.
Additional candidates: heart/respiratory rate, SBP/MAP, lactate, BUN, arterial
pH/PaCO2/PaO2, creatinine, FiO2, PEEP, HFNO flow, device respiratory rate,
catecholamine activity/maximum recognized mcg/kg/min dose, vasopressin activity,
time from admission to T0, six-hour FiO2 and creatinine changes. Current and
previous-interval terms, plus varying missingness indicators, enter the models.

Additional physiology uses strictly prior observations; lab result timestamps
are preferred, with collection-time fallback. Original adjacent filling can
still use future measurements. PEEP/HFNO flow are device-restricted at measurement
but can carry for six hours. No P/F ratio is manufactured; unsupported pressor
dose units remain missing. Frailty, home oxygen, imaging, urine output/RRT and
symptom duration are not fabricated. New numeric candidates need >=10% observed
untreated decision rows and nonconstant observed values; missing values then use
inherited median/indicator processing. Coverage/selection audits and the exact
model specification are written in each preparation's numerical summaries.

This restores the full enhanced candidate set, not penalized regression or a
promise every feature is observed. Site-specific models can still be unstable.
Inspect convergence, overlap, weights, ESS and balance. Landmark covariates can
be post-treatment. CIs condition on fitted nuisance models/truncation cutoffs.
Design metadata `confounder_specification = enhanced_full` prevents 08 from
using the simplified subgroup-version models by accident.

## Output organization and figure ownership

```text
results/run_*/
  aggregate/
    eda/                         # descriptive CSV/TXT summaries
      figures/                   # EDA plots only
        support_by_treatment/    # observed-group support plots (PNG/PDF)
      support_by_treatment/      # underlying counts and denominators (CSV)
    analysis/                    # five-method numerical summaries/diagnostics
      figures/                   # curves, contrasts, balance, weights/ESS
    local_ccw_meta/              # site estimates and meta-analysis summaries
      figures/                   # site/meta and six-method forests
  sensitive/                     # patient-level outputs; retain on server
  logs/
```

05 owns descriptive figures, including respiratory trajectories, screened
covariate ranges and treatment/outcome timing. 07 still prepares inputs for its
models and writes numerical audits, but skips shared descriptive EDA generation;
it does not reproduce 05's figures under analysis/. The two individual timing
plots have been removed because their panels are already in the combined timing
figure. The site-by-treatment support plot excludes the All sites row, which
is already shown in the separate overall two-panel plot.

07 owns five-method outcome curves, effect comparisons, balance Love plots,
initiation/propensity distributions and ESS plots. 08 owns independently fitted
site/meta forests and six-method comparisons; its extra meta-analysis row makes
these distinct from 07's five-method comparisons. Multiple PNG/PDF formats of
the same support figure are intentional export formats, not separate analyses.
No plots are saved beside CSV summaries; all figures are under figures/.

Use a fresh run rather than moving/deleting older result files. Existing real
results are not changed by installing this folder.
