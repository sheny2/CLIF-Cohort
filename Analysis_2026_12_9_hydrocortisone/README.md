# December 9 hydrocortisone target-trial emulation

Standalone copy of the current hydrocortisone 01–08 pipeline, with paper outputs
and prior-year systemic corticosteroid admission as a historical negative control. Older analysis
folders are unchanged. No real results are bundled with this code.

## Run on the Hopkins server

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_9_hydrocortisone
bash RUN_PIPELINE_COMMANDS.txt
```

Each execution creates a fresh `results/run_*` folder. Source files are read only.
Packages: arrow, data.table, dplyr, ggplot2, survival, metafor.
Default source: `/projects/emulate_icu/rclif_2_1`, including historical
`clif_hospitalization.parquet` and historical `clif_medication_admin_intermittent.parquet`.
Expanded hospitalization records alone cannot establish prior systemic corticosteroid history.
Defaults inherited from the previous analysis: **24-hour grace, six-hour intervals,
28-day horizon, administrative cutoff 2026-10-31, COVID included, no steroid washout,
full enhanced candidate confounders, and 1st/99th-percentile weight clipping**.

Override `CLIF_DATA_DIR`, `CLIF_DATA_CUTOFF_DATE`, `TREATMENT_GRACE_HOURS`, or
`COVID_POLICY` explicitly if needed. The analysis cutoff is not the file modification
date. `bash RUN_SENSITIVITIES.sh` runs both COVID policies. A user-specified
`RUN_ROOT` must not already exist; otherwise a new timestamped directory is used.

## Cohort, treatment and outcome

- ED-admitted adults aged 18 to <120 years with qualifying POA pneumonia/etiology
  codes and qualifying respiratory-failure onset within seven days. IMV/NIPPV
  qualify; HFNO requires S/F <315, FiO2 >0.50 and SpO2 <=97%. CPAP alone does not qualify.
- Original POA influenza/aspiration/VAP, code-status, shock-proxy and unmapped-site
  exclusions remain. ICU admission and future support duration are not required.
- Merge encounters with <=6-hour gaps; randomly select one eligible block per
  patient using seed 2026.
- **Treatment: >=50 mg IV hydrocortisone per administration**, steroid medication
  group, MAR action given, with recognized mass-unit conversion. No cumulative
  daily-dose, sustained-course or taper requirement.
- Compare initiation within grace against no qualifying initiation within grace.
  Later hydrocortisone, other steroids and prior steroid use are allowed.
- Time zero is qualifying respiratory-failure onset. Untreated ordinary alive
  discharge by the grace deadline remains compatible with both clones.
- Endpoint: **in-hospital death or hospice discharge by day 28**, within the selected
  block. Ordinary alive discharge is a resolved non-event, not censoring. Separate
  readmissions and post-discharge deaths are excluded. RMST means restricted time
  free of this endpoint, not overall life expectancy.

## Pipeline

| Step | Purpose |
|---|---|
| 01 | Cohort construction, site attribution and attrition |
| 02 | Systemic steroid source profiling |
| 03 | Candidate administration extraction |
| 04 | >=50 mg IV hydrocortisone treatment definition |
| 05 | Cohort EDA, support trajectories, timing and missingness |
| 06 | Five-method library, sourced by 07 and 08 |
| 07 | FED-CCW, aligned pooled CCW, landmark IPW, IPCW without cloning, unweighted observed groups; diagnostics and working intervals |
| 08 | Independent site CCW, REML/Hartung–Knapp meta-analysis and six-method comparisons |
| 09 paper | Publication tables, factual cohort/results text and plots |
| NCO/09 | Prior-year systemic corticosteroid EDA, weighted association, paired bias calibration and sensitivity |

The runner writes main paper outputs after 08, runs NCO, then refreshes paper
outputs to include NCO. If NCO fails, main outputs remain and the runner exits with
the error. `RUN_NCO=0` explicitly skips NCO. No failed calibration is presented as
successful correction.

## Paper outputs

All shareable outputs are under `results/run_*/aggregate`:

| Folder | Contents |
|---|---|
| eda | Cohort summaries, timing, respiratory support and missingness |
| analysis | Five-method estimates, exact model terms, identity check, overlap/balance/weights/ESS |
| local_ccw_meta | Site-specific and meta-analysis results, six methods |
| NCO | Coverage/linkage audits, NCO EDA and calibrated-versus-uncalibrated RR |
| paper | Publication tables, factual text, diagnostic summaries and output manifest |

Main files in `aggregate/paper`:

- `table1_baseline.csv` and `.tex`; long version includes missingness counts.
- `table2_effect_estimates.csv` and `.tex`: RD in percentage points, RR, RMST in days.
- `table3_nco_calibration.csv` when NCO completes.
- `cohort_by_site.csv`, `cohort_attrition.csv`, `pooled_federated_agreement.csv`.
- `cohort_description_and_results.txt`, `nco_results_for_manuscript.txt`.
- `output_manifest.csv`, `code_fingerprints.csv`, `sessionInfo.txt`.

Every folder keeps plots in `figures/`. **Subtitles, captions/footnotes and panel
tags are removed from every exported plot**; explanations are saved separately in
`figure_notes.csv`. Titles, axes, legends and facet labels remain. PNG plots also
have vector PDF exports. Main RD forest omits landmark for readability; the
supplemental forest and result tables include all six methods.

Identifiers, patient records, historical episodes, weights and paired influence
contributions stay under `sensitive/`. Baseline groups are observed initiation
groups, not randomized groups. Continuous summaries are median [Q1, Q3]; binary
summaries are n (% nonmissing). Prepared baseline physiology may contain inherited
adjacent future fills; inspect future-use audits before interpretation.

## Confounders and diagnostics

The full enhanced candidate set is retained: baseline disease proxies, respiratory
support/S/F categories, original physiology/labs and added severity candidates,
with current and lagged terms after availability checks. Exact model terms,
coverage and selection are exported. Additional physiology uses prior measurements;
inherited adjacent filling can use future observations. No unavailable measure is
fabricated. Inspect convergence, aliasing, overlap, balance, clipping and ESS before
using the text draft. Working intervals fix fitted nuisance models, common numerator
and clipping cutoffs. Local meta-analysis targets an average site effect, while
landmark targets a survivor population; neither must match participant-pooled CCW.

## NCO configuration

See [NCO/README.md](NCO/README.md). Historical tables must include prior encounters,
not only index hospitalizations. Defaults use the same CLIF source directory.
Optional settings:

```bash
# Only set a date independently verified for BOTH hospitalization and medication-administration capture:
export NCO_COVERAGE_START_DATE=YYYY-MM-DD
# Optional alternate full historical sources:
export NCO_HOSPITALIZATION_PATH=/path/to/clif_hospitalization.parquet
export NCO_MEDICATION_PATH=/path/to/clif_medication_admin_intermittent.parquet
```

Without a verified start, the observed source-wide date spans define a supported
subset and results explicitly flag unverified capture. No outside-system care is
assumed observed. The NCO comparison uses the same supported patients before and
after calibration, and reports the full primary-cohort estimate separately.
One NCO supports a bias-equivalence sensitivity analysis, not the manuscript's
multiple-NCO mixture. No calibrated RD/RMST is inferred from an RR correction.

## Validation

```bash
Rscript tests/test_prior_steroid_nco.R
Rscript tests/test_steroid_actions.R
Rscript tests/test_pipeline.R
```

Tests generate synthetic CLIF data in `/tmp`; these are not clinical results.
Integration covers 01–08, 24/96-hour strategies, NCO and paper exports. Actual
validation outcomes and limitations are recorded in `VALIDATION.txt`.
