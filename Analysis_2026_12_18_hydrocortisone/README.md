# December 18 hydrocortisone analysis

Forked from December 9. The initiation denominator now uses the December 2
confounder specification, after the same availability/constant-variable checks.
The main five-method analysis, landmark propensity fit, and NCO point/bootstrap
initiation fits share those terms. Enhanced measurements remain available for
EDA and other existing model components (including the censoring denominator).
Hydrocortisone >=50mg IV, cohort eligibility, COVID include/exclude sensitivity,
outcomes, clipping, and historical NCO definitions are inherited from December 9.

Run the complete clinical pipeline on the server:

```bash
bash RUN_MAIN_AND_NCO.sh
```

Defaults to CLIF_DATA_DIR=/projects/emulate_icu/rclif_2_1 and a fresh results/run_*
folder. Override CLIF_DATA_DIR as needed. NCO_BOOTSTRAP_REPS defaults to 499;
zero tests and TOST margins 10%, 5%, 20% are retained. Compare the initiation
component in aggregate/analysis/ipcw_model_specification.csv with
aggregate/nco_panel/diagnostics/initiation_model_terms.csv; they must match.
Clinical data are not mounted on the development computer. Synthetic tests
validate the pipeline but do not constitute a clinical rerun.

The inherited reference documentation follows; its descriptions of full enhanced
measurement collection apply to EDA/other components, not the simplified initiation fit.

# December 18 hydrocortisone target-trial emulation

Hydrocortisone 01–07 pipeline, with paper outputs and a historical negative-control candidate panel. Local CCW meta-analysis is
no longer run or included in the paper tables. Older analysis
folders are unchanged. No real results are bundled with this code.

## Run on the Hopkins server

```bash
cd /projects/emulate_icu/CLIF-Cohort/Analysis_2026_12_18_hydrocortisone
bash RUN_PIPELINE_COMMANDS.txt
```

Each execution creates a fresh `results/run_*` folder. Source files are read only.
Packages: arrow, data.table, dplyr, ggplot2, survival.
Default source: `/projects/emulate_icu/rclif_2_1`, including historical
`clif_hospitalization.parquet` and historical `clif_hospital_diagnosis.parquet`.
ED-origin history uses admission type; traumatic fracture history additionally
requires diagnosis codes/POA; prior respiratory support uses raw respiratory records.
Defaults inherited from the previous analysis: **24-hour grace, six-hour intervals,
28-day horizon, administrative cutoff 2026-10-31, COVID included, no steroid washout,
December 2 initiation confounders, enhanced EDA/other model inputs, and 1st/99th-percentile weight clipping**.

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
| 06 | Five-method library, sourced by 07 |
| 07 | FED-CCW, aligned pooled CCW, landmark IPW, IPCW without cloning, unweighted observed groups; diagnostics and working intervals |
| 08 | Retained legacy script; not invoked by this pipeline |
| 09 paper | Publication tables, factual cohort/results text and plots |
| NCO/09 | Historical NCO EDA, baseline-standardized initiation-model diagnostics, zero tests and equivalence tests |

The runner completes 07, runs the historical NCO panel, then assembles paper outputs
once. If the NCO fails, paper outputs for the primary analysis are still assembled,
and the runner exits with the NCO error. `RUN_NCO=0` skips NCO. Failed diagnostic fits retain explicit unavailable/inconclusive status. The retained 08 script and
its helpers are legacy code only; the current run has no local meta-analysis.

## Paper outputs

All shareable outputs are under `results/run_*/aggregate`:

| Folder | Contents |
|---|---|
| eda | Cohort summaries, timing, respiratory support and missingness |
| analysis | Five-method estimates, exact model terms, identity check, overlap/balance/weights/ESS |
| nco_panel | Comparison summaries, availability/overlap diagnostics, and separate candidate folders |
| paper | Separate tables/, text/, figures/ and provenance/ |

Main files in `aggregate/paper`:

- `tables/table1_baseline.csv` and `.tex`; long version includes missingness counts.
- `tables/table2_effect_estimates.csv` and `.tex`: five methods, no local meta-analysis.
- `tables/table3_nco_diagnostics.csv` and `.tex`: beta=0 and primary 10% TOST, plus 5%/20% sensitivity results in CSV.
- `tables/cohort_by_site.csv`, `tables/cohort_attrition.csv`.
- `text/cohort_description_and_results.txt`, `text/nco_results_for_manuscript.txt`.
- `provenance/output_manifest.csv`, `code_fingerprints.csv`, `sessionInfo.txt`.

Model diagnostics and curve data remain in `aggregate/analysis`; they are no
longer copied to `paper`. The output manifest points to their originals.
Distinct primary-only curves and main/supplemental method forests remain in paper.
NCO plots are generated only under `nco_panel/figures` and its candidate folders, not copied into paper.

Every folder keeps plots in `figures/`. **Subtitles, captions/footnotes and panel
tags are removed from every exported plot**; explanations are saved separately in
`figure_notes.csv`. Titles, axes, legends and facet labels remain. PNG plots also
have vector PDF exports. Main RD forest omits landmark for readability; the
supplemental forest and result tables include all five methods.

Identifiers, patient records, historical episodes, weights and paired influence
contributions stay under `sensitive/`. Baseline groups are observed initiation
groups, not randomized groups. Continuous summaries are median [Q1, Q3]; binary
summaries are n (% nonmissing). Prepared baseline physiology may contain inherited
adjacent future fills; inspect future-use audits before interpretation.

## Confounders and diagnostics

Enhanced measurements remain collected for EDA/other components; the initiation denominator excludes the additions beyond December 2. The measured candidate set includes: baseline disease proxies, respiratory
support/S/F categories, original physiology/labs and added severity candidates,
with current and lagged terms after availability checks. Exact model terms,
coverage and selection are exported. Additional physiology uses prior measurements;
inherited adjacent filling can use future observations. No unavailable measure is
fabricated. Inspect convergence, aliasing, overlap, balance, clipping and ESS before
using the text draft. Working intervals fix fitted nuisance models, common numerator
and clipping cutoffs. Landmark targets a survivor population and need not match
participant-pooled CCW.

## NCO candidates and historical cutoff

Four NCOs: **previous hospitalization, previous ED-origin hospitalization,
previous advanced respiratory support (IMV/NIPPV/CPAP/HFNO), and previous traumatic
fracture care**. Vaccination, preventive care and broad accidental injury have
been removed. The primary cohort/methods remain unchanged.

Each candidate uses **[respiratory-failure T0−365 days, T0−48 hours]**. The prior
block must start within the window and finish at/before the inclusive 48-hour
cutoff. The entire index-connected block is excluded, including transfers and
older care in the current admission. Respiratory evidence must be an actual
qualifying observation at/before cutoff in such a historical block. Missing
historical respiratory records are unknown, not confirmed absence of support.

Read `aggregate/nco_panel/summaries/candidate_summary.csv` first. Separate effects,
coverage/status and overlap are reported. The NCO diagnostic retains all history-supported baseline patients, including early
deaths/discharges, and uses observed initiation decisions with neutral resolved-period
contributions. It tests beta_nco=log(PR)=0 and TOST equivalence with primary PR
bounds [0.90,1.10] and sensitivities [0.95,1.05]/[0.80,1.20]. Shared patient
bootstrap refits site initiation models (499 replicates by default). It diagnoses
initiation-model associations, not the natural-censoring model or mortality bias.
Automatic primary-effect calibration has been retired. Details are in [NCO/README.md](NCO/README.md).

```bash
# Optional full historical sources, defaulting to the CLIF source directory:
export NCO_HOSPITALIZATION_PATH=/path/to/clif_hospitalization.parquet
export NCO_DIAGNOSIS_PATH=/path/to/clif_hospital_diagnosis.parquet
export NCO_RESPIRATORY_PATH=/path/to/clif_respiratory_support.parquet
# Only set a start independently verified for all sources required by the NCOs:
export NCO_COVERAGE_START_DATE=YYYY-MM-DD
export NCO_BOOTSTRAP_REPS=499
export NCO_BOOTSTRAP_SEED=20261217
# To rerun only NCO and paper from a completed 07 run:
Rscript NCO/09_historical_nco_panel.R "$RUN_ROOT" "$CLIF_DATA_DIR"
Rscript 09_prepare_paper_outputs.R "$RUN_ROOT"
```

Unverified source date bounds are reported as such. Missing sources yield an
unavailable candidate; unknown histories stay unknown. Outside-system history is
not assumed captured. Source coverage must support the full lookback through the
48-hour cutoff.

## Validation

```bash
Rscript tests/test_historical_nco_panel.R
Rscript tests/test_steroid_actions.R
Rscript tests/test_pipeline.R
```

Tests generate synthetic CLIF data in `/tmp`; these are not clinical results.
`Rscript tests/test_nco_diagnostics.R` checks baseline retention, an oracle-null
simulation, survivor-selection artifacts, deliberate model misspecification, TOST
formulas and a shared refitted patient bootstrap.

Integration covers 01–07, 24/96-hour strategies, NCO and paper exports. Actual
validation outcomes and limitations are recorded in `VALIDATION.txt`.
