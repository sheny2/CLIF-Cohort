# CLIF hydrocortisone-only analysis — December 3, version 2

Standalone scripts 01–08: cohort construction, steroid ascertainment, EDA,
five-method analysis, and site-local CCW with meta-analysis.

Run `bash RUN_PIPELINE_COMMANDS.txt` on the server after checking its paths.
Defaults: six-hour analysis intervals, 24-hour grace, 28-day follow-up.
Source: `/projects/emulate_icu/rclif_2_1`. Results are written to a fresh
`results/run_*/` folder with `aggregate/`, `sensitive/`, and `logs/`.
06 is sourced automatically. Required packages: arrow, data.table, dplyr,
ggplot2, survival, metafor. No NCO scripts are included.

01 requires ED admission, age 18–119, qualifying POA codes, respiratory support,
and no limited-code-status or qualifying shock exclusion. Hospital encounters
with gaps ≤6 hours are merged; one eligible episode per patient is selected.
The additional standalone POA codes are A37*, A48.1, B25.0, B44.0, U07.1,
B97.29, B95.3, and A40.3. Influenza/aspiration/VAP exclusions remain.

HFNO qualification uses SpO2 ≤97% near initiation (±4 hours), paired with
FiO2 documented at or before SpO2 within four hours. FiO2 must be from HFNO.
Downstream S/F covariates retain the prior-only, same-device rules.
Weight selection uses the last valid weight before time zero within the block,
otherwise its first valid subsequent weight. Code status uses the latest
available status before time zero, including prior admissions; missing status
is treated as full code and flagged.

Latest pressor records are selected before interpreting activity: stop/hold
or dose zero is inactive; positive dose with a recognized action is active;
other cases are flagged indeterminate. Norepinephrine/epinephrine >0.25
mcg/kg/min on IMV, any active catecholamine on NIPPV/HFNO, and any active
vasopressin are exclusionary. Lactate ≥4 excludes only IMV patients with a
confirmed catecholamine dose >0 and <0.25. Exactly 0.25 is outside both strict
threshold branches; this boundary follows the supplied wording and merits
clinical confirmation. Catecholamine dose uses the maximum across drugs,
not their sum. Missing/unconvertible doses remain flagged.

Treatment is IV hydrocortisone >=50 mg per administration with MAR action `given`.
Other steroids after time zero do not count as treatment and do not censor follow-up;
later qualifying hydrocortisone remains allowed in the comparison strategy.
The endpoint is in-hospital death or hospice discharge by day 28 in the selected
block. Other alive discharge is a resolved non-event; untreated alive discharge
by grace end remains compatible with both CCW clones, with weights frozen at
discharge. Other measurement gaps retain adjacent-value filling and missingness
indicators; this can use future values. CPAP is a covariate category but does
not independently qualify eligibility. Baseline steroid-naive status is required:
no recorded given enteral/IV systemic steroid in the 48 hours before time zero, irrespective of dose or steroid type.

Main outputs: `aggregate/analysis/five_method_results.csv`, balance/weight/ESS
diagnostics, and `aggregate/local_ccw_meta/six_method_results.csv` with forests.
Patient-level files stay under `sensitive/`. Existing older results are not
recomputed by installing these scripts. Rebuild from 01 with the refreshed data.

## Respiratory-support subgroups

Run `bash RUN_SUPPORT_SUBGROUPS.sh` to use the latest completed overall
`results/run_*` in this folder, or supply its path as argument 1. Argument 2
optionally overrides `/projects/emulate_icu/rclif_2_1`. Use the same source-data
version as the parent run.
The runner reuses 01–04 outputs, reads the original grace period/cutoff, and
refits all five methods for baseline IMV, NIPPV and HFNO separately. Current
and lagged support remain time-varying confounders. Cohort selection, future
adjacent filling, model terms and weight truncation retain December 2 rules.
Default overall runs remain unchanged (`SUPPORT_SUBGROUP=all`).
Results go inside a fresh `support_subgroups_*` folder under the source run,
with combined `subgroup_five_method_results.csv` and
`subgroup_diagnostic_summary.csv` files. Set `RUN_LOCAL_META=1`
to additionally run 08 within each subgroup. Small site-by-support samples
can cause separation, extreme weights or nonconvergence; inspect diagnostics
before interpreting estimates. A completed run is not a validity check.

## Respiratory-support trajectories by observed treatment

Step 05 automatically generates these plots in `support_by_treatment/` within
its EDA output directory, using the prepared cohort and six-hour support table.
No additional command or model fit is needed. Keep
`support_treatment_plot_helpers.R` alongside step 05 when copying scripts.

The integrated plots include overall two-panel and site-by-treatment figures
for 96 and 672 hours as PNG/PDF, plus aggregate counts and fixed group denominators.
Early treatment uses the same `S <= tau_intervals` definition as 07; these are
unweighted groups of original patients, not CCW clone arms.
States, colors, and observation times follow the original full-cohort plot.
Each group's denominator stays fixed over follow-up; discharge, death, hospice,
and administrative censoring remain explicit states. The by-site figure
includes an All sites row. No patient identifiers are exported.

## Changes from Analysis_2026_12_2

Only the steroid washout, hydrocortisone-only treatment definition, version/path
metadata and associated descriptive labels/tests change. Confounders, eligibility
other than washout, imputation, six-hour intervals, grace, endpoints and CCW/meta
methods retain the December 2 rules. Scripts 09 and 10 are not included.

Step 01 checks all linked admissions for each candidate patient using the
intermittent medication table (`med_group == steroid`, route `enteral`/`iv`, MAR
`given`). The window includes exactly -48 hours and excludes time zero. No dose
threshold is applied to washout; missing dose still counts when MAR says given.
This captures recorded in-system administrations, not unrecorded outpatient use.
The exclusion is applied before random selection of one remaining eligible block
per patient; a different eligible episode can therefore be selected compared
with the original analysis. Attrition and `steroid_48h_washout_audit.csv` record it.

Rebuild from 01; do not reuse parent 01--04 outputs. The analysis preparation
rejects cohorts without the washout flag and qualifying drug files containing
non-hydrocortisone. Step 08 requires the new analysis-version metadata.

## Enhanced severity adjustment

This separate copy preserves the running hydrocortisone-only pipeline. Run its
own RUN_PIPELINE_COMMANDS.txt from scratch; do not mix scripts or outputs with
the original folder. The full original covariate set is retained.

Candidate additions: prior respiratory rate, heart rate, systolic pressure,
MAP, lactate, BUN, arterial pH/PaCO2/PaO2, creatinine, FiO2, device-specific
PEEP, HFNO flow, observed device respiratory rate, norepinephrine/epinephrine
activity and maximum dose (mcg/kg/min only), vasopressin activity, time from
admission to time zero, and six-hour changes in FiO2 and creatinine. Current
and previous-interval versions enter the initiation denominator. The maximum
catecholamine dose is not a norepinephrine-equivalent dose across drugs.

New features use strictly preceding observations only, without future filling.
Lookbacks: 12 h for vitals, 24 h for labs/pressors, 6 h for respiratory settings.
Lab result timestamps are preferred; if absent, collection times are used.
This fallback cannot establish when the clinician saw the result. PEEP and HFNO flow are device-restricted at their source, but may remain
carried for up to six hours after a device switch; interpret them jointly with
the current support category.
Existing original covariates retain their original filling rules, which can
use future measurements. No additional nonlinear terms/interactions are added.

POA-coded COVID, COPD exacerbation and asthma exacerbation are baseline disease
phenotype proxies. They may be coded retrospectively and are not timestamped
clinical recognition. All patients already satisfy the 48-hour steroid washout.

Each new numeric candidate needs >=10% observed eligible initiation-decision
rows and nonconstant observed values to enter. Remaining missing values receive
median imputation plus indicators as in the inherited processing. The exact
included terms are recorded in ipcw_model_specification.csv; per-site coverage
and omitted candidates are recorded in additional_severity_covariate_coverage.csv
and additional_severity_covariate_selection.csv. Missing optional tables/fields
are recorded as unavailable rather than inferred normal. There is no automatic
convergence fallback. Inspect model convergence, overlap, ESS and balance before
using estimates; the enlarged site-specific models may be unstable.

Not implemented without further source validation: urine-output windows/RRT,
frailty/function, home oxygen/ventilation, symptom duration, imaging extent,
antibiotic timing, formal ARDS/septic-shock phenotypes, and a full SOFA score.
No P/F ratio is manufactured by pairing unrelated PaO2 and FiO2 observations.
Data coverage at real sites can only be assessed when run on the server.
