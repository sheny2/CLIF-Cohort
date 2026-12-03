# CLIF pneumonia analysis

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

Treatment requires a qualifying drug/dose/route and MAR action `given`.
The endpoint is in-hospital death or hospice discharge by day 28 in the selected
block. Other alive discharge is a resolved non-event; untreated alive discharge
by grace end remains compatible with both CCW clones, with weights frozen at
discharge. Other measurement gaps retain adjacent-value filling and missingness
indicators; this can use future values. CPAP is a covariate category but does
not independently qualify eligibility. Baseline steroid-naive status is not
required by this pipeline.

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

To generate the plots from an already completed step 07 run without repeating
step 05, run `Rscript 10_plot_support_by_treatment.R /path/to/completed/run` on
the server. It reads only the saved cohort, long table, and design in
`sensitive/analysis/`; it does not refit models or reread source CLIF tables.
Early treatment uses the same `S <= tau_intervals` definition as 07. The
comparison group allows initiation after grace. These are descriptive,
unweighted groups of original patients, not CCW clone arms.

Outputs go to `aggregate/support_by_treatment/` by default (argument 2 can
override this): overall two-panel and site-by-treatment figures for 96 and
672 hours, each as PNG/PDF, plus aggregate counts and fixed group denominators.
States, colors, and observation times follow the original full-cohort plot.
Each group's denominator stays fixed over follow-up; discharge, death, hospice,
and administrative censoring remain explicit states. The by-site figure
includes an All sites row. No patient identifiers are exported.
