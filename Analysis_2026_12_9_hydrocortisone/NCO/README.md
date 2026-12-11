# Prior-year systemic corticosteroid negative control

```bash
Rscript NCO/09_prior_steroid_nco.R /path/to/results/run_* /projects/emulate_icu/rclif_2_1
```

The NCO is at least one recorded systemic corticosteroid administration in
[index block admission -365 days, index block admission), within a separate
completed hospitalization block. Encounters connected by <=6-hour gaps are
merged first; the entire index-connected block is excluded. This excludes doses
earlier in the current admission as well as treatment during the grace period.
A prior admission can begin before the year if administration occurs within it.

Definition: hydrocortisone, methylprednisolone, dexamethasone, prednisone,
prednisolone or betamethasone; route IV, enteral or IM; MAR action given; any
positive dose. No hydrocortisone 50-mg treatment threshold or dose-equivalence
conversion applies. Fludrocortisone and local routes do not count. Prescription
orders without documented administration do not count. Other steroid-group drugs
and missing route/action/dose details are unknown unless explicitly nonqualifying.

Historical `clif_medication_admin_intermittent.parquet` and expanded hospitalization
records are required. Use `NCO_MEDICATION_PATH` and `NCO_HOSPITALIZATION_PATH`
for alternate full historical files. Missing medication records for a prior
admission make observed negatives unknown. Known positives remain positive despite
other ambiguous records. No prior recorded hospitalization gives a recorded zero
when the source date window is supported. Outside-system/outpatient use is not
ascertained; these flags do not establish lifetime steroid-naive status.

Coverage uses the intersection of source-wide hospitalization and MAR date spans.
Observed spans do not prove complete capture. `NCO_COVERAGE_START_DATE` optionally
specifies an independently verified start for both sources. Unsupported full-year
windows are excluded from calibration, not coded as negative exposure.

EDA exports availability and missingness by hospital/group, prior systemic corticosteroid prevalence,
recurrent blocks containing systemic corticosteroid administration, recency, and weighted historical prevalence ratios
through grace using raw and clipped weights. Final-grace clipped clone risk sets
supply the primary NCO association. This conditions on survival/adherence, so
selection as well as confounding can generate an association.

Prior steroid use may directly influence subsequent prescribing, including
continuation/restarting. Its association with current treatment need not represent
the same residual bias as the mortality association. Calibration remains exploratory.

For the same history-supported patient subset, with original nuisance fits and
truncation cutoffs unchanged:

    log(RR_calibrated) = log(RR_primary) - lambda * log(PR_prior_steroid)

Lambda=1 assumes equality of primary log-RR bias and the historical steroid log-PR
association. Lambda=0 is uncalibrated; 0.5, 1.5 and 2 explore other transport
magnitudes. This is an assumption-dependent bias sensitivity analysis, not COCA
identification, a fitted empirical null or MNN mixture calibration. A past outcome
cannot be caused by future treatment, but this alone does not justify bias transport.

Working variance sums squared (IF_primary - lambda*IF_NCO) contributions across
original patients, retaining primary–NCO covariance and dependence between clones.
Fitted nuisance parameters, numerator, truncation and subset selection are fixed.
Patient contributions stay in sensitive/NCO; aggregate outputs contain no IDs.

Default minimum unweighted positive/negative count per weighted arm is 10
(NCO_MIN_CELL_N, at least 2). Sparse/degenerate NCO or unsupported primary risk sets
produce an explicit unavailable status. There is no continuity correction or silent
fallback. The full-primary versus supported-subset comparison distinguishes
population changes from calibration changes. No corrected RD/RMST is manufactured.

Background: Tchetgen Tchetgen (2014), https://pmc.ncbi.nlm.nih.gov/articles/PMC3927977/,
distinguishes bias equivalence from its COCA identification method. The simple
log-scale correction here assumes bias equivalence and does not implement COCA.
