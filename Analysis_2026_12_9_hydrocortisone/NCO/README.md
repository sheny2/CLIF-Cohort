# Prior-year IMV negative control

```bash
Rscript NCO/09_prior_imv_nco.R /path/to/results/run_* /projects/emulate_icu/rclif_2_1
```

The NCO is at least one recorded IMV observation in [index block admission -365 days, index block
admission), within a distinct completed hospitalization block. Using admission
rather than respiratory-failure time zero excludes IMV earlier in the index
admission. Encounters connected by <=6-hour gaps are merged before excluding the
index block, so connected transfers never become prior stays. A hospital admission
may predate the year if an IMV record falls within it.

IMV requires `clif_respiratory_support.device_category == "imv"`
(case-insensitive), with `recorded_dttm` inside its corresponding hospitalization.
NIPPV, CPAP, HFNO and conventional oxygen do not count as IMV. Known non-IMV
categories support recorded negatives; missing respiratory records, unknown/other
devices or invalid historical dates make observed negatives unknown. Known IMV
positives remain positive despite other ambiguous records. A negative means no
IMV recorded in the available history, not proof of continuous surveillance.

Historical respiratory-support data must cover prior encounters, not just index
hospitalizations. An expanded hospitalization table alone is insufficient.
Use `NCO_RESPIRATORY_PATH` for an alternate full historical respiratory table.

Default coverage uses the intersection of source-wide hospitalization and respiratory-support
observed date spans, excluding unsupported one-year windows. Observed spans do
not establish complete capture. NCO_COVERAGE_START_DATE optionally specifies an
independently verified capture start for both tables. These are within-system
recorded IMV histories; outside-system care cannot be ascertained.

EDA exports availability and missingness by hospital/group, prior IMV prevalence,
recurrent blocks containing IMV, recency, and weighted historical prevalence ratios
through grace using raw and clipped weights. Final-grace clipped clone risk sets
supply the primary NCO association. This conditions on survival/adherence, so
selection as well as confounding can generate an association.

For the same history-supported patient subset, with original nuisance fits and
truncation cutoffs unchanged:

    log(RR_calibrated) = log(RR_primary) - lambda * log(PR_prior_IMV)

Lambda=1 assumes equality of primary log-RR bias and the historical IMV log-PR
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
