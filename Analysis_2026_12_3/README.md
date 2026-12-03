# December 3 CLIF pneumonia analysis

Standalone 01–08 pipeline. Source data: `/projects/emulate_icu/rclif_2_1`.
Run `bash RUN_PIPELINE_COMMANDS.txt` on the server after checking paths.
Run `bash RUN_SENSITIVITIES.sh` for the primary and all prespecified secondary runs.
Packages: arrow, data.table, dplyr, ggplot2, survival, metafor.

Defaults: six-hour intervals, 24-hour grace, 28-day follow-up. Early initiation
is compared with later or never initiation. Outcome: in-hospital death or hospice
discharge in the selected block by day 28. Other alive discharge is a resolved
non-event; untreated alive discharge during grace remains compatible with both clones.

Eligibility is evaluated before randomly selecting one eligible block per patient.
The encounter containing time zero must have a POA pneumonia anchor as principal,
or principal sepsis/acute respiratory failure/ARDS with a secondary POA anchor.
Anchors: J12–J18, A48.1, A37.01/11/81/91, B25.0, B44.0. Modifiers alone do not
qualify. Principal sepsis: A40/A41; respiratory failure: J96.0/J96.2/J80.
COVID (U07.1/J12.82, or B97.29 in 2020), any active baseline vasopressor,
recorded systemic steroids in [t0−48h,t0), and encounter Z79.52 are excluded.
Steroid history includes given IV/enteral/IM dexamethasone, methylprednisolone,
prednisone, prednisolone and hydrocortisone, at any dose. Partial observation
windows remain eligible and are reported; pre-arrival use is unobservable.
Original age, ED, support, code-status and influenza/aspiration/VAP rules remain.
IMV, NIPPV and qualifying HFNO are retained.

01 constructs the cohort; 02 profiles medication labels; 03 extracts doses;
04 defines treatment; 05 produces EDA; 06 is the method library; 07 fits five
methods and diagnostics; 08 fits site-local CCW and meta-analysis.
Overall federated CCW is primary. Initiation models are site-specific, with
categorical interval intercepts and baseline-support-by-interval interactions.
Other covariate slopes are shared across support types within each site.
Confounders use bounded prior-only measurements, remaining median imputation
and missing indicators. S/F requires SpO2 ≤97% and prior same-device FiO2.
Weights retain 1st/99th percentile truncation. Intervals remain approximate;
confidence intervals treat fitted nuisance models as fixed. Inspect convergence,
balance, overlap and ESS before interpretation.

Prespecified secondary runs (environment switches, default 0):
- `HYDRO_SHOCK_SENSITIVITY=1`: same cohort; a hydrocortisone dose given on
  pressors and subsequent doses in its course do not initiate treatment.
  Course gaps ≤24h; a new course or another qualifying drug can initiate.
  Pressor activity uses latest per-drug record within 24h, positive dose and
  no stop/hold. Earlier valid doses are not retroactively reclassified.
  Comparators can receive shock-associated steroids; attenuation toward the
  null is possible, but its direction is not guaranteed.
- `FULL_LOOKBACK_ONLY=1`: restrict before selection to ≥48h observable history;
  this estimates an effect in a different population.
- `INCLUDE_J969=1`: also allow principal unspecified-acuity respiratory failure.
- `SEVERITY_SENSITIVITY=1`: pending clinical review; add current/lagged
  log1p norepinephrine-equivalent dose, any-active indicator, dose-missing
  indicator and log1p lactate with missing indicator (latest prior 12h).
  NE equivalents: NE + epi + phenylephrine/10 + dopamine/100 + metaraminol/8
  + vasopressin×2.5 + angiotensin×10. Rates are mcg/kg/min except vasopressin
  U/min; U/h is divided by 60. Unknown active rates remain missing, not zero.
- `SUPPORT_SUBGROUP=imv|nippv|high_flow_nc`: selected-cohort support subgroups.

Each run writes `aggregate/`, `sensitive/`, and `logs/`. Keep individual records
on the server. Cohort protocol audits include sequential attrition, missing
principal flags and observed steroid-history windows. No NCO analysis is included.
Clinical data are unavailable locally; final sample size requires server execution.
