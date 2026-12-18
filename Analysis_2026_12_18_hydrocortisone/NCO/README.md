# Four hospital-history negative-control outcomes

```bash
Rscript NCO/09_historical_nco_panel.R /path/to/completed/dec9_run /projects/emulate_icu/rclif_2_1
Rscript 09_prepare_paper_outputs.R /path/to/completed/dec9_run
```

The full pipeline runs the panel after 07 and assembles paper outputs once.
There is no local CCW meta-analysis. The legacy `09_prior_pneumonia_nco.R`
command forwards to this current panel; it does not construct a pneumonia NCO.
Vaccination and preventive-care candidates and their external-event interfaces
have been removed.

## Current definitions and time window

The panel contains **exactly four** NCOs:

| Endpoint | Positive definition |
|---|---|
| `hospitalization` | Any separate completed historical hospital block |
| `ed_hospitalization` | A separate historical block whose **first component admission** originated in the ED, regardless of diagnosis |
| `respiratory_support` | Actual IMV, NIPPV, CPAP or HFNO observation in a separate completed historical block |
| `traumatic_fracture` | Present-on-admission traumatic fracture code in a separate completed historical block |

All four are anchored to the patient's **respiratory-failure time zero (T0)**,
using `index_dttm` from the prepared analysis cohort. Hospital admission time is
not substituted for a missing T0.

```text
T0 -365 days <= historical block admission
historical block discharge <= T0 -48 hours
qualifying respiratory observation <= T0 -48 hours
```

Both boundaries are inclusive. The whole previous stay must have ended by the
48-hour cutoff; a stay ending a second after the cutoff does not qualify, even
if it began earlier. This provides a full 48-hour gap between completed historical
care and T0. A hospital block starting before the 365-day window is not counted,
even if its discharge or a support observation falls inside the window.

Overlapping encounters and gaps <=6 hours are merged using running block end.
The entire selected **index-connected block is excluded**, including transfers
and any care in the current admission more than 48 hours before T0. Future and
ongoing blocks are excluded. One prior block counts once, even with multiple
fracture codes/support records. These rules do not alter the primary cohort,
treatment definition or outcome analysis.

For ED history, admission origin is taken from the first component encounter.
A later ED-labelled transfer cannot turn a direct-admission block into an
ED-origin admission. Missing/unknown admission origin makes otherwise negative
ED history unknown. Standalone ED visits absent from the hospitalization table
are not captured by this definition.

## Respiratory and fracture evidence

Respiratory support uses raw `clif_respiratory_support` observations with
`device_category` exactly `imv`, `nippv`, `cpap` or `high_flow_nc`, after case/
separator normalization. No prior S/F threshold, FiO2 threshold or minimum support
duration is required. CPAP is included as historical noninvasive support even
though CPAP alone does not establish eligibility for the primary cohort.

Room air, conventional nasal cannula, face mask and tracheostomy collar are
known nonqualifying states for this **advanced-support** NCO. They are not
silently grouped with IMV/NIPPV/HFNO. Unknown device categories, absent historical
respiratory records, and timestamps outside the corresponding encounter make an
otherwise negative historical support record unknown. There is no rolling fill,
nearest-observation imputation, or use of current-admission respiratory data.
A recorded qualifying positive takes precedence over other ambiguous records.

The observation must fall within its component admission/discharge timestamps,
within the historical window and at/before the 48-hour cutoff. The respiratory
NCO additionally requires its historical block to have completed by that cutoff.
No prior hospitalization is an observed zero for prior support only within the
supported history window; it is not evidence that all outside-system care was
captured.

Fracture ICD-10-CM prefixes: S02, S12, S22, S32, S42, S52, S62, S72, S82, S92;
physeal S490/S491, S590/S591, S790/S791, S890–S893; T02/T08/T10/T12/T142.
ICD-9-CM 800–829 also qualifies. POA must be explicitly positive; unknown POA for
a fracture code is unknown. Pathological/osteoporotic/stress M-codes and ICD-10
sequela codes ending S do not qualify. Subsequent healing care is retained, so
this measures prior **traumatic fracture care**, not first incident fracture.
External accident-cause codes are not required. Broad accidental injury without
a traumatic fracture no longer counts.

Diagnosis tables do not provide event timestamps. Fracture evidence is tied to
a completed historical block and its discharge; retrospective code assignment
cannot be separately timestamp-verified. Missing diagnosis records or unknown
code formats make otherwise negative fracture history unknown. Known positives
remain positive in the presence of other ambiguous records.

## Historical sources and coverage

Defaults in `CLIF_DATA_DIR`:

- All four: `clif_hospitalization.parquet`, with patient/encounter IDs and dates.
- ED history: additionally `admission_type_category` in that hospitalization table.
- Fracture only: `clif_hospital_diagnosis.parquet`, with code, code format and POA.
- Respiratory only: `clif_respiratory_support.parquet`, with encounter ID,
  `recorded_dttm` and `device_category`.

Historical sources must include prior encounters, not only index encounters.
Missing endpoint-specific sources are reported unavailable without preventing
other candidates from running. Hospitalization and ED history require no
diagnosis or respiratory source.

```bash
export NCO_HOSPITALIZATION_PATH=/path/to/historical_hospitalization.parquet
export NCO_DIAGNOSIS_PATH=/path/to/historical_diagnosis.parquet
export NCO_RESPIRATORY_PATH=/path/to/historical_respiratory_support.parquet
# Only if independently verified for ALL sources required by each NCO:
export NCO_COVERAGE_START_DATE=YYYY-MM-DD
```

Without a verified start, hospital date bounds define the supported calendar
window. For respiratory support, use the intersection of hospital and respiratory
source date bounds. These bounds are explicitly labeled **capture completeness
unverified**; they do not establish complete diagnosis/device documentation or
outside-system utilization. A verified start is an explicit source-capture
assertion, not something inferred from a patient's first observed encounter.

A supported analysis requires calendar coverage from T0−365d through T0−48h and
known binary history. Source gaps, invalid historical dates and unknown evidence
are audited. Unsupported or unknown histories are excluded identically from both sides of the
diagnostic; observed positives remain visible in descriptive summaries. Each NCO
uses its own history-supported subset of the full baseline cohort.

## Diagnostic population and weights

The previous final-grace-period survival risk set was inappropriate for testing
historical outcomes against a null of no association. Conditioning on survival,
discharge or strategy adherence can itself induce a historical association.
The corrected diagnostic retains **all history-supported baseline patients**,
including early death/hospice and discharge. It never uses final-grace `R1`/`R0`
or cumulative strategy-path weights to select the NCO population.

This is a **baseline-standardized diagnostic of the fitted initiation model**.
At each observed untreated decision during the grace period, with fitted
initiation probability `h`, the initiating contribution is `I(initiation)/h`
and the noninitiating contribution is `I(no initiation)/(1-h)`. Outside that
common observed decision set, the original patient contributes 1 to both sides.
These neutral periods include times following initiation, early terminal events,
discharge, and natural loss of observation. Contributions are averaged over the
grace intervals per original patient before comparing weighted historical
prevalences. Thus resolved patients remain represented, without inventing later
unobserved treatment opportunities. The patient is the unit, not a clone or a
person-period row. Check the population audit for how many observed decisions
inform each diagnostic; neutral periods dilute the association toward one.

These **unstabilized action weights are not clipped**. Saved CCW numerator/path
weights and the clinical natural-censoring model are unused. Site initiation
models use the December 2 confounder specification shared with the main analysis. The clinical cohort and estimand are inherited from December 9. December 18
clinical estimates are recomputed with the reduced initiation model; the NCO step
does not further change them.
This diagnostic does not validate the natural-censoring model or identify bias
in the mortality effect. Historical timing alone does not establish that an NCO
shares the unmeasured confounders of mortality.

## Zero and equivalence tests

Define `beta_nco = log(standardized historical prevalence ratio)`.

- Zero test: two-sided `H0: beta_nco = 0`, using a normal Wald statistic and a
  bootstrap standard error. Both raw and Holm-adjusted P values across the four
  prespecified controls are exported. A 95% CI accompanies this test.
- Primary equivalence test: TOST at alpha=0.05, with PR bounds **[0.90, 1.10]**.
  On the beta scale, these are `[log(0.90), log(1.10)]`. Equivalence requires the
  entire 90% CI strictly within the bounds, or equivalently both one-sided tests
  significant. This is a relative 10% tolerance, not 10 percentage points.
- Prespecified sensitivity bounds: **[0.95, 1.05]** and **[0.80, 1.20]**.
  All three margins are reported; the primary margin is never chosen by results.
  Individual TOST P values are unadjusted. Claiming all four controls equivalent
  requires all four primary TOSTs to pass; unavailable controls prevent that claim.

SEs come from a shared, site-stratified original-patient bootstrap, refitting the
initiation denominator within each site. Whole trajectories are resampled;
clones/rows are not independent resampling units. Replicate draws and model fits
are shared by all four controls, preserving their dependence. The normal Wald
and TOST intervals use the bootstrap SD, rather than percentile intervals.
Source coverage assertions are held fixed. Neither the mortality model nor the
natural-censoring model is refitted because neither enters this diagnostic.

```bash
export NCO_BOOTSTRAP_REPS=499     # default; >=25 allowed for development
export NCO_BOOTSTRAP_SEED=20261217
Rscript NCO/09_historical_nco_panel.R "$RUN_ROOT" "$CLIF_DATA_DIR"
Rscript 09_prepare_paper_outputs.R "$RUN_ROOT"
```

Inference requires at least 25 successful replicates and at least 80% of the
requested replicates, plus converged source initiation fits. Nonconverged refits
are recorded; no fallback learner is silently substituted. `NCO_MIN_CELL_N`
defaults to 10 (minimum 2). Sparse, constant, unsupported, degenerate and failed
results carry an explicit status and no inferential decision. For production,
499 or more replicates are appropriate; 25–30 are only smoke-test settings.

A nonsignificant zero test does not establish equivalence. Failure of TOST is
inconclusive, not evidence that bias exceeds the tolerance. Small precise
associations can be both statistically nonzero and within tolerance. Even
passing every historical control does not prove absence of mortality confounding.
Automatic subtraction of `beta_nco` from the primary log-RR has been retired:
this model diagnostic is not an identified mortality-bias correction.

## Output layout

```text
aggregate/nco_panel/
  summaries/
    candidate_summary.csv                 # one row per NCO; primary 10% results
    beta_nco_tests.csv                    # four NCOs x three margins
  diagnostics/
    candidate_definitions.csv
    candidate_overlap.csv
    bootstrap_run.csv
    bootstrap_fit_failures.csv            # only if failures occur
    bootstrap_beta_covariance.csv
  figures/
    beta_nco_equivalence_10pct.png / .pdf  # primary; 90% and 95% intervals
    beta_nco_equivalence_5pct.png / .pdf
    beta_nco_equivalence_20pct.png / .pdf
  candidates/<endpoint>/
    summaries/                            # prevalence, recency, association, tests
    diagnostics/                          # coverage, mapping, population audit
    figures/                              # EDA and diagnostic PNG/PDF
    METHOD_NOTES.txt
    COMPLETE.txt
  RESULTS_GUIDE.txt
  COMPLETE.txt
sensitive/nco_panel/
  diagnostic_cache.rds                     # shared patient draws/refitted weights
  <endpoint>/                             # historical indicators, bootstrap beta
logs/nco/<endpoint>.log
aggregate/paper/
  tables/table3_nco_candidates.csv
  tables/table3_nco_diagnostics.csv         # all margins, numerical precision
  tables/table3_nco_diagnostics.tex         # primary 10% manuscript table
  text/nco_results_for_manuscript.txt
```

No forest is drawn when no candidate has valid intervals. Failed/unavailable
reruns remove stale successful figures. Obsolete automatic-calibration tables
are removed from panel/paper summaries; per-candidate calibration summaries are removed as well. Plots are generated once in the NCO figure
folders, rather than copied into paper outputs.

Recency is from T0 to the most recent qualifying evidence: discharge for
hospitalization/ED/fracture, actual observation for respiratory support. Every
qualifying recency is at least two days. Patient audits retain `nco_time_zero`,
`window_start`, `window_end`, and `last_nco_evidence`; configuration exports record
the 48-hour minimum gap and corrected diagnostic version.

The default panel has four rows. A prespecified subset can be selected through
`NCO_CANDIDATES=hospitalization,ed_hospitalization,respiratory_support,traumatic_fracture`.
A rerun updates selected candidate folders and current panel/paper summaries;
unselected older candidate directories may remain but are not read into current
summaries. Existing real results are not migrated by installing this code.

Hospitalization is a parent of the other histories; overlap and shared-bootstrap
covariance are reported. Code definitions reuse the reviewed fracture rules in
this repository. The [CMS/CDC coding guidance](https://www.cms.gov/files/document/fy-2024-icd-10-cm-coding-guidelines-updated-02/01/2024.pdf)
provides context for traumatic fracture categories and encounter extensions.

TOST reference: [Understanding Equivalence and Noninferiority Testing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3019319/).
