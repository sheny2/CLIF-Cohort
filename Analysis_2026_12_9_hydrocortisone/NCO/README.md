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
are audited. Unsupported histories are excluded from calibration; observed
positives remain visible in descriptive summaries. The primary and NCO effects
are compared within the same candidate-specific supported subset.

## Output layout

```text
aggregate/nco_panel/
  summaries/
    candidate_summary.csv                 # four NCOs, counts, coverage and status
    calibrated_vs_uncalibrated.csv
  diagnostics/
    candidate_definitions.csv
    candidate_overlap.csv
  figures/                                # comparison PNG/PDF, including 2x2 calibration
  candidates/<endpoint>/
    summaries/                            # prevalence, recency, interval associations, calibration
    diagnostics/                          # source spans, linkage, mappings, configuration/cutoff
    figures/                              # candidate-specific PNG/PDF
    METHOD_NOTES.txt
    COMPLETE.txt
  RESULTS_GUIDE.txt
  COMPLETE.txt
sensitive/nco_panel/<endpoint>/            # historical blocks, patient indicators and paired IFs
logs/nco/<endpoint>.log
aggregate/paper/
  tables/table3_nco_candidates.csv
  tables/table3_nco_calibration.csv
  tables/table3_nco_calibration.tex        # estimable pairs only
  text/nco_results_for_manuscript.txt
```

Recency is measured **from T0 to the most recent qualifying evidence**: discharge
for hospitalization/ED/fracture, actual observation for respiratory support.
All qualifying recencies are at least two days. Patient-level audit outputs
include `nco_time_zero`, `window_start`, `window_end`, and `last_nco_evidence`.
Configuration exports explicitly record a 48-hour minimum gap and the cutoff rule.

The default panel has four rows. A prespecified subset can be selected through
`NCO_CANDIDATES=hospitalization,ed_hospitalization,respiratory_support,traumatic_fracture`.
A rerun updates selected candidate folders and the current panel/paper summaries;
unselected older candidate directories may remain. They are not read into the
current summary. Use a fresh run for a completely clean tree; existing real
results are not migrated or deleted by installing the updated code.

## Statistical interpretation

Each NCO separately reuses the fitted FED-CCW nuisance models, common numerator
and clipping thresholds. The primary and NCO effects use the same supported
patients. Raw/clipped weighted NCO associations across the grace period are
exported. Risk-set selection at the grace deadline can induce historical
associations; timing alone does not validate a negative control.

Exploratory sensitivity: `log(RR_cal)=log(RR_primary)-lambda*log(PR_NCO)`, for
lambda=0, 0.5, 1, 1.5, 2. Paired working intervals retain primary–NCO covariance
and dependence between clones of one patient, conditional on nuisance fits,
clipping and coverage selection. No calibrated RD/RMST is inferred from this
log-RR correction. This is not identified COCA or a multiple-NCO empirical-null
mixture, and no candidate is selected by its estimate/P value.

`NCO_MIN_CELL_N` defaults to 10 (minimum 2). Sparse, constant, unavailable and
unsupported candidates retain an explicit status. No continuity correction or
silent fallback is used. Failed/unavailable reruns remove stale successful
calibration figures. Hospitalization is a parent of the other histories; their
shared positives and correlation are reported rather than assumed independent.

Code definitions reuse the reviewed fracture rules in this repository. The
[CMS/CDC coding guidance](https://www.cms.gov/files/document/fy-2024-icd-10-cm-coding-guidelines-updated-02/01/2024.pdf)
provides context for traumatic fracture categories and encounter extensions.
