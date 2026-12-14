# Historical negative-control candidate panel

```bash
Rscript NCO/09_historical_nco_panel.R /path/to/completed/dec9_run /projects/emulate_icu/rclif_2_1
```

The main runner invokes this panel after 07, then assembles paper outputs once.
No local CCW meta-analysis is required. The old `09_prior_pneumonia_nco.R` entry
point forwards to the current panel. Existing older NCO result folders are not
reused or deleted; use a fresh run for a clean output tree.

## Candidates

All lookbacks are 365 days before **index hospital-block admission**, not before
treatment or respiratory-failure onset. All candidates are prespecified and
reported, including unavailable, unknown, constant and sparse candidates.

| Endpoint name | Evidence counted | Evidence that does not establish a positive |
|---|---|---|
| `pneumonia` | Completed separate prior block with POA ICD-10-CM J12–J18 or ICD-9-CM 480–486 in any position | Respiratory failure, U07.1 alone, aspiration or VAP alone |
| `traumatic_fracture` | POA traumatic fracture care in a completed separate prior block | Osteoporotic/pathological/stress fracture M-codes; ICD-10 sequela code ending S |
| `accidental_injury` | POA traumatic injury plus an accidental external-cause code in the same historical encounter | Fracture alone does not establish accidental intent; missing or conflicting intent is unknown |
| `vaccination` | Actual dated vaccine administered/completed record | Order, recommendation, refusal, cancelled visit, or Z23 encounter code alone |
| `preventive_visit` | Actual completed preventive physical or wellness service | Generic office visit or an unperformed preventive-care referral |
| `screening_colonoscopy` | Completed colonoscopy with explicitly documented screening intent, or HCPCS G0105/G0121 | Screening diagnosis/referral alone; scheduled/cancelled procedure; generic colonoscopy with unknown intent |

Traumatic fracture ICD-10 prefixes: S02, S12, S22, S32, S42, S52, S62, S72, S82,
S92, physeal S490/S491, S590/S591, S790/S791, S890–S893, and T02/T08/T10/T12/T142;
ICD-9 800–829. Subsequent healing care is included, so this is prior **fracture
care**, not a claim to identify the first incident fracture date.
Accidental injury requires POA S00–T79 traumatic injury (ICD-9 800–959) and
V00–X59 external-cause coding (ICD-9 E800–E929). Conflicting intentional/undetermined
intent codes make a would-be positive unknown. External cause coding is incomplete
in many records; an injury with no documented accidental intent is not coded as a
confirmed non-accidental injury.

Diagnosis candidates use merged overlapping/adjacent encounters (gaps <=6 hours),
completed before index admission, with block admission in the lookback window.
The entire index-connected block is excluded. Each prior block counts once. A
known positive dominates other ambiguous records; missing diagnoses or uncertain
POA/code format make otherwise negative histories unknown. Hospital diagnosis
sources capture hospital-based care only, not all outpatient injuries.

## Available data and optional outpatient sources

Diagnosis-based candidates default to `clif_hospitalization.parquet` and
`clif_hospital_diagnosis.parquet` in the CLIF source directory. Both must contain
historical encounters. Overrides:

```bash
export NCO_HOSPITALIZATION_PATH=/path/to/historical_hospitalization.parquet
export NCO_DIAGNOSIS_PATH=/path/to/historical_diagnosis.parquet
# Only if independently verified for BOTH hospitalization and diagnosis capture:
export NCO_COVERAGE_START_DATE=YYYY-MM-DD
```

Without a verified date, hospital date bounds define calendar support and are
explicitly labeled **diagnosis capture completeness unverified**. Neither source
bounds nor a patient's first observed encounter prove complete history. Missing
historical diagnosis rows are not converted to negative evidence.

Vaccine and preventive-service records are not assumed to exist in the CLIF
hospital tables. Export actual immunization/procedure/outpatient records into the
normalized schema below. The panel never infers administered vaccines by guessing
medication text or completed colonoscopy from a screening diagnosis.

```bash
export NCO_EVENTS_PATH=/path/to/nco_history_events.parquet
export NCO_EVENT_COVERAGE_PATH=/path/to/nco_history_coverage.parquet
```

CSV is also accepted. Defaults are `nco_history_events.parquet` and
`nco_history_coverage.parquet` in the CLIF directory. Header-only templates are
under `NCO/input_templates/`. Patient IDs must use the same identifiers as the
primary CLIF source. These are interfaces for site-specific exports, not claims
that such tables are standard CLIF tables.

Event columns:

| Column | Meaning |
|---|---|
| `patient_id`, `event_id` | Required identifiers; event IDs stable within patient/domain |
| `event_type` | Required: `vaccination`, `preventive_visit`, or `screening_colonoscopy` |
| `event_dttm` | Required column: actual administration/service timestamp, UTC |
| `status` | Required: actual `given`, `administered`, `completed` or `performed`; orders/refusals/cancellations do not qualify |
| `screening_intent` | For colonoscopy: explicit TRUE/FALSE; missing intent is unknown unless a screening-specific HCPCS code establishes intent |
| `code_system`, `code` | Optional supporting codes; HCPCS G0105/G0121 establish screening intent, not completion |
| `recorded_dttm` | Optional documentation timestamp; if present it must precede index admission |
| `hospitalization_id` | Optional linkage; selected index-encounter IDs are excluded |
| `source` | Optional provenance for audit |

`event_type` is assigned during a reviewed source export: do not label a diagnostic
colonoscopy or routine diagnostic office visit as preventive care. Preserve actual
event dates rather than retrospective documentation dates. Vaccine identity/code
and source should be retained for clinical review; CVX is an appropriate coding
system for administered vaccines, not a substitute for administration status.

Coverage columns: `patient_id`, `event_type`, `coverage_start`, `coverage_end`,
`complete_capture`. Each row must independently cover the patient's entire
lookback and end at/after index admission, with `complete_capture=TRUE`.
`patient_id="*"` explicitly asserts coverage for the whole primary cohort for
that domain; use it only when justified. Do not create coverage from the first
observed event. Gaps between coverage intervals are never silently bridged.
A patient's absence from an outpatient table does not establish non-use.

With event records but no supported coverage, known positives are described,
negatives remain unknown, and no calibration is performed on unsupported history.
With no event source/domain, that candidate is reported unavailable and the other
candidates still run. Conflicting duplicate event IDs fail that candidate with an
explicit log entry; other candidates continue.

## Analysis and organization

```text
aggregate/nco_panel/
  summaries/
    candidate_summary.csv                 # start here: every candidate and status
    calibrated_vs_uncalibrated.csv         # all separate sensitivity multipliers
  diagnostics/
    candidate_definitions.csv
    candidate_overlap.csv                 # shared positives/correlation on joint subset
  figures/                                # across-candidate comparison PNG/PDF
  candidates/<endpoint>/
    summaries/                            # EDA, interval associations, calibration, populations
    diagnostics/                          # coverage, source mappings, linkage, eligibility
    figures/                              # candidate-specific PNG/PDF
    METHOD_NOTES.txt
    COMPLETE.txt
  RESULTS_GUIDE.txt
  COMPLETE.txt
sensitive/nco_panel/<endpoint>/            # patient data and paired contributions
logs/nco/<endpoint>.log
aggregate/paper/
  tables/table3_nco_candidates.csv         # all candidates, including unavailable
  tables/table3_nco_calibration.csv        # lambda=0/1 plus unavailable statuses
  tables/table3_nco_calibration.tex        # estimable pairs only
  text/nco_results_for_manuscript.txt
```

To select a prespecified subset:

```bash
NCO_CANDIDATES=traumatic_fracture,accidental_injury,vaccination,preventive_visit,screening_colonoscopy \
  Rscript NCO/09_historical_nco_panel.R /path/to/run /path/to/clif
```

The default includes all six, retaining pneumonia for comparison. Every run's
`candidate_definitions.csv` records its selected candidates. A rerun only updates
selected candidate folders and current panel comparison outputs; unselected older
candidate folders may remain, and are not included in the current summary/paper.

Each candidate reuses FED-CCW nuisance fits, numerator and clipping thresholds;
the primary and NCO comparisons use the **same candidate-specific supported
patients**. Interval raw/clipped associations are exported. Risk-set selection at
the grace deadline can itself induce associations. Full-cohort primary results
are reported separately.

Calibration is exploratory: `log(RR_cal)=log(RR_primary)-lambda*log(PR_NCO)`,
with lambda=0, 0.5, 1, 1.5, 2. Paired working intervals retain covariance between
primary/NCO and clones of the same patient, conditional on fixed nuisance fits,
clipping and coverage selection. `NCO_MIN_CELL_N` defaults to 10 (minimum 2).
Sparse/constant/unavailable candidates have an explicit status, no continuity
correction or silent fallback, and no stale successful calibration figure.
No calibrated RD/RMST is inferred from a log-RR correction.

These are **potential** controls, not validated interchangeable controls.
Historical timing prevents current treatment causing the historical event; it
does not establish equal log-scale confounding bias. Fracture, vaccination and
preventive care may reflect different health, treatment history and utilization
mechanisms. Review those mechanisms and capture before interpreting calibration.
Overlapping controls are not treated as independent. There is no automatic
best-control selection, combined correction, or fitted multiple-NCO empirical-null
mixture. Different eligible populations must not be silently compared as if equal.

## Definition sources

- [CMS/CDC ICD-10-CM guidance](https://www.cms.gov/files/document/fy-2024-icd-10-cm-coding-guidelines-updated-02/01/2024.pdf): traumatic fracture care and encounter extensions.
- [CMS/CDC external-cause guidance](https://www.cms.gov/files/document/fy-2025-icd-10-cm-coding-guidelines.pdf): intent coding and incomplete external-cause reporting.
- [CDC immunization data](https://www.cdc.gov/iis/core-data-elements/immunizations.html): vaccine event/CVX information.
- [CMS screening colonoscopy codes](https://www.cms.gov/files/document/r13295cp.pdf): G0105/G0121 distinguish screening intent.
- [CMS preventive visits](https://www.cms.gov/outreach-and-education/outreach/cmsnewmedia/preventive): preventive physical versus annual wellness services.
