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

The default panel contains **exactly four NCOs**:

| Endpoint name | Positive definition |
|---|---|
| `ed_hospitalization` | Completed separate historical hospitalization block whose **first component admission** originated in the ED, irrespective of diagnosis |
| `injury_fracture` | POA traumatic fracture care **OR** documented accidental injury, combined into one binary NCO |
| `preventive_care` | Completed preventive physical/wellness visit **OR** completed screening colonoscopy, combined into one binary NCO |
| `non_respiratory_vaccination` | Actual administered/completed hepatitis A/B, HPV or zoster vaccine, with documented product identity |

Pneumonia hospitalization is no longer a current candidate. The earlier split
injury and preventive-service candidates are combined to keep the total at four.
ED-origin hospitalization means an admission beginning in the ED, not all
standalone ED visits. A later ED-labelled transfer component does not change the
origin of a direct-admission block. Missing/unknown admission origin is unknown.
This candidate requires hospitalization dates and `admission_type_category`, but
**does not require historical diagnosis records**.

Traumatic fracture ICD-10 prefixes: S02, S12, S22, S32, S42, S52, S62, S72, S82,
S92, physeal S490/S491, S590/S591, S790/S791, S890–S893, and T02/T08/T10/T12/T142;
ICD-9 800–829. Subsequent healing care is included, so this is prior **fracture
care**, not a claim to identify the first incident fracture date.
Accidental injury requires POA S00–T79 traumatic injury (ICD-9 800–959) and
V00–X59 external-cause coding (ICD-9 E800–E929). Conflicting intentional/undetermined
intent codes make a would-be positive unknown. External cause coding is incomplete
in many records; an injury with no documented accidental intent is not coded as a
confirmed non-accidental injury.

Hospital-based candidates use merged overlapping/adjacent encounters (gaps <=6 hours),
completed before index admission, with block admission in the lookback window.
The entire index-connected block is excluded. Each prior block counts once. A
known positive dominates other ambiguous records; missing diagnoses or uncertain
POA/code format make otherwise negative histories unknown. Hospital diagnosis
sources capture hospital-based care only, not all outpatient injuries.

## Available data and optional outpatient sources

ED hospitalization uses `clif_hospitalization.parquet`; injury/fracture also uses
`clif_hospital_diagnosis.parquet` in the CLIF source directory. These sources must contain historical encounters. Overrides:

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
| `event_type` | Required source domain: `vaccination` (or `non_respiratory_vaccination`), `preventive_visit`, or `screening_colonoscopy` |
| `event_dttm` | Required column: actual administration/service timestamp, UTC |
| `status` | Required: actual `given`, `administered`, `completed` or `performed`; orders/refusals/cancellations do not qualify |
| `screening_intent` | For colonoscopy: explicit TRUE/FALSE; missing intent is unknown unless a screening-specific HCPCS code establishes intent |
| `code_system`, `code` | Supporting product/procedure codes; recognized CVX codes can establish vaccine identity; HCPCS G0105/G0121 establish screening intent, not completion |
| `vaccine_group` | Controlled vaccine identity when CVX is unavailable: `hepa`, `hepb`, `hepa_hepb`, `hpv`, `zoster` (documented equivalents listed below) |
| `recorded_dttm` | Optional documentation timestamp; if present it must precede index admission |
| `hospitalization_id` | Optional linkage; selected index-encounter IDs are excluded |
| `source` | Optional provenance for audit |

`event_type` is assigned during a reviewed source export: do not label a diagnostic
colonoscopy or routine diagnostic office visit as preventive care. Preserve actual
event dates rather than retrospective documentation dates. Use UTC timestamps.
A completed colonoscopy needs explicit `screening_intent=TRUE` or HCPCS G0105/G0121;
a referral, screening diagnosis or scheduled procedure alone never counts.

### Non-pneumonia-related vaccination: operational definition

Use a conservative **allowlist**, not an assumption that every non-pneumococcal
vaccine is unrelated. Qualifying vaccine families are hepatitis A, hepatitis B,
combined hepatitis A/B, HPV and zoster/shingles. Their CVX allowlist is:
`08,31,42,43,44,45,52,62,83,84,85,104,118,121,137,165,169,187,188,189,193,220`.
Respiratory-antigen combinations such as DTaP-HepB-IPV are not included even though
they contain HepB. Product/group classifications are audited.

Alternatively use reviewed `vaccine_group` values: `hepa`/`hepatitis_a`,
`hepb`/`hepatitis_b`, `hepa_hepb`/`hepatitis_a_b`, `hpv`, or
`zoster`/`shingles`. Pneumococcal, influenza, COVID-19, RSV, Hib, pertussis-containing
and other respiratory-target vaccine groups do not qualify. The allowlist also
leaves other unreviewed vaccine products out; unknown identity is **unknown**, not
a confirmed negative. Conflicting CVX and vaccine-group information is unknown.
This is a prespecified conservative product selection, not proof that an included
vaccine has no indirect relationship to pneumonia or care-seeking.

A positive vaccine NCO requires actual given/administered/completed status AND
in-scope product identity. A vaccine order, refusal, unspecified immunization or
Z23 encounter code alone is insufficient. Existing vaccination exports lacking
both a recognized CVX code and reviewed vaccine group need additional identity
information; they are not silently accepted as non-respiratory vaccines.

Coverage columns: `patient_id`, `event_type`, `coverage_start`, `coverage_end`,
`complete_capture`. Each row must independently cover the patient's entire
lookback and end at/after index admission, with `complete_capture=TRUE`.
`patient_id="*"` explicitly asserts coverage for the whole primary cohort for
that domain; use it only when justified. Do not create coverage from the first
observed event. Gaps between coverage intervals are never silently bridged.
A patient's absence from an outpatient table does not establish non-use.
For `preventive_care`, a known negative requires coverage for **both**
`preventive_visit` and `screening_colonoscopy`, or an explicit `preventive_care`
coverage declaration encompassing both. A known positive in either subdomain
remains positive, but calibration requires full combined coverage. For restricted
vaccination, complete `vaccination` coverage covers the restricted endpoint;
an explicit `non_respiratory_vaccination` coverage declaration is also accepted.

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
NCO_CANDIDATES=ed_hospitalization,injury_fracture,preventive_care,non_respiratory_vaccination \
  Rscript NCO/09_historical_nco_panel.R /path/to/run /path/to/clif
```

The default includes all four current NCOs, with no pneumonia-hospitalization row. Every run's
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
- [CDC CVX-to-vaccine-group mapping](https://www2a.cdc.gov/vaccines/iis/iisstandards/downloads/vax2vg_list.pdf): identity mapping used for the conservative CVX allowlist (reviewed 2026-12-14).
- [CDC immunization data](https://www.cdc.gov/iis/core-data-elements/immunizations.html): vaccine event/CVX information.
- [CMS screening colonoscopy codes](https://www.cms.gov/files/document/r13295cp.pdf): G0105/G0121 distinguish screening intent.
- [CMS preventive visits](https://www.cms.gov/outreach-and-education/outreach/cmsnewmedia/preventive): preventive physical versus annual wellness services.
