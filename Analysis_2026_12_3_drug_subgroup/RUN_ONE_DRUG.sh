#!/usr/bin/env bash
# Reuse shared 01--03; run 04--08 for one target drug.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
BASE_RUN="${1:?Supply shared run root}"
export TARGET_STEROID="${2:?Supply target drug}"
case "$TARGET_STEROID" in dexamethasone|hydrocortisone|prednisone|methylprednisolone|prednisolone) ;; *) echo 'Invalid drug' >&2; exit 1;; esac
export SUPPORT_SUBGROUP=all
export CLIF_DATA_DIR="${CLIF_DATA_DIR:-/projects/emulate_icu/rclif_2_1}"
export TREATMENT_GRACE_HOURS="${TREATMENT_GRACE_HOURS:-24}"
export CLIF_DATA_CUTOFF_DATE="${CLIF_DATA_CUTOFF_DATE:-2026-10-31}"
export R_DATATABLE_NUM_THREADS=1 SUMMARY_SMALL_CELL_THRESHOLD=1
OUT="$BASE_RUN/drug_subgroups/$TARGET_STEROID"
mkdir -p "$OUT/logs"
# Invalidate previous completion markers before a retry; old estimates cannot
# be included in combined results if the new attempt fails.
rm -f "$OUT/aggregate/analysis/COMPLETE.txt" "$OUT/aggregate/local_ccw_meta/COMPLETE.txt"
printf 'target_drug,status\n%s,failed before preflight\n' "$TARGET_STEROID" > "$OUT/drug_status.csv"
TREAT="$OUT/sensitive/steroid_treatment"
Rscript "$ROOT/04_define_steroid_treatment.R" "$BASE_RUN/sensitive/steroid_candidates" "$BASE_RUN/sensitive/cohort" "$TREAT" "$TREATMENT_GRACE_HOURS" 2>&1 | tee "$OUT/logs/04.log"
# Sparse/absent drugs are reported explicitly, rather than inventing estimates.
Rscript - "$TREAT" <<'RS'
suppressPackageStartupMessages({library(arrow);library(data.table)})
p <- commandArgs(TRUE)[1]
x <- as.data.table(read_parquet(file.path(p,'steroid_treatment_assignment.parquet')))
n <- sum(x$treated_within_grace==1L)
ok <- n>=5 && nrow(x)-n>=5
fwrite(data.table(target_drug=Sys.getenv('TARGET_STEROID'),patients=nrow(x),early_assignment=n,
 status=if(ok)'ready' else 'skipped: fewer than 5 patients in an observed treatment group'),file.path(dirname(dirname(p)),'drug_status.csv'))
RS
drug_status=$(Rscript - "$OUT/drug_status.csv" <<'RS'
x<-read.csv(commandArgs(TRUE)[1]);cat(x$status)
RS
)
if [[ "$drug_status" != "ready" ]]; then
 echo "Skipped sparse $TARGET_STEROID; see drug_status.csv"; exit 0
fi
Rscript "$ROOT/05_cohort_summary_eda.R" "$CLIF_DATA_DIR" "$BASE_RUN/sensitive/cohort" "$TREAT" "$OUT/aggregate/eda" 1 "$CLIF_DATA_CUTOFF_DATE" "$OUT/sensitive/eda_preparation" 2>&1 | tee "$OUT/logs/05.log"
Rscript "$ROOT/07_prepare_and_run_five_methods.R" "$CLIF_DATA_DIR" "$BASE_RUN/sensitive/cohort" "$TREAT" "$OUT" "$CLIF_DATA_CUTOFF_DATE" 2>&1 | tee "$OUT/logs/07.log"
Rscript "$ROOT/08_local_ccw_meta_analysis.R" "$OUT" 2>&1 | tee "$OUT/logs/08.log"
