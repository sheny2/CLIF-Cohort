#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
export CLIF_DATA_DIR="${CLIF_DATA_DIR:-/projects/emulate_icu/rclif_2_1}"
if [[ ! -f "$CLIF_DATA_DIR/clif_patient.parquet" ]]; then
  echo "Clinical inputs unavailable: $CLIF_DATA_DIR/clif_patient.parquet. Run on the clinical server or set CLIF_DATA_DIR." >&2
  exit 2
fi
export RUN_NCO=1
exec bash "$ROOT/RUN_PIPELINE_COMMANDS.txt"
