#!/usr/bin/env bash
# Run the primary cohort and the POA COVID-excluded sensitivity independently.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
for policy in include exclude; do
  COVID_POLICY="$policy" bash "$ROOT/RUN_PIPELINE_COMMANDS.txt"
done
