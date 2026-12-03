#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CLIF_DATA_DIR="${CLIF_DATA_DIR:-/projects/emulate_icu/rclif_2_1}"
parent="$PWD/results/prespecified_$(date +%Y%m%d_%H%M%S)"
for scenario in primary hydro_shock full_lookback unspecified_rf severity imv nippv high_flow_nc; do
 export HYDRO_SHOCK_SENSITIVITY=0 FULL_LOOKBACK_ONLY=0 INCLUDE_J969=0 SEVERITY_SENSITIVITY=0 SUPPORT_SUBGROUP=all
 case "$scenario" in
 hydro_shock) export HYDRO_SHOCK_SENSITIVITY=1;;
 full_lookback) export FULL_LOOKBACK_ONLY=1;;
 unspecified_rf) export INCLUDE_J969=1;;
 severity) export SEVERITY_SENSITIVITY=1;;
 imv|nippv|high_flow_nc) export SUPPORT_SUBGROUP="$scenario";;
 esac
 export RUN_ROOT_OVERRIDE="$parent/$scenario"
 bash RUN_PIPELINE_COMMANDS.txt
 done
