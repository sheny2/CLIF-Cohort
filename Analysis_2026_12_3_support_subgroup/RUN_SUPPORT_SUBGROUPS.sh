#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
BASE_RUN="${1:-}"
if [[ -z "$BASE_RUN" ]]; then
 for complete in "$ROOT"/results/run_*/aggregate/analysis/COMPLETE.txt; do
  [[ -f "$complete" ]] || continue
  BASE_RUN="${complete%/aggregate/analysis/COMPLETE.txt}"
 done
fi
if [[ -z "$BASE_RUN" || ! -f "$BASE_RUN/aggregate/analysis/COMPLETE.txt" ]]; then
 echo "Supply a completed December 2 run: bash RUN_SUPPORT_SUBGROUPS.sh /path/to/run" >&2
 exit 1
fi
BASE_RUN="$(cd "$BASE_RUN" && pwd)"
export CLIF_DATA_DIR="${2:-${CLIF_DATA_DIR:-/projects/emulate_icu/rclif_2_1}}"
export R_DATATABLE_NUM_THREADS=1
export RUN_LOCAL_META="${RUN_LOCAL_META:-1}"
export SUMMARY_SMALL_CELL_THRESHOLD="${SUMMARY_SMALL_CELL_THRESHOLD:-1}"
read -r TREATMENT_GRACE_HOURS CUTOFF TARGET_STEROID < <(Rscript - "$BASE_RUN" <<'RS'
a <- commandArgs(TRUE)
d <- readRDS(file.path(a[1],"sensitive","analysis","analysis_design.rds"))
if(!identical(d$confounder_specification,"Analysis_2026_12_2")) stop("Rerun the overall pipeline with December 2 confounders before running subgroups")
if (!is.null(d$support_subgroup) && d$support_subgroup != "all") stop("Supply the overall run, not a subgroup")
stopifnot(length(d$grace_hours)==1,length(d$data_cutoff)==1)
if(!identical(d$analysis_version,"Analysis_2026_12_3_support_subgroup") || !identical(d$target_drug,"all")) stop("Use a completed overall run from this support-subgroup folder")
cat(d$grace_hours,d$data_cutoff,d$target_drug,"\n")
RS
)
export TREATMENT_GRACE_HOURS TARGET_STEROID
COHORT="$BASE_RUN/sensitive/cohort"
TREATMENT="$BASE_RUN/sensitive/steroid_treatment"
test -f "$COHORT/adult_pneumonia_cohort.parquet"
test -f "$COHORT/adult_pneumonia_hospitalization_crosswalk.parquet"
test -f "$TREATMENT/qualifying_steroid_administrations.parquet"
OUT_ROOT="$BASE_RUN/support_subgroups_$(date +%Y%m%d_%H%M%S)_$$"
mkdir -p "$OUT_ROOT"
printf 'Source run: %s\nGrace hours: %s\nCutoff: %s\nData: %s\n' "$BASE_RUN" "$TREATMENT_GRACE_HOURS" "$CUTOFF" "$CLIF_DATA_DIR" > "$OUT_ROOT/settings.txt"
for SUPPORT_SUBGROUP in imv nippv high_flow_nc; do
 export SUPPORT_SUBGROUP
 OUT="$OUT_ROOT/$SUPPORT_SUBGROUP"
 mkdir -p "$OUT/logs"
 echo "Running $SUPPORT_SUBGROUP"
 Rscript "$ROOT/07_prepare_and_run_five_methods.R" "$CLIF_DATA_DIR" "$COHORT" "$TREATMENT" "$OUT" "$CUTOFF" 2>&1 | tee "$OUT/logs/07.log"
 if [[ "${RUN_LOCAL_META:-0}" == "1" ]]; then
  Rscript "$ROOT/08_local_ccw_meta_analysis.R" "$OUT" 2>&1 | tee "$OUT/logs/08.log"
 fi
done
Rscript - "$OUT_ROOT" <<'RS'
root <- commandArgs(TRUE)[1]
all <- lapply(c("imv","nippv","high_flow_nc"),function(g) {
 x <- read.csv(file.path(root,g,"aggregate","analysis","five_method_results.csv"))
 x$support_subgroup <- g
 x
})
write.csv(do.call(rbind,all),file.path(root,"subgroup_five_method_results.csv"),row.names=FALSE)
suppressPackageStartupMessages(library(ggplot2))
forest <- do.call(rbind,all)
forest <- forest[forest$method_key=="fed_ccw",]
forest$group <- factor(forest$support_subgroup,levels=c("imv","nippv","high_flow_nc"),labels=c("IMV","NIPPV","HFNO"))
p <- ggplot(forest,aes(100*risk_difference,group))+
 geom_vline(xintercept=0,linetype="dashed",color="grey45")+
 geom_errorbar(aes(xmin=100*risk_difference_lower,xmax=100*risk_difference_upper),orientation="y",width=.15,na.rm=TRUE)+
 geom_point(size=2.5,color="#7A3E9D",na.rm=TRUE)+
 labs(title="Early glucocorticoid initiation by baseline respiratory support",
 subtitle="Federated CCW; in-hospital death or hospice discharge by day 28; 95% confidence intervals",
 x="Risk difference (percentage points)",y=NULL)+
 theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank())
ggsave(file.path(root,"subgroup_ccw_rd_forest.png"),p,width=10,height=4,dpi=250)

audit <- lapply(c("imv","nippv","high_flow_nc"),function(g) {
 path <- file.path(root,g,"aggregate","analysis")
 fit <- read.csv(file.path(path,"weight_model_fit_diagnostics.csv"))
 ess <- read.csv(file.path(path,"ccw_pooled_ess_by_interval.csv"))
 d <- readRDS(file.path(root,g,"sensitive","analysis","analysis_design.rds"))
 z <- ess[ess$interval==d$tau_intervals+1 & ess$version=="clipped",]
 z$support_subgroup <- g
 z$nonconverged_initiation_models <- sum(fit$component=="initiation_denominator" & !fit$converged)
 if(any(z$ess_fraction<.1) || any(z$nonconverged_initiation_models>0))
  warning(g,": poor ESS or nonconverged initiation model; inspect diagnostics before interpreting estimates")
 z
})
write.csv(do.call(rbind,audit),file.path(root,"subgroup_diagnostic_summary.csv"),row.names=FALSE)
if(Sys.getenv("RUN_LOCAL_META","1")=="1") {
 six <- lapply(c("imv","nippv","high_flow_nc"),function(g) {
  x<-read.csv(file.path(root,g,"aggregate","local_ccw_meta","six_method_results.csv"))
  x$support_subgroup<-g;x
 })
 write.csv(do.call(rbind,six),file.path(root,"subgroup_six_method_results.csv"),row.names=FALSE)
}
RS
printf 'Complete. Results: %s\n' "$OUT_ROOT"
