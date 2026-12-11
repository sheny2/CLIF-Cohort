#!/usr/bin/env Rscript
# Usage: Rscript NCO/09_prior_steroid_nco.R RUN_ROOT [CLIF_DATA_DIR]
suppressPackageStartupMessages({library(arrow);library(data.table);library(dplyr);library(ggplot2)})
setDTthreads(1L)
args <- commandArgs(TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE))))
for(f in c("06_generalized_five_methods.R","hospital_block_helpers.R","paper_plot_helpers.R","NCO/nco_helpers.R")) source(file.path(root,f))
if(!length(args)) stop("Supply a completed RUN_ROOT")
run <- normalizePath(args[1]); data_dir <- if(length(args)>1) args[2] else Sys.getenv("CLIF_DATA_DIR","/projects/emulate_icu/rclif_2_1")
hp <- Sys.getenv("NCO_HOSPITALIZATION_PATH",file.path(data_dir,"clif_hospitalization.parquet"))
ap <- Sys.getenv("NCO_MEDICATION_PATH",file.path(data_dir,"clif_medication_admin_intermittent.parquet"))
out <- file.path(run,"aggregate","NCO"); sensitive <- file.path(run,"sensitive","NCO")
figures <- file.path(out,"figures")
for(p in c(out,sensitive,figures)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,c("COMPLETE.txt","calibrated_vs_uncalibrated.csv","weighted_nco_by_grace_interval.csv","primary_population_comparison.csv","nco_run_configuration.csv")))
# A rerun that becomes nonestimable must not retain an older success figure.
stems <- c("nco_prevalence","nco_recency","calibrated_vs_uncalibrated","bias_transport_sensitivity","nco_weighted_association")
unlink(file.path(figures,c(outer(stems,c("png","pdf"),paste,sep="."),"figure_notes.csv")))
write <- function(x,f) {
  if(any(c("patient_id","hospitalization_id","hospital_block_id","uid",".uid") %in% names(x))) stop("Identifier in aggregate NCO output")
  fwrite(x,file.path(out,f),na="")
}
if(!file.exists(file.path(run,"aggregate","analysis","COMPLETE.txt"))) stop("Run 07 first")
inp <- file.path(run,"sensitive","analysis")
cohort <- as.data.table(read_parquet(file.path(inp,"pneumonia_ccw_cohort.parquet")))
cw <- as.data.table(read_parquet(file.path(inp,"sampled_hospital_block_crosswalk.parquet")))
design <- readRDS(file.path(inp,"analysis_design.rds"))
if(!identical(design$analysis_version,"Analysis_2026_12_9_hydrocortisone")) stop("Use a December 9 run")
if(!file.exists(hp)||!file.exists(ap)) stop("Historical hospitalization and medication-administration sources are required")
hds <- open_dataset(hp); ads <- open_dataset(ap)
hc <- c("patient_id","hospitalization_id","admission_dttm","discharge_dttm")
ac <- c("hospitalization_id","admin_dttm","med_category","med_route_category","mar_action_category","med_dose")
if(!all(hc %in% hds$schema$names)||!all(ac %in% ads$schema$names)) stop("Historical CLIF source lacks required columns")
# Source-wide date spans, before filtering to cohort patients. File modification
# dates and each patient's first observed encounter do not establish coverage.
hspan <- hds |> summarise(first=min(admission_dttm,na.rm=TRUE),last=max(discharge_dttm,na.rm=TRUE)) |> collect()
aspan <- ads |> summarise(first=min(admin_dttm,na.rm=TRUE),last=max(admin_dttm,na.rm=TRUE)) |> collect()
observed_start <- max(as.POSIXct(hspan$first,tz="UTC"),as.POSIXct(aspan$first,tz="UTC"))
observed_end <- min(as.POSIXct(hspan$last,tz="UTC"),as.POSIXct(aspan$last,tz="UTC"))
verified_text <- Sys.getenv("NCO_COVERAGE_START_DATE","")
verified <- nzchar(verified_text)
coverage_start <- if(verified) as.POSIXct(paste0(as.Date(verified_text)," 00:00:00"),tz="UTC") else observed_start
if(!is.finite(as.numeric(coverage_start))||!is.finite(as.numeric(observed_end))) stop("Invalid history coverage dates")
coverage_label <- if(verified) "User-verified start for hospitalization and medication-administration capture; within-system only" else "Empirical extract date bounds; capture completeness unverified"
write(data.table(source=c("hospitalization","medication_admin_intermittent","NCO window support"),
  first=c(as.character(hspan$first),as.character(aspan$first),as.character(coverage_start)),
  last=c(as.character(hspan$last),as.character(aspan$last),as.character(observed_end)),
  coverage_basis=coverage_label),"source_date_coverage.csv")
ids <- as.character(cohort$patient_id)
hosp <- hds |> filter(.data$patient_id %in% ids) |> select(all_of(hc)) |> collect() |> as.data.table()
hids <- as.character(hosp$hospitalization_id)
medication <- ads |> filter(.data$hospitalization_id %in% hids) |> select(all_of(c(ac,intersect("med_group",ads$schema$names)))) |> collect() |> as.data.table()
history <- build_prior_steroid_nco(cohort,cw,hosp,medication,coverage_start,observed_end)
c <- history$cohort
write(history$audit,"history_linkage_audit.csv");write(history$mapping,"historical_steroid_administration_mapping.csv")
write_parquet(c,file.path(sensitive,"prior_steroid_cohort.parquet"))
write_parquet(history$steroid_administrations,file.path(sensitive,"prior_steroid_entries.parquet"))
write_parquet(history$history,file.path(sensitive,"historical_blocks.parquet"))
c[, observed_group := ifelse(A_tau==1,"Early hydrocortisone","Later or no hydrocortisone")]
availability <- c[,.(patients=.N,full_source_window=sum(full_source_window),
  unknown_history=sum(is.na(prior_steroid)),observed_prior_steroid=sum(prior_steroid==1,na.rm=TRUE),
  calibration_eligible=sum(nco_eligible)),by=.(site,observed_group)]
availability[,coverage_basis:=coverage_label];write(availability,"nco_availability_by_site_and_group.csv")
eda <- rbindlist(lapply(c("all_recorded","full_source_window"),function(scope) {
  z <- if(scope=="full_source_window") c[nco_eligible==TRUE] else c[!is.na(prior_steroid)]
  z[,.(scope=scope,patients=.N,prior_steroid=sum(prior_steroid),prevalence=mean(prior_steroid),
        recurrent_steroid=sum(prior_steroid_blocks>=2)),by=.(site,observed_group)]
}))
write(eda,"nco_prevalence_by_site_and_group.csv")
recency <- c[nco_eligible & prior_steroid==1,.(patients=.N),by=.(site,observed_group,
  recency=cut(days_since_last_steroid,c(0,30,90,180,365),include.lowest=TRUE,right=TRUE))]
write(recency,"nco_recency_counts.csv")
p <- ggplot(eda[scope=="full_source_window"],aes(site,100*prevalence,fill=observed_group))+
  geom_col(position="dodge")+theme_minimal()+labs(title="Prior-year systemic corticosteroid administration",x="Hospital",y="Recorded prevalence (%)",fill="Observed group")
ggsave(file.path(figures,"nco_prevalence.png"),p,width=10,height=6,dpi=220)
if(nrow(recency)) {
  p <- ggplot(recency,aes(recency,patients,fill=observed_group))+geom_col(position="dodge")+
    facet_wrap(~site)+theme_minimal()+labs(title="Time since prior systemic corticosteroid administration",x="Days before index admission",y="Patients",fill="Observed group")
  ggsave(file.path(figures,"nco_recency.png"),p,width=11,height=7,dpi=220)
}
saved <- readRDS(file.path(inp,"weight_diagnostics_patient_level.rds"));cfg <- saved$config
long <- as.data.frame(read_parquet(file.path(inp,"pneumonia_ccw_long.parquet")))
prepared <- g6_prepare_data(long,"site","hospital_block_id","m","event_m","censor_m","init_m",NULL,cfg$baseline,cfg$tv,cfg$horizon,cfg$lag_initial)$data
map <- unique(as.data.table(prepared)[,.(uid=as.character(.uid),hospital_block_id=as.character(.id))])
map <- merge(map,c[,.(hospital_block_id,prior_steroid,nco_eligible)],by="hospital_block_id")
components <- saved$site_components
if(!all(unlist(lapply(components,`[[`,"uid")) %in% map$uid)) stop("Saved component IDs do not match NCO cohort")
# Retain the original nuisance fits, common numerator and clipping cutoffs;
# subset the risk sets for both the primary outcome and NCO to the same people.
restricted <- lapply(components,function(x) {
  eligible <- map$nco_eligible[match(x$uid,map$uid)]
  for(v in c("R1","R0","D1","D0")) x[[v]] <- x[[v]] & eligible
  x
})
stats <- lapply(restricted,g6_local_stats);fit <- g6_central_ccw(stats)
rw1 <- Reduce(`+`,lapply(stats,`[[`,"rw1"));rw0 <- Reduce(`+`,lapply(stats,`[[`,"rw0"))
supported <- sum(c$nco_eligible)>0 && all(rw1>0 | head(fit$S1,-1)<=1e-8) && all(rw0>0 | head(fit$S0,-1)<=1e-8)
arms <- rbindlist(lapply(restricted,function(x) {
  rows <- map[match(x$uid,map$uid)]
  rows[, primary_if := primary_log_rr_influence(x,fit,rw1,rw0)]
  rows
}))
minimum <- as.integer(Sys.getenv("NCO_MIN_CELL_N","10"))
if(!is.finite(minimum)||minimum<2L) stop("NCO_MIN_CELL_N must be at least 2")
write(data.table(parameter=c("nco_endpoint","minimum_cell_count","grace_intervals","source_hospitalization","source_medication"),
  value=c("prior_year_systemic_steroid",as.character(minimum),as.character(cfg$tau),hp,ap)),"nco_run_configuration.csv")
contrasts <- list();final <- NULL
for(m in seq_len(cfg$tau)) for(version in c("raw","clipped")) {
  w1 <- unlist(lapply(restricted,function(x)(if(version=="raw")x$raw_W1[,m] else x$W1[,m])*x$R1[,m]),use.names=FALSE)
  w0 <- unlist(lapply(restricted,function(x)(if(version=="raw")x$raw_W0[,m] else x$W0[,m])*x$R0[,m]),use.names=FALSE)
  z <- nco_contrast(arms$prior_steroid,w1,w0,minimum)
  contrasts[[length(contrasts)+1L]] <- cbind(data.table(interval=m,hours=m*design$step_hours,version=version),z$summary)
  if(m==cfg$tau && version=="clipped") final <- z
}
contrasts <- rbindlist(contrasts,fill=TRUE);write(contrasts,"weighted_nco_by_grace_interval.csv")
comparison <- if(supported) paired_calibration(log(fit$RR),arms$primary_if,final) else data.table(status="Calibration unavailable: unsupported primary risk sets in history subset")
comparison[,`:=`(coverage_basis=coverage_label,eligible_patients=sum(c$nco_eligible))]
nuisance_converged <- all(vapply(components,function(x)all(vapply(
  list(x$initiation_fit,x$censoring_fit),function(f)!inherits(f$model,"glm")||isTRUE(f$model$converged),logical(1))),logical(1)))
comparison[,nuisance_converged:=nuisance_converged]
if(!nuisance_converged) comparison[,status:=paste(status,"Nonconverged primary nuisance fit; provisional only.")]
write(comparison,"calibrated_vs_uncalibrated.csv")
main <- fread(file.path(run,"aggregate","analysis","five_method_results.csv"))[method_key=="fed_ccw"]
write(data.table(population=c("Full primary cohort","NCO history-supported subset"),patients=c(nrow(c),sum(c$nco_eligible)),
  risk_ratio=c(main$risk_ratio,fit$RR),lower=c(main$risk_ratio_lower,fit$CI_RR[1]),upper=c(main$risk_ratio_upper,fit$CI_RR[2])),"primary_population_comparison.csv")
if("lambda" %in% names(comparison)) {
  p <- ggplot(comparison[lambda %in% c(0,1)],aes(risk_ratio,method))+
    geom_vline(xintercept=1,linetype=3)+geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",width=.12)+
    geom_point(size=2.8)+scale_x_log10()+theme_minimal()+labs(title="Prior-systemic-steroid bias calibration",x="Risk ratio with 95% working interval",y=NULL)
  ggsave(file.path(figures,"calibrated_vs_uncalibrated.png"),p,width=9,height=4,dpi=240)
  p <- ggplot(comparison,aes(lambda,risk_ratio))+geom_hline(yintercept=1,linetype=3)+
    geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.15)+geom_line()+geom_point()+theme_minimal()+
    labs(title="Bias-transport sensitivity",x="Assumed bias-transport multiplier",y="Calibrated risk ratio")
  ggsave(file.path(figures,"bias_transport_sensitivity.png"),p,width=9,height=5,dpi=240)
}
plotdata <- contrasts[is.finite(prevalence_ratio)]
if(nrow(plotdata)) {
  p <- ggplot(plotdata,aes(hours,prevalence_ratio,color=version))+geom_hline(yintercept=1,linetype=3)+
    geom_errorbar(aes(ymin=pr_lower,ymax=pr_upper),width=.3)+geom_line()+geom_point()+theme_minimal()+
    labs(title="Weighted prior-systemic-steroid association during grace",x="Hours since time zero",y="Historical prevalence ratio",color="Weights")
  ggsave(file.path(figures,"nco_weighted_association.png"),p,width=9,height=5,dpi=220)
}
saveRDS(list(primary_fit=fit,patient_contributions=arms,final_nco=final,comparison=comparison),file.path(sensitive,"paired_calibration.rds"))
writeLines(c("NCO: at least one systemic corticosteroid administration in [index block admission -365 days, index block admission), in a distinct completed hospitalization block.",
  "Merge hospital encounters with <=6-hour gaps; exclude every index-connected block. Hospital admission need not begin within the year if steroid administration does.",
  "Systemic corticosteroids: hydrocortisone, methylprednisolone, dexamethasone, prednisone, prednisolone or betamethasone; given IV, enteral or IM; any positive dose. Fludrocortisone and local routes do not count. Missing administration details are audited.",
  "Known prior-steroid positives remain positive with other ambiguous records; uncertain observed negatives are missing. Missing source coverage is not coded as no prior systemic corticosteroid.",
  paste("Coverage:",coverage_label),
  "Default date support is the intersection of source-wide observed date spans; this avoids known left truncation but does not verify complete capture or outside-system utilization.",
  "Observed-group EDA is descriptive. NCO weights use original clone risk sets at the final grace interval; these condition on survival/adherence and can introduce selection associations.",
  "The primary comparison uses the same history-supported subset, unchanged nuisance fits and truncation cutoffs; full-primary results are reported separately.",
  "Calibration: logRR_cal=logRR_primary-lambda*logPR_NCO. Lambda=1 assumes identical primary log-RR bias and historical log-PR association; lambda=0 is uncalibrated.",
  "This assumption-dependent bias sensitivity analysis is not COCA identification, MNN empirical-null calibration, or a guarantee of confounding removal.",
  "Working variance sums squared (IF_primary-lambda*IF_NCO) across original patients, retaining shared-clone and primary-NCO covariance.",
  "Fitted nuisance models, numerator, truncation cutoffs and coverage selection are fixed for these working intervals. No calibrated RD/RMST is manufactured from a log-RR correction.",
  "Sparse or unsupported contrasts are exported with failure status; no continuity correction or silent method fallback.",
  "Method reference: Tchetgen Tchetgen (2014), https://pmc.ncbi.nlm.nih.gov/articles/PMC3927977/ (distinguishes bias equivalence from COCA)."),file.path(out,"METHOD_NOTES.txt"))
writeLines("NCO EDA/calibration workflow completed; inspect calibrated_vs_uncalibrated.csv status before using estimates.",file.path(out,"COMPLETE.txt"))
cat("NCO outputs:",out,"\n")
