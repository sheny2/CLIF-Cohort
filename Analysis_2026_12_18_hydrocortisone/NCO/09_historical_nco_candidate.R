#!/usr/bin/env Rscript
# Usage: Rscript NCO/09_historical_nco_candidate.R RUN_ROOT [CLIF_DATA_DIR]
suppressPackageStartupMessages({library(arrow);library(data.table);library(dplyr);library(ggplot2)})
setDTthreads(1L)
args <- commandArgs(TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE))))
for(f in c("06_generalized_five_methods.R","hospital_block_helpers.R","paper_plot_helpers.R","NCO/nco_helpers.R","NCO/diagnostic_helpers.R","pneumonia_icd_helpers.R")) source(file.path(root,f))
if(!length(args)) stop("Supply a completed RUN_ROOT")
run <- normalizePath(args[1]); data_dir <- if(length(args)>1) args[2] else Sys.getenv("CLIF_DATA_DIR","/projects/emulate_icu/rclif_2_1")
hp <- Sys.getenv("NCO_HOSPITALIZATION_PATH",file.path(data_dir,"clif_hospitalization.parquet"))
dp <- Sys.getenv("NCO_DIAGNOSIS_PATH",file.path(data_dir,"clif_hospital_diagnosis.parquet"))
rp <- Sys.getenv("NCO_RESPIRATORY_PATH",file.path(data_dir,"clif_respiratory_support.parquet"))
endpoint <- Sys.getenv("NCO_ENDPOINT","hospitalization")
registry <- nco_registry(); entry <- registry[match(Sys.getenv("NCO_ENDPOINT","hospitalization"),registry$endpoint)]
if(nrow(entry)!=1L || is.na(entry$endpoint))stop("Unknown NCO endpoint")
label <- entry$label
out <- file.path(run,"aggregate","nco_panel","candidates",endpoint)
sensitive <- file.path(run,"sensitive","nco_panel",endpoint)
figures <- file.path(out,"figures")
summaries <- file.path(out,"summaries"); diagnostics <- file.path(out,"diagnostics")
for(p in c(out,sensitive,figures,summaries,diagnostics)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,"COMPLETE.txt"))
unlink(file.path(sensitive,c("paired_calibration.rds","beta_nco_diagnostic.rds","prior_nco_cohort.parquet","prior_nco_admissions.parquet","historical_records.parquet")))
unlink(list.files(summaries,pattern="[.]csv$",full.names=TRUE))
unlink(list.files(diagnostics,pattern="[.]csv$",full.names=TRUE))
unlink(file.path(figures,c("beta_nco_diagnostic.png","beta_nco_diagnostic.pdf")))
# A rerun that becomes nonestimable must not retain an older success figure.
stems <- c("nco_prevalence","nco_recency","calibrated_vs_uncalibrated","bias_transport_sensitivity","nco_weighted_association")
unlink(file.path(figures,c(outer(stems,c("png","pdf"),paste,sep="."),"figure_notes.csv")))
write <- function(x,f) {
  if(any(c("patient_id","hospitalization_id","hospital_block_id","uid",".uid") %in% names(x))) stop("Identifier in aggregate NCO output")
  diagnostic_files <- c("source_date_coverage.csv","history_linkage_audit.csv","historical_code_mapping.csv",
    "nco_availability_by_site_and_group.csv","nco_run_configuration.csv","diagnostic_population.csv","diagnostic_weight_summary.csv")
  fwrite(x,file.path(if(f %in% diagnostic_files) diagnostics else summaries,f),na="")
}
if(!file.exists(file.path(run,"aggregate","analysis","COMPLETE.txt"))) stop("Run 07 first")
inp <- file.path(run,"sensitive","analysis")
cohort <- as.data.table(read_parquet(file.path(inp,"pneumonia_ccw_cohort.parquet")))
cw <- as.data.table(read_parquet(file.path(inp,"sampled_hospital_block_crosswalk.parquet")))
design <- readRDS(file.path(inp,"analysis_design.rds"))
if(!identical(design$analysis_version,"Analysis_2026_12_18_hydrocortisone")) stop("Use a December 18 run")
unavailable <- function(reason) {
 tests <- nco_beta_tests(NA_real_,NA_real_,reason);tests[,`:=`(status=reason,diagnostic_version="baseline_standardized_initiation_v1",eligible_patients=0L,coverage_basis="Source unavailable")];write(tests,"beta_nco_tests.csv")
 write(data.table(site=NA_character_,observed_group="All",patients=nrow(cohort),full_source_window=0L,
   unknown_history=nrow(cohort),observed_prior_nco=0L,diagnostic_eligible=0L,coverage_basis=reason),"nco_availability_by_site_and_group.csv")
 write(data.table(parameter=c("diagnostic_version","nco_endpoint","definition","lookback_days","minimum_gap_before_t0_hours","window_anchor","status"),value=c("baseline_standardized_initiation_v1",endpoint,entry$definition,"365","48","respiratory-failure T0",reason)),"nco_run_configuration.csv")
 paths <- c(hp,dp,rp)
 write(data.table(source=c("hospitalization","diagnosis","respiratory"),path=paths,available=file.exists(paths)),"source_date_coverage.csv")
 writeLines(reason,file.path(out,"COMPLETE.txt"));quit(status=0)
}
if(!file.exists(hp))unavailable("Unavailable: historical hospitalization source missing")
if(entry$source=="hospital_diagnosis" && !file.exists(dp))unavailable("Unavailable: historical diagnosis source missing")
if(entry$source=="respiratory_support" && !file.exists(rp))unavailable("Unavailable: historical respiratory-support source missing")
hds <- open_dataset(hp)
dds <- if(entry$source=="hospital_diagnosis")open_dataset(dp) else NULL
rds <- if(entry$source=="respiratory_support")open_dataset(rp) else NULL
hc <- c("patient_id","hospitalization_id","admission_dttm","discharge_dttm",if(endpoint=="ed_hospitalization")"admission_type_category")
dc <- c("hospitalization_id","diagnosis_code","diagnosis_code_format","poa_present")
rc <- c("hospitalization_id","recorded_dttm","device_category")
if(!all(hc %in% hds$schema$names))unavailable("Unavailable: hospitalization source lacks dates/IDs or admission origin")
if(!is.null(dds)&&!all(dc %in% dds$schema$names))stop("Historical diagnosis source lacks required columns")
if(!is.null(rds)&&!all(rc %in% rds$schema$names))stop("Historical respiratory source lacks required columns")
hspan <- hds |> summarise(first=min(admission_dttm,na.rm=TRUE),last=max(discharge_dttm,na.rm=TRUE)) |> collect()
span <- data.table(source="hospitalization",first=as.POSIXct(hspan$first,tz="UTC"),last=as.POSIXct(hspan$last,tz="UTC"))
if(!is.null(rds)) {
 rs <- rds |> summarise(first=min(recorded_dttm,na.rm=TRUE),last=max(recorded_dttm,na.rm=TRUE)) |> collect()
 span <- rbind(span,data.table(source="respiratory",first=as.POSIXct(rs$first,tz="UTC"),last=as.POSIXct(rs$last,tz="UTC")))
}
verified_text <- Sys.getenv("NCO_COVERAGE_START_DATE","");verified <- nzchar(verified_text)
coverage_start <- if(verified)as.POSIXct(paste0(as.Date(verified_text)," 00:00:00"),tz="UTC") else max(span$first)
observed_end <- min(span$last)
if(!is.finite(as.numeric(coverage_start))||!is.finite(as.numeric(observed_end)))stop("Invalid history coverage dates")
coverage_label <- if(verified)"User-verified start for required historical sources; within-system only" else
 "Empirical source date bounds only; capture completeness unverified"
span <- rbind(span,data.table(source="NCO window support",first=coverage_start,last=observed_end))
span[,coverage_basis:=coverage_label]
write(span,"source_date_coverage.csv")
ids <- as.character(cohort$patient_id)
hosp <- hds |> filter(.data$patient_id %in% ids) |> select(all_of(hc)) |> collect() |> as.data.table()
hids <- as.character(hosp$hospitalization_id)
diagnosis <- if(!is.null(dds))dds |> filter(.data$hospitalization_id %in% hids) |> select(all_of(dc)) |> collect() |> as.data.table() else NULL
respiratory <- if(!is.null(rds))rds |> filter(.data$hospitalization_id %in% hids) |> select(all_of(rc)) |> collect() |> as.data.table() else NULL
history <- build_historical_nco(cohort,cw,hosp,diagnosis,respiratory,coverage_start,observed_end,endpoint)
c <- history$cohort
write(history$audit,"history_linkage_audit.csv");write(history$mapping,"historical_code_mapping.csv")
write_parquet(c,file.path(sensitive,"prior_nco_cohort.parquet"))
write_parquet(history$nco_admissions,file.path(sensitive,"prior_nco_admissions.parquet"))
write_parquet(history$history,file.path(sensitive,"historical_records.parquet"))
c[, observed_group := ifelse(A_tau==1,"Early hydrocortisone","Later or no hydrocortisone")]
availability <- c[,.(patients=.N,full_source_window=sum(full_source_window),
  unknown_history=sum(is.na(prior_nco)),observed_prior_nco=sum(prior_nco==1,na.rm=TRUE),
  diagnostic_eligible=sum(nco_eligible)),by=.(site,observed_group)]
availability[,coverage_basis:=coverage_label];write(availability,"nco_availability_by_site_and_group.csv")
eda <- rbindlist(lapply(c("all_recorded","full_source_window"),function(scope) {
  z <- if(scope=="full_source_window") c[nco_eligible==TRUE] else c[!is.na(prior_nco)]
  z[,.(scope=scope,patients=.N,prior_nco=sum(prior_nco),prevalence=mean(prior_nco),
        recurrent_nco=sum(prior_nco_blocks>=2)),by=.(site,observed_group)]
}))
write(eda,"nco_prevalence_by_site_and_group.csv")
recency <- c[nco_eligible & prior_nco==1,.(patients=.N),by=.(site,observed_group,
  recency=cut(days_since_last_nco,c(0,30,90,180,365),include.lowest=TRUE,right=TRUE))]
write(recency,"nco_recency_counts.csv")
p <- ggplot(eda[scope=="full_source_window"],aes(site,100*prevalence,fill=observed_group))+
  geom_col(position="dodge")+theme_minimal()+labs(title=paste("Previous",label),x="Hospital",y="Recorded prevalence (%)",fill="Observed group")
ggsave(file.path(figures,"nco_prevalence.png"),p,width=10,height=6,dpi=220)
if(nrow(recency)) {
  p <- ggplot(recency,aes(recency,patients,fill=observed_group))+geom_col(position="dodge")+
    facet_wrap(~site)+theme_minimal()+labs(title=paste("Recency:",label),x="Days before respiratory-failure T0",y="Patients",fill="Observed group")
  ggsave(file.path(figures,"nco_recency.png"),p,width=11,height=7,dpi=220)
}
cache_path <- Sys.getenv("NCO_DIAGNOSTIC_CACHE",file.path(run,"sensitive","nco_panel","diagnostic_cache.rds"))
if(!file.exists(cache_path))stop("Run NCO/09_historical_nco_panel.R to construct shared baseline diagnostic weights")
cache <- readRDS(cache_path)
if(!identical(cache$version,"baseline_standardized_initiation_v1"))stop("Obsolete NCO diagnostic cache")
cfg <- list(tau=cache$tau)
dds <- if(entry$source=="hospital_diagnosis")TRUE else NULL
rds <- if(entry$source=="respiratory_support")TRUE else NULL
minimum <- as.integer(Sys.getenv("NCO_MIN_CELL_N","10"))
if(!is.finite(minimum)||minimum<2L) stop("NCO_MIN_CELL_N must be at least 2")
write(data.table(parameter=c("diagnostic_version","nco_endpoint","definition","lookback_days","minimum_gap_before_t0_hours","cutoff_rule","minimum_cell_count","grace_intervals",
  "source_hospitalization","source_diagnosis","source_respiratory"),
 value=c("baseline_standardized_initiation_v1",endpoint,entry$definition,"365","48","block discharge and qualifying evidence <= respiratory-failure T0 - 48h",
   as.character(minimum),as.character(cfg$tau),hp,if(!is.null(dds))dp else "",if(!is.null(rds))rp else "")),"nco_run_configuration.csv")

result <- nco_evaluate_diagnostic(cache,c,minimum)
tests <- result$tests
tests[,`:=`(coverage_basis=coverage_label,eligible_patients=sum(c$nco_eligible),
 diagnostic_version=cache$version)]
write(tests,"beta_nco_tests.csv")
association <- copy(result$point$summary)
# Only the log-PR diagnostic receives bootstrap inference.
association[,se_difference:=NULL]
association[,`:=`(se_log_pr=tests$se_beta[1],pr_lower=tests$lower95[1],pr_upper=tests$upper95[1],status=tests$status[1],inference_status=tests$status[1])]
write(association,"baseline_standardized_nco_association.csv")
write(result$audit,"diagnostic_population.csv")
keep <- result$eligible
weight_summary <- rbindlist(lapply(c("w1","w0"),function(arm) {
 w <- cache[[arm]][keep]
 data.table(arm=arm,patients=length(w),minimum=if(length(w))min(w) else NA_real_,
  median=if(length(w))median(w) else NA_real_,p99=if(length(w))as.numeric(quantile(w,.99)) else NA_real_,
  maximum=if(length(w))max(w) else NA_real_,ess=if(sum(w)>0)sum(w)^2/sum(w^2) else NA_real_,
  observed_decision_fraction=if(any(keep))mean(cache$active[keep]/cache$tau) else NA_real_)
}))
write(weight_summary,"diagnostic_weight_summary.csv")
# Retire survival-risk-set bias subtraction; a model diagnostic is not a
# transportable estimate of bias in the primary mortality effect.
row <- tests[primary_margin==TRUE & is.finite(lower90)]
if(nrow(row)) {
 p <- ggplot(row,aes(prevalence_ratio,"Historical NCO"))+geom_rect(aes(xmin=equivalence_lower,xmax=equivalence_upper,ymin=-Inf,ymax=Inf),fill="#dce9df",alpha=.6)+
  geom_vline(xintercept=1,linetype=3)+geom_errorbar(aes(xmin=lower95,xmax=upper95),orientation="y",width=.12,color="grey60")+
  geom_errorbar(aes(xmin=lower90,xmax=upper90),orientation="y",width=.06,linewidth=1)+geom_point(size=2.8)+scale_x_log10()+theme_minimal()+
  labs(title=label,x="Standardized historical prevalence ratio (90% and 95% CI)",y=NULL)
 ggsave(file.path(figures,"beta_nco_diagnostic.png"),p,width=10,height=4,dpi=240)
}
saveRDS(list(version=cache$version,tests=tests,bootstrap_beta=result$bootstrap_beta),file.path(sensitive,"beta_nco_diagnostic.rds"))
writeLines(c(paste("Candidate:",label),paste("Definition:",entry$definition),
 "Historical window: [T0-365 days,T0-48 hours]; prior blocks completed by cutoff; index-connected blocks excluded.",
 cache$note,
 "At observed untreated initiation decisions, compare inverse-probability weighted initiating/noninitiating actions. Baseline patients outside that common observed decision set contribute equally to both sides. Average across grace intervals before calculating patient-level prevalences.",
 "This is a baseline-standardized diagnostic of residual initiation-model association, not the causal mortality strategy contrast. It does not validate the separate natural-censoring model or measure primary-outcome bias.",
 "Patients with early death/hospice, discharge or previous initiation are retained; their resolved periods contribute neutrally. Natural-censoring periods also contribute neutrally: inference concerns observed initiation decisions, not unobserved treatment opportunities.",
 "Primary diagnostic uses unstabilized action IPW without clipping. This avoids common-path numerator and strategy-specific survival/adherence selection. Inspect positivity and weight extremes.",
 "SE: shared stratified original-patient bootstrap, refitting site initiation models. Clones/decision rows are not independently resampled. The primary survival/censoring models and CCW effect estimator are unchanged and unused in this diagnostic.",
 "Zero test: beta=log(PR)=0, two-sided normal Wald using bootstrap SE. Equivalence: TOST alpha=.05 with PR bounds [1-tolerance,1+tolerance] (log transformed for beta), equivalent to 90% CI inclusion. Primary margin 10%; sensitivity 5% and 20%.",
 "A null test and equivalence test answer different questions. Failed equivalence is inconclusive, not proof of material bias. All conclusions concern this historical diagnostic, not residual bias in mortality.",
 "Sparse/degenerate or insufficient bootstrap results have an explicit status and no inferential decision. Automatic NCO subtraction/calibration has been retired."),file.path(out,"METHOD_NOTES.txt"))
writeLines("Diagnostic complete; inspect summaries/beta_nco_tests.csv status.",file.path(out,"COMPLETE.txt"))
cat("NCO diagnostic:",out,"\n")
