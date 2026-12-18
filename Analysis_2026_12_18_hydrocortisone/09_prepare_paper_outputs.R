#!/usr/bin/env Rscript
# Assemble aggregate publication tables, clean figures and a factual text draft.
# Usage: Rscript 09_prepare_paper_outputs.R RUN_ROOT [COHORT_DIR]
suppressPackageStartupMessages({library(arrow);library(data.table);library(ggplot2)})
setDTthreads(1L)
args <- commandArgs(TRUE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE)))
source(file.path(root,"paper_plot_helpers.R"))
source(file.path(root,"NCO/nco_helpers.R"))
if(!length(args)) stop("Supply RUN_ROOT")
run <- normalizePath(args[1]);inp <- file.path(run,"sensitive","analysis")
if(!file.exists(file.path(run,"aggregate","analysis","COMPLETE.txt"))) stop("Complete 01--07 first")
out <- file.path(run,"aggregate","paper");figures <- file.path(out,"figures")
tables <- file.path(out,"tables"); text_dir <- file.path(out,"text"); provenance <- file.path(out,"provenance")
for(d in c(figures,tables,text_dir,provenance)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,"COMPLETE.txt"))
unlink(file.path(tables,c("table3_nco_calibration.csv","table3_nco_calibration.tex","table3_nco_candidates.csv","table3_nco_diagnostics.csv","table3_nco_diagnostics.tex")))
unlink(file.path(text_dir,"nco_results_for_manuscript.txt"))
cohort <- as.data.table(read_parquet(file.path(inp,"pneumonia_ccw_cohort.parquet")))
design <- readRDS(file.path(inp,"analysis_design.rds"))
if(!identical(design$analysis_version,"Analysis_2026_12_18_hydrocortisone")) stop("Use December 18 prepared data")
long <- as.data.table(read_parquet(file.path(inp,"pneumonia_ccw_long.parquet")))
baseline <- long[m==1]
extra <- setdiff(names(baseline),names(cohort))
cohort <- merge(cohort,baseline[,c("hospital_block_id",extra),with=FALSE],by="hospital_block_id",all.x=TRUE,sort=FALSE)
cohort[, observed_group:=ifelse(A_tau==1,"Early hydrocortisone","Later or no hydrocortisone")]
cohort[, baseline_support_hfno:=as.integer(tolower(respiratory_support_category)=="high_flow_nc")]
write <- function(x,f) {
  if(any(c("patient_id","hospitalization_id","hospital_block_id",".uid") %in% names(x))) stop("Identifier in aggregate paper output")
  fwrite(x,file.path(if(f=="output_manifest.csv") provenance else tables,f),na="")
}
fmt <- function(x,digits=2) ifelse(is.finite(x),formatC(x,format="f",digits=digits),"Not estimable")
tex_escape <- function(s) {
  for(x in c("%","_","&","#")) s <- gsub(x,paste0("\\",x),s,fixed=TRUE)
  s
}
write_tex <- function(x,file,caption) {
  x <- as.data.frame(x)
  lines <- c("\\begin{table}[ht]","\\centering","\\small",paste0("\\caption{",tex_escape(caption),"}"),
    "\\resizebox{\\textwidth}{!}{%",
    paste0("\\begin{tabular}{",paste(rep("l",ncol(x)),collapse=""),"}"),"\\toprule",
    paste0(paste(tex_escape(names(x)),collapse=" & ")," \\\\"),"\\midrule",
    apply(x,1,function(row) paste0(paste(tex_escape(as.character(row)),collapse=" & ")," \\\\")),
    "\\bottomrule","\\end{tabular}","}","\\end{table}")
  writeLines(lines,file.path(tables,file))
}
numeric_labels <- c(age_at_admission="Age, years",temperature="Temperature, C",wbc="White blood cells",
  glucose="Glucose",albumin="Albumin",nonresp_sofa_proxy="Nonrespiratory SOFA proxy",sf_ratio="SpO2/FiO2 ratio")
binary_labels <- c(female="Female",sex_missing="Sex missing",baseline_support_imv="IMV at time zero",
  baseline_support_nippv="NIPPV at time zero",baseline_support_hfno="HFNO at time zero",initial_location_icu="ICU at time zero",initial_location_ed="ED at time zero",
  chronic_lung="Chronic lung disease",uncontrolled_diabetes="Uncontrolled diabetes",immunosuppressed="Immunosuppression proxy",
  metastatic_solid_tumor="Metastatic solid tumor",hematologic_malignancy="Hematologic malignancy",heart_failure="Heart failure",
  chronic_kidney_disease="Chronic kidney disease",covid_poa="COVID present on admission",copd_exacerbation_poa="COPD exacerbation",
  asthma_exacerbation_poa="Asthma exacerbation")
groups <- list(Overall=cohort,Early=cohort[A_tau==1],Comparison=cohort[A_tau==0])
table1 <- rbindlist(lapply(names(groups),function(g) {
  z <- groups[[g]]
  rows <- list(data.table(characteristic="Patients",group=g,summary=as.character(nrow(z)),missing=0L))
  for(v in intersect(names(numeric_labels),names(z))) {
    x <- z[[v]];x <- x[is.finite(x)]
    q <- if(length(x)) quantile(x,c(.25,.5,.75),names=FALSE) else rep(NA_real_,3)
    rows[[length(rows)+1L]] <- data.table(characteristic=numeric_labels[[v]],group=g,
      summary=if(length(x))sprintf("%.1f [%.1f, %.1f]",q[2],q[1],q[3]) else "Missing",missing=nrow(z)-length(x))
  }
  for(v in intersect(names(binary_labels),names(z))) {
    x <- z[[v]];nobs <- sum(!is.na(x));num <- sum(x==1,na.rm=TRUE)
    rows[[length(rows)+1L]] <- data.table(characteristic=binary_labels[[v]],group=g,
      summary=if(nobs)sprintf("%d (%.1f%%)",num,100*num/nobs) else "Missing",missing=nrow(z)-nobs)
  }
  for(v in intersect(c("race_category","ethnicity_category"),names(z))) {
    x <- as.character(z[[v]])
    missing <- is.na(x)|!nzchar(trimws(x))|tolower(trimws(x)) %in% c("unknown","unspecified")
    for(level in sort(unique(as.character(cohort[[v]])))) {
      if(is.na(level)||!nzchar(trimws(level))||tolower(trimws(level)) %in% c("unknown","unspecified")) next
      num <- sum(x==level,na.rm=TRUE);nobs <- sum(!missing)
      rows[[length(rows)+1L]] <- data.table(characteristic=paste(if(v=="race_category")"Race:" else "Ethnicity:",level),group=g,
        summary=if(nobs)sprintf("%d (%.1f%%)",num,100*num/nobs) else "Missing",missing=sum(missing))
    }
  }
  rbindlist(rows)
}))
write(table1,"table1_baseline_long.csv")
wide <- dcast(table1,characteristic~group,value.var="summary")
wide <- wide[match(unique(table1$characteristic),wide$characteristic)]
setcolorder(wide,c("characteristic","Overall","Early","Comparison"))
write(wide,"table1_baseline.csv");write_tex(wide,"table1_baseline.tex","Cohort characteristics by observed hydrocortisone initiation during the grace period.")
sites <- cohort[,.(patients=.N,early=sum(A_tau==1),later=sum(S>design$tau_intervals & S<=design$horizon_intervals),
  no_observed_initiation=sum(S>design$horizon_intervals),primary_events=sum(delta),
  early_events=sum(delta[A_tau==1]),comparison_events=sum(delta[A_tau==0])),by=site]
sites[,early_percent:=100*early/patients];write(sites,"cohort_by_site.csv")
methods <- fread(file.path(run,"aggregate","analysis","five_method_results.csv"))
table2 <- methods[,.(method,risk_early_percent=100*outcome_risk_treatment,risk_comparison_percent=100*outcome_risk_no_treatment,
  risk_difference_pp=100*risk_difference,rd_lower_pp=100*risk_difference_lower,rd_upper_pp=100*risk_difference_upper,
  risk_ratio,rr_lower=risk_ratio_lower,rr_upper=risk_ratio_upper,rmst_difference_days,
  rmst_lower_days=rmst_difference_lower_days,rmst_upper_days=rmst_difference_upper_days)]
write(table2,"table2_effect_estimates.csv")
display <- table2[,.(Method=method,`RD, pp (95% CI)`=paste0(fmt(risk_difference_pp)," (",fmt(rd_lower_pp),", ",fmt(rd_upper_pp),")"),
  `RR (95% CI)`=paste0(fmt(risk_ratio)," (",fmt(rr_lower),", ",fmt(rr_upper),")"),
  `RMST difference, days (95% CI)`=paste0(fmt(rmst_difference_days)," (",fmt(rmst_lower_days),", ",fmt(rmst_upper_days),")"))]
write(display,"table2_effect_estimates_display.csv");write_tex(display,"table2_effect_estimates.tex","Treatment-strategy contrasts for in-hospital death or hospice discharge by day 28.")
# Diagnostics stay in aggregate/analysis; paper provenance links to the originals.
for(include_landmark in c(FALSE,TRUE)) {
  d <- methods[if(include_landmark) rep(TRUE,.N) else method_key!="landmark_ipw"]
  d[,method:=factor(method,levels=rev(unique(method)))]
  p <- ggplot(d,aes(100*risk_difference,method))+
    geom_vline(xintercept=0,linetype=3)+geom_errorbar(aes(xmin=100*risk_difference_lower,xmax=100*risk_difference_upper),orientation="y",width=.15)+
    geom_point(size=2.6)+theme_minimal()+labs(title="Hydrocortisone strategy comparison",x="28-day risk difference (percentage points)",y=NULL)
  stem <- if(include_landmark)"method_rd_all" else "method_rd_main"
  ggsave(file.path(figures,paste0(stem,".png")),p,width=11,height=6,dpi=300)
}
curves <- fread(file.path(run,"aggregate","analysis","five_method_event_free_curves.csv"))
# 07's curve schema is exported unchanged; its clean publication plots are
# already available in aggregate/analysis/figures in PNG and vector PDF.
# Source curve values remain in aggregate/analysis/five_method_event_free_curves.csv.
p <- ggplot(curves[method_key=="fed_ccw"],aes(day,event_free_probability,color=strategy))+
  geom_step(linewidth=.85)+scale_color_manual(values=c("#28748A","#C45C42"))+
  coord_cartesian(ylim=c(0,1))+theme_minimal()+
  labs(title="Hydrocortisone strategy event-free curves",x="Days since respiratory-failure onset",
       y="Freedom from in-hospital death or hospice discharge",color="Strategy")+
  theme(legend.position="bottom")
ggsave(file.path(figures,"primary_event_free_curves.png"),p,width=10,height=6,dpi=300)
p <- ggplot(sites,aes(site,early_percent))+geom_col(fill="#3B6B8C")+theme_minimal()+
  labs(title="Early hydrocortisone initiation by hospital",x="Hospital",y="Patients initiating within grace (%)")
ggsave(file.path(figures,"site_initiation.png"),p,width=9,height=5,dpi=300)
cohort_dir <- if(length(args)>1) args[2] else file.path(run,"sensitive","cohort")
attrition_path <- file.path(cohort_dir,"adult_pneumonia_attrition.csv")
if(file.exists(attrition_path)) {
  attrition <- fread(attrition_path);write(attrition,"cohort_attrition.csv")
  # Compact main-paper flow; the complete sequential exclusions remain in CSV.
  patterns <- c("Hospital blocks after", "Adult blocks with admission_type", "ED adult blocks with qualifying",
                "Blocks meeting initiation", "Eligible blocks with mapped", "COVID policy:")
  labels <- c("Completed hospitalization blocks", "ED-admitted adult blocks", "Pneumonia present on admission",
              "Qualifying respiratory failure", "Eligible after exclusions and hospital mapping", "Selected analysis cohort")
  flow <- rbindlist(lapply(seq_along(patterns),function(i) {
    z <- attrition[grepl(patterns[i],step,fixed=TRUE)]
    if(!nrow(z))return(NULL)
    data.table(stage=labels[i],blocks=z$n_hospital_blocks[1],patients=z$n_patients[1])
  }))
  flow[,`:=`(y=rev(seq_len(.N)),label=paste0(stage,"\n",blocks," blocks; ",patients," patients"))]
  p <- ggplot(flow,aes(0,y))+
    geom_segment(data=flow[y>1],aes(x=0,xend=0,y=y-.24,yend=y-.72),
      arrow=grid::arrow(length=grid::unit(.09,"inches")))+
    geom_label(aes(label=label),size=3.5,label.padding=grid::unit(.5,"lines"))+
    theme_void()+coord_cartesian(xlim=c(-1,1),clip="off")+labs(title="Cohort construction")
  ggsave(file.path(figures,"cohort_flow.png"),p,width=9,height=8,dpi=250)
}
fed <- methods[method_key=="fed_ccw"]
fitted <- fread(file.path(run,"aggregate","analysis","weight_model_fit_diagnostics.csv"))
nonconverged <- sum(!fitted$converged)
description <- c(sprintf("Analysis: %s; COVID policy: %s.",design$analysis_version,paste(design$covid_policy,collapse=", ")),
  sprintf("The analysis included %d adults across %d Hopkins hospitals. Selected block admissions ranged from %s to %s; respiratory-failure time zero ranged from %s to %s.",
    nrow(cohort),uniqueN(cohort$site),as.Date(min(cohort$admission_dttm)),as.Date(max(cohort$admission_dttm)),as.Date(min(cohort$index_dttm)),as.Date(max(cohort$index_dttm))),
  "Eligibility: ED-admitted adults aged 18 to <120 years with qualifying present-on-admission pneumonia/etiology codes and IMV/NIPPV or qualifying HFNO initiation within seven days. HFNO requires S/F <315, FiO2 >0.50 and SpO2 <=97%. ICU admission and future support duration are not required.",
  "Exclusions include POA influenza/aspiration/VAP, treatment-limiting code status at time zero, specified vasopressor/lactate shock proxies, invalid records and unmapped hospital sites. Encounters separated by <=6 hours are merged; one eligible block is selected per patient using seed 2026.",
  sprintf("Treatment is at least 50 mg IV hydrocortisone per recorded given administration within %g hours after respiratory-failure time zero, compared with no qualifying initiation during those hours. Later initiation, other steroids and prior steroids are allowed. There is no daily-dose, sustained-course or taper requirement.",design$tau_intervals*design$step_hours),
  "Untreated ordinary alive discharge by the grace deadline remains compatible with both clones. Ordinary alive discharge resolves the in-hospital endpoint as a non-event; post-discharge deaths and separate readmissions are excluded.",
  sprintf("There were %d early initiators (%.1f%%), %d later initiators through day 28, and %d with no qualifying initiation observed through day 28; %d primary death/hospice events were observed.",sum(cohort$A_tau),100*mean(cohort$A_tau),sum(sites$later),sum(sites$no_observed_initiation),sum(cohort$delta)),
  "Initiation models use the December 2 confounder set after availability checks, with baseline, current and lagged covariates. Other existing model components retain enhanced inputs. NCO diagnostics reuse this same fitted initiation specification. Six-hour intervals; 28-day horizon; common network initiation numerator; site/strategy 1st/99th-percentile weight clipping. Inspect the exact model specification and future-fill audits.",
  sprintf("FED-CCW estimated risks of %.2f%% under early initiation and %.2f%% under later/no initiation. RD %.2f percentage points (95%% working CI %.2f to %.2f); RR %.3f (%.3f to %.3f); RMST difference %.3f days (%.3f to %.3f).",100*fed$outcome_risk_treatment,100*fed$outcome_risk_no_treatment,100*fed$risk_difference,100*fed$risk_difference_lower,100*fed$risk_difference_upper,fed$risk_ratio,fed$risk_ratio_lower,fed$risk_ratio_upper,fed$rmst_difference_days,fed$rmst_difference_lower_days,fed$rmst_difference_upper_days),
  sprintf("Nuisance fits flagged as nonconverged: %d. Review diagnostics before interpreting these estimates.",nonconverged),
  "Clinical-effect intervals condition on fitted nuisance models, the common numerator and clipping cutoffs. Landmark compares a different survivor population. No local CCW meta-analysis is performed.",
  "These lines are a factual drafting aid, not a causal efficacy conclusion. Baseline physiology may include inherited adjacent future fills, documented in the analysis audits.")
writeLines(description,file.path(text_dir,"cohort_description_and_results.txt"))
nco_root <- file.path(run,"aggregate","nco_panel")
if(file.exists(file.path(nco_root,"COMPLETE.txt")) && file.exists(file.path(nco_root,"summaries","candidate_summary.csv"))) {
 candidates <- fread(file.path(nco_root,"summaries","candidate_summary.csv"))
 current_nco <- all(candidates$nco %in% nco_registry()$endpoint) && all(vapply(seq_len(nrow(candidates)),function(i) {
   if(grepl("^Candidate failed",candidates$status[i]))return(TRUE)
   path <- file.path(nco_root,"candidates",candidates$nco[i],"diagnostics","nco_run_configuration.csv")
   if(!file.exists(path))return(FALSE)
   config <- fread(path)
   identical(config[parameter=="minimum_gap_before_t0_hours",value],"48") &&
     identical(config[parameter=="diagnostic_version",value],"baseline_standardized_initiation_v1")
 },logical(1)))
 if(!current_nco) {
   writeLines("Existing NCO results use obsolete definitions or a different/missing historical cutoff. Rerun NCO/09_historical_nco_panel.R before including NCO results in the paper.",file.path(text_dir,"nco_results_for_manuscript.txt"))
 } else {
 nco <- fread(file.path(nco_root,"summaries","beta_nco_tests.csv"))
 write(candidates,"table3_nco_candidates.csv");write(nco,"table3_nco_diagnostics.csv")
 display <- nco[primary_margin==TRUE,.(Candidate=label,
   `PR (95% CI)`=paste0(fmt(prevalence_ratio,3)," (",fmt(lower95,3),", ",fmt(upper95,3),")"),
   `P: beta=0`=fmt(p_zero,4),`P: Holm`=fmt(p_zero_holm,4),`P: TOST 10%`=fmt(p_equivalence,4),Conclusion=interpretation)]
 write_tex(display,"table3_nco_diagnostics.tex","Historical NCO initiation-model diagnostics: primary 10% equivalence margin, bootstrap SE and normal Wald/TOST inference.")
 text <- c("Historical negative-control diagnostics used baseline-standardized initiation-action weights over the grace period. Primary-outcome survivor/adherent clone risk sets were not used.",
   "Each original patient contributes to both standardized populations; outside common observed untreated decisions, contributions are equal. This diagnoses initiation-model associations among observed opportunities, not the separate natural-censoring model or the amount of bias in the mortality effect.",
   "SEs use a shared stratified original-patient bootstrap with refitted site initiation models. Unstabilized action weights are not clipped. The primary CCW analysis is unchanged.",
   "Historical blocks completed by T0-48h and began within 365d; current-connected admissions were excluded. Primary TOST margin is PR [0.90,1.10], with 5% and 20% sensitivities. Zero tests also have Holm-adjusted P values.",
   "Neither nonsignificance nor failed equivalence establishes absence/presence of meaningful mortality bias. Automatic historical-NCO bias subtraction has been retired.")
 for(i in seq_len(nrow(display)))text <- c(text,paste(display$Candidate[i],display$Conclusion[i],sep=": "))
 writeLines(text,file.path(text_dir,"nco_results_for_manuscript.txt"))
 }
}
manifest <- data.table(path=list.files(file.path(run,"aggregate"),pattern="\\.(csv|txt|tex|png|pdf)$",recursive=TRUE),
  run=basename(run))
manifest <- manifest[path!="paper/provenance/output_manifest.csv"]
write(manifest,"output_manifest.csv")
writeLines("Paper outputs complete. Figures contain no subtitle, caption or tag; explanations remain in figure_notes.csv.",file.path(out,"COMPLETE.txt"))
cat("Paper outputs:",out,"\n")
