#!/usr/bin/env Rscript
# Run and compare separately specified historical negative-control candidates.
suppressPackageStartupMessages({library(arrow);library(data.table);library(ggplot2)})
setDTthreads(1L)
a <- commandArgs(TRUE)
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"NCO/nco_helpers.R"));source(file.path(root,"paper_plot_helpers.R"))
if(!length(a))stop("Supply a completed December 9 RUN_ROOT and optional CLIF_DATA_DIR")
run <- normalizePath(a[1]); data_dir <- if(length(a)>1)a[2] else Sys.getenv("CLIF_DATA_DIR","/projects/emulate_icu/rclif_2_1")
if(!file.exists(file.path(run,"aggregate","analysis","COMPLETE.txt")))stop("Complete 07 first")
out <- file.path(run,"aggregate","nco_panel");fig <- file.path(out,"figures")
for(d in c(out,fig,file.path(out,"summaries"),file.path(out,"diagnostics"),file.path(run,"logs","nco")))dir.create(d,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,"COMPLETE.txt"))
unlink(list.files(fig,pattern="[.](png|pdf|csv)$",full.names=TRUE))
registry <- nco_registry()
selected <- trimws(strsplit(Sys.getenv("NCO_CANDIDATES",paste(registry$endpoint,collapse=",")),",",fixed=TRUE)[[1]])
if(!length(selected)||any(!selected %in% registry$endpoint)||anyDuplicated(selected))stop("NCO_CANDIDATES must be unique known endpoint names")
registry <- registry[match(selected,registry$endpoint)]
fwrite(registry,file.path(out,"diagnostics","candidate_definitions.csv"))
cohort <- as.data.table(read_parquet(file.path(run,"sensitive","analysis","pneumonia_ccw_cohort.parquet")))
results <- calibrations <- histories <- list();failed <- FALSE
for(i in seq_len(nrow(registry))) {
 endpoint <- registry$endpoint[i];label <- registry$label[i]
 cat("NCO candidate:",endpoint,"\n")
 Sys.setenv(NCO_ENDPOINT=endpoint)
 log <- file.path(run,"logs","nco",paste0(endpoint,".log"))
 status <- system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(root,"NCO/09_historical_nco_candidate.R")),shQuote(run),shQuote(data_dir)),stdout=log,stderr=log)
 base <- file.path(out,"candidates",endpoint)
 if(status!=0 || !file.exists(file.path(base,"COMPLETE.txt"))) {
   failed <- TRUE
   z <- data.table(status=paste("Candidate failed; inspect logs/nco/",endpoint,".log",sep=""),eligible_patients=0L)
   availability <- NULL;contrasts <- NULL
 } else {
   z <- fread(file.path(base,"summaries","calibrated_vs_uncalibrated.csv"))
   availability <- fread(file.path(base,"diagnostics","nco_availability_by_site_and_group.csv"))
   cp <- file.path(base,"summaries","weighted_nco_by_grace_interval.csv")
   contrasts <- if(file.exists(cp))fread(cp) else NULL
 }
 z[,`:=`(nco=endpoint,label=label)];calibrations[[endpoint]] <- z
 last <- if(!is.null(contrasts))contrasts[version=="clipped" & interval==max(interval)] else NULL
 cal <- if("lambda" %in% names(z))z[lambda==1] else NULL
 val <- function(x,n)if(!is.null(x)&&nrow(x)&&n %in% names(x))x[[n]][1] else NA_real_
 results[[endpoint]] <- data.table(nco=endpoint,label=label,source=registry$source[i],
   patients=nrow(cohort),observed_positive=if(!is.null(availability))sum(availability$observed_prior_nco) else NA_integer_,
   unknown_history=if(!is.null(availability))sum(availability$unknown_history) else nrow(cohort),
   eligible_patients=if(!is.null(availability))sum(availability$calibration_eligible) else 0L,
   prevalence_ratio=val(last,"prevalence_ratio"),pr_lower=val(last,"pr_lower"),pr_upper=val(last,"pr_upper"),
   calibrated_rr=val(cal,"risk_ratio"),calibrated_lower=val(cal,"lower"),calibrated_upper=val(cal,"upper"),
   status=if(nrow(z))z$status[1] else "Unavailable")
 hp <- file.path(run,"sensitive","nco_panel",endpoint,"prior_nco_cohort.parquet")
 # Never use a stale sensitive file after a failed or unavailable candidate rerun.
 if(status==0 && file.exists(hp) && !is.null(contrasts)) {
   h <- as.data.table(read_parquet(hp))[,.(hospital_block_id,prior_nco,nco_eligible)]
   h[,nco:=endpoint];histories[[endpoint]] <- h
 }
}
summary <- rbindlist(results,fill=TRUE);cal <- rbindlist(calibrations,fill=TRUE)
fwrite(summary,file.path(out,"summaries","candidate_summary.csv"))
fwrite(cal,file.path(out,"summaries","calibrated_vs_uncalibrated.csv"))
# Pairwise summaries reveal overlap; no independent-control assumption or pooling.
pairs <- list()
if(length(histories)>=2L) for(names in combn(names(histories),2,simplify=FALSE)) {
 z <- merge(histories[[names[1]]],histories[[names[2]]],by="hospital_block_id",suffixes=c("_a","_b"))
 z <- z[nco_eligible_a & nco_eligible_b]
 r <- if(nrow(z)>1 && uniqueN(z$prior_nco_a)>1 && uniqueN(z$prior_nco_b)>1)cor(z$prior_nco_a,z$prior_nco_b) else NA_real_
 pairs[[length(pairs)+1L]] <- data.table(nco_a=names[1],nco_b=names[2],joint_eligible=nrow(z),
   both_positive=sum(z$prior_nco_a==1 & z$prior_nco_b==1),correlation=r,
   identical_on_joint_subset=if(nrow(z))all(z$prior_nco_a==z$prior_nco_b) else NA)
}
pair_table <- if(length(pairs))rbindlist(pairs) else data.table(nco_a=character(),nco_b=character(),joint_eligible=integer(),both_positive=integer(),correlation=numeric(),identical_on_joint_subset=logical())
fwrite(pair_table,file.path(out,"diagnostics","candidate_overlap.csv"))
plot <- summary[is.finite(prevalence_ratio)&prevalence_ratio>0]
if(nrow(plot)) {
 plot[,label:=factor(label,levels=rev(label))]
 p <- ggplot(plot,aes(prevalence_ratio,label))+geom_vline(xintercept=1,linetype=3)+
  geom_errorbar(aes(xmin=pr_lower,xmax=pr_upper),orientation="y",width=.15)+geom_point(size=2.7)+
  scale_x_log10()+theme_minimal()+labs(title="Historical candidate associations",x="Weighted prevalence ratio (95% working interval)",y=NULL)
 ggsave(file.path(fig,"candidate_nco_associations.png"),p,width=11,height=5,dpi=240)
}
if("lambda" %in% names(cal)) {
 plot <- cal[lambda %in% c(0,1)&is.finite(risk_ratio)&risk_ratio>0]
 if(nrow(plot)) {
   p <- ggplot(plot,aes(risk_ratio,method))+geom_vline(xintercept=1,linetype=3)+
    geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",width=.15)+geom_point(size=2.6)+
    facet_wrap(~label,ncol=2)+scale_x_log10()+theme_minimal()+
    labs(title="Separate NCO calibration sensitivities",x="Risk ratio (95% working interval)",y=NULL)
   ggsave(file.path(fig,"candidate_calibration_comparison.png"),p,width=13,height=3+2*ceiling(uniqueN(plot$nco)/2),dpi=240)
 }
}
writeLines(c("Start with summaries/candidate_summary.csv: availability, positive counts, eligible population, association and status for every requested candidate.",
 "Each candidate is a separate exploratory historical-control analysis. No best candidate is selected by its estimate or P value; no multiple-NCO empirical-null model is fitted.",
 "Different sources can imply different eligible subsets. Compare calibrated versus uncalibrated RR within each candidate, not across unmatched populations.",
 "All four controls use [respiratory-failure T0 -365 days, T0 -48 hours]. Prior blocks and qualifying evidence must have completed by the inclusive cutoff; current/index-connected admissions are excluded.",
 "The default four controls are prior hospitalization, ED-origin hospitalization, advanced respiratory support and traumatic fracture care. Their overlap/correlation is reported in diagnostics/candidate_overlap.csv.",
 "All plots live in figures/ or candidates/<name>/figures/. Numerical summaries and diagnostics are separate. Patient-level records remain under sensitive/nco_panel/.",
 "Clinical plausibility of each candidate must be assessed independently; historical timing alone does not establish a shared-confounding/bias-transport assumption."),file.path(out,"RESULTS_GUIDE.txt"))
writeLines(if(failed)"Panel completed with candidate errors; inspect candidate_summary.csv and logs/nco/." else "Panel completed; inspect availability/status for each candidate, including unavailable and sparse results.",file.path(out,"COMPLETE.txt"))
cat("NCO panel:",out,"\n")
quit(status=if(failed)1L else 0L)
