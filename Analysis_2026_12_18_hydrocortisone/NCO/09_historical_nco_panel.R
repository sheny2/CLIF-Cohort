#!/usr/bin/env Rscript
# Run and compare separately specified historical negative-control candidates.
suppressPackageStartupMessages({library(arrow);library(data.table);library(ggplot2)})
setDTthreads(1L)
a <- commandArgs(TRUE)
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"NCO/nco_helpers.R"));source(file.path(root,"NCO/diagnostic_helpers.R"));source(file.path(root,"06_generalized_five_methods.R"));source(file.path(root,"paper_plot_helpers.R"))
if(!length(a))stop("Supply a completed December 18 RUN_ROOT and optional CLIF_DATA_DIR")
run <- normalizePath(a[1]); data_dir <- if(length(a)>1)a[2] else Sys.getenv("CLIF_DATA_DIR","/projects/emulate_icu/rclif_2_1")
if(!file.exists(file.path(run,"aggregate","analysis","COMPLETE.txt")))stop("Complete 07 first")
out <- file.path(run,"aggregate","nco_panel");fig <- file.path(out,"figures")
for(d in c(out,fig,file.path(out,"summaries"),file.path(out,"diagnostics"),file.path(run,"logs","nco")))dir.create(d,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,"COMPLETE.txt"))
unlink(file.path(out,"summaries","calibrated_vs_uncalibrated.csv"))
unlink(list.files(fig,pattern="[.](png|pdf|csv)$",full.names=TRUE))
registry <- nco_registry()
selected <- trimws(strsplit(Sys.getenv("NCO_CANDIDATES",paste(registry$endpoint,collapse=",")),",",fixed=TRUE)[[1]])
if(!length(selected)||any(!selected %in% registry$endpoint)||anyDuplicated(selected))stop("NCO_CANDIDATES must be unique known endpoint names")
registry <- registry[match(selected,registry$endpoint)]
fwrite(registry,file.path(out,"diagnostics","candidate_definitions.csv"))
cohort <- as.data.table(read_parquet(file.path(run,"sensitive","analysis","pneumonia_ccw_cohort.parquet")))
cat("Building shared baseline-standardized diagnostic and patient bootstrap...\n")
cache <- nco_build_diagnostic_cache(run,root,as.integer(Sys.getenv("NCO_BOOTSTRAP_REPS","499")),as.integer(Sys.getenv("NCO_BOOTSTRAP_SEED","20261217")))
fwrite(data.table(term=cache$initiation_terms),file.path(out,"diagnostics","initiation_model_terms.csv"))
cache_path <- file.path(run,"sensitive","nco_panel","diagnostic_cache.rds")
dir.create(dirname(cache_path),recursive=TRUE,showWarnings=FALSE);saveRDS(cache,cache_path)
Sys.setenv(NCO_DIAGNOSTIC_CACHE=cache_path)
if(nrow(cache$failures))fwrite(cache$failures,file.path(out,"diagnostics","bootstrap_fit_failures.csv")) else unlink(file.path(out,"diagnostics","bootstrap_fit_failures.csv"))
fwrite(data.table(requested=cache$B,successful_model_refits=sum(cache$fit_ok),seed=cache$seed,source_models_converged=cache$source_models_converged),file.path(out,"diagnostics","bootstrap_run.csv"))
results <- test_rows <- histories <- list();failed <- FALSE
for(i in seq_len(nrow(registry))) {
 endpoint <- registry$endpoint[i];label <- registry$label[i]
 cat("NCO candidate:",endpoint,"\n")
 Sys.setenv(NCO_ENDPOINT=endpoint)
 log <- file.path(run,"logs","nco",paste0(endpoint,".log"))
 status <- system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(root,"NCO/09_historical_nco_candidate.R")),shQuote(run),shQuote(data_dir)),stdout=log,stderr=log)
 base <- file.path(out,"candidates",endpoint)
 if(status!=0 || !file.exists(file.path(base,"COMPLETE.txt"))) {
   failed <- TRUE
   z <- nco_beta_tests(NA_real_,NA_real_,"Candidate failed");z[,`:=`(status=paste("Candidate failed; inspect logs/nco/",endpoint,".log",sep=""),eligible_patients=0L)]
   availability <- NULL;contrasts <- NULL
 } else {
   z <- fread(file.path(base,"summaries","beta_nco_tests.csv"))
   availability <- fread(file.path(base,"diagnostics","nco_availability_by_site_and_group.csv"))
   cp <- file.path(base,"summaries","baseline_standardized_nco_association.csv")
   contrasts <- if(file.exists(cp))fread(cp) else NULL
 }
 z[,`:=`(nco=endpoint,label=label,diagnostic_version="baseline_standardized_initiation_v1")];test_rows[[endpoint]] <- z
 last <- contrasts
 val <- function(x,n)if(!is.null(x)&&nrow(x)&&n %in% names(x))x[[n]][1] else NA_real_
 results[[endpoint]] <- data.table(nco=endpoint,label=label,source=registry$source[i],
   patients=nrow(cohort),observed_positive=if(!is.null(availability))sum(availability$observed_prior_nco) else NA_integer_,
   unknown_history=if(!is.null(availability))sum(availability$unknown_history) else nrow(cohort),
   eligible_patients=if(!is.null(availability))sum(availability$diagnostic_eligible) else 0L,
   prevalence_ratio=val(last,"prevalence_ratio"),pr_lower=val(last,"pr_lower"),pr_upper=val(last,"pr_upper"),
   status=if(nrow(z))z$status[1] else "Unavailable")
 hp <- file.path(run,"sensitive","nco_panel",endpoint,"prior_nco_cohort.parquet")
 # Never use a stale sensitive file after a failed or unavailable candidate rerun.
 if(status==0 && file.exists(hp) && !is.null(contrasts)) {
   h <- as.data.table(read_parquet(hp))[,.(hospital_block_id,prior_nco,nco_eligible)]
   h[,nco:=endpoint];histories[[endpoint]] <- h
 }
}
summary <- rbindlist(results,fill=TRUE);cal <- rbindlist(test_rows,fill=TRUE)
fwrite(summary,file.path(out,"summaries","candidate_summary.csv"))
fwrite(cal,file.path(out,"summaries","beta_nco_tests.csv"))
# Holm controls the family of four zero tests; unavailable hypotheses retain
# their slot in the prespecified family. TOST margins are not selected by results.
primary <- cal[primary_margin==TRUE]
primary[,p_zero_holm:=p.adjust(p_zero,method="holm",n=nrow(registry))]
cal <- merge(cal,primary[,.(nco,p_zero_holm)],by="nco",all.x=TRUE,sort=FALSE)
fwrite(cal,file.path(out,"summaries","beta_nco_tests.csv"))
summary <- merge(summary,primary[,.(nco,beta_nco,se_beta,lower95,upper95,lower90,upper90,p_zero,p_zero_holm,p_equivalence,equivalent,interpretation)],by="nco",all.x=TRUE,sort=FALSE)
summary[,`:=`(pr_lower=lower95,pr_upper=upper95)]
fwrite(summary,file.path(out,"summaries","candidate_summary.csv"))
# Preserve the overlap audit on the common history-supported patients.
overlaps <- list()
if(length(histories))for(i in seq_along(histories))for(j in seq.int(i,length(histories))) {
 aa <- histories[[i]][nco_eligible==TRUE,.(hospital_block_id,a=prior_nco)]
 bb <- histories[[j]][nco_eligible==TRUE,.(hospital_block_id,b=prior_nco)]
 ab <- merge(aa,bb,by="hospital_block_id")
 overlaps[[length(overlaps)+1L]] <- data.table(nco_a=names(histories)[i],nco_b=names(histories)[j],
  common_supported_patients=nrow(ab),both_positive=sum(ab$a==1 & ab$b==1),
  correlation=if(nrow(ab)>1 && sd(ab$a)>0 && sd(ab$b)>0)cor(ab$a,ab$b) else NA_real_)
}
if(length(overlaps))fwrite(rbindlist(overlaps),file.path(out,"diagnostics","candidate_overlap.csv")) else unlink(file.path(out,"diagnostics","candidate_overlap.csv"))
# Joint bootstrap covariance preserves overlap/shared fitting across controls.
boot <- lapply(registry$endpoint,function(id) {
 path <- file.path(run,"sensitive","nco_panel",id,"beta_nco_diagnostic.rds")
 if(file.exists(path) && id %in% summary[status=="ok",nco])readRDS(path)$bootstrap_beta else rep(NA_real_,cache$B)
})
mat <- do.call(cbind,boot);colnames(mat) <- registry$endpoint
covariance <- matrix(NA_real_,ncol(mat),ncol(mat),dimnames=list(colnames(mat),colnames(mat)))
for(i in seq_len(ncol(mat)))for(j in seq_len(ncol(mat))) {
 good <- is.finite(mat[,i])&is.finite(mat[,j])
 if(sum(good)>=2)covariance[i,j] <- cov(mat[good,i],mat[good,j])
}
fwrite(data.table(nco=rownames(covariance),as.data.table(covariance)),file.path(out,"diagnostics","bootstrap_beta_covariance.csv"))
for(tol in c(.10,.05,.20)) {
 plot <- cal[tolerance==tol & is.finite(lower90)]
 if(nrow(plot)) {
  plot[,label:=factor(label,levels=rev(registry$label))]
  p <- ggplot(plot,aes(prevalence_ratio,label))+annotate("rect",xmin=1-tol,xmax=1+tol,ymin=-Inf,ymax=Inf,fill="#dce9df",alpha=.65)+
   geom_vline(xintercept=1,linetype=3)+geom_errorbar(aes(xmin=lower95,xmax=upper95),orientation="y",width=.18,color="grey60")+
   geom_errorbar(aes(xmin=lower90,xmax=upper90),orientation="y",width=.08,linewidth=1)+geom_point(size=2.7)+scale_x_log10()+theme_minimal()+
   labs(title=paste0("Historical NCO diagnostics: ",100*tol,"% equivalence margin"),x="Baseline-standardized prevalence ratio (90% and 95% CI)",y=NULL)
  ggsave(file.path(fig,paste0("beta_nco_equivalence_",100*tol,"pct.png")),p,width=12,height=5,dpi=240)
 }
}
writeLines(c("Start with summaries/candidate_summary.csv: availability, positive counts, eligible population, association and status for every requested candidate.",
 "See summaries/beta_nco_tests.csv for zero tests (raw/Holm) and TOST equivalence at primary 10%, sensitivity 5%/20%. This is a baseline-standardized initiation-model diagnostic; automatic mortality-effect calibration is retired.",
 "History-supported baseline populations can differ by candidate. Early deaths/discharges remain represented; no primary-outcome survival risk-set restriction is used.",
 "All four controls use [respiratory-failure T0 -365 days, T0 -48 hours]. Prior blocks and qualifying evidence must have completed by the inclusive cutoff; current/index-connected admissions are excluded.",
 "The default four controls are prior hospitalization, ED-origin hospitalization, advanced respiratory support and traumatic fracture care. Their overlap/correlation is reported in diagnostics/candidate_overlap.csv.",
 "All plots live in figures/ or candidates/<name>/figures/. Numerical summaries and diagnostics are separate. Patient-level records remain under sensitive/nco_panel/.",
 "Clinical plausibility of each candidate must be assessed independently; historical timing alone does not establish a shared-confounding/bias-transport assumption."),file.path(out,"RESULTS_GUIDE.txt"))
writeLines(if(failed)"Panel completed with candidate errors; inspect candidate_summary.csv and logs/nco/." else "Panel completed; inspect availability/status for each candidate, including unavailable and sparse results.",file.path(out,"COMPLETE.txt"))
cat("NCO panel:",out,"\n")
quit(status=if(failed)1L else 0L)
