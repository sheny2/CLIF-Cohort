#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(arrow)})
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"NCO/nco_helpers.R"));source(file.path(root,"NCO/diagnostic_helpers.R"))
source(file.path(root,"06_generalized_five_methods.R"))
# Independent oracle-hazard simulation: historical outcome predicts initiation
# through measured X. Subsequent survival depends on treatment and history.
# Restricting to survivors induces a spurious historical association.
set.seed(9712);n <- 200000L;tau <- 4L
x <- rbinom(n,1,.5);y <- rbinom(n,1,.15+.6*x)
h <- plogis(-2+1.5*x);S <- rep(Inf,n);alive <- rep(TRUE,n)
H <- matrix(NA_real_,n,tau)
for(m in seq_len(tau)) {
 active <- alive & S>m
 H[active,m] <- h[active]
 initiate <- active & runif(n)<h
 S[initiate] <- m
 alive <- alive & !(runif(n)<(.03+.55*(S<=m)*y))
}
w <- nco_decision_weights(list(n=n,S=S,Hden=H),tau)
z <- nco_contrast(y,w$w1,w$w0)
stopifnot(abs(z$summary$log_pr)<.02,length(w$w1)==n,all(w$active>=1))
selected <- nco_contrast(y,w$w1*alive,w$w0*alive)
stopifnot(abs(selected$summary$log_pr)>.05)
# A misspecified initiation model must remain detectable: this is not a
# diagnostic made null by identical clone assignments at baseline.
wrong <- H;wrong[is.finite(wrong)] <- mean(h)
ww <- nco_decision_weights(list(n=n,S=S,Hden=wrong),tau)
stopifnot(abs(nco_contrast(y,ww$w1,ww$w0)$summary$log_pr)>.1)
# No-decision and resolved periods contribute neutrally; terminal patients stay.
a <- list(n=3L,S=c(1,Inf,Inf),Hden=rbind(c(.2,NA,NA,NA),c(.2,NA,NA,NA),rep(NA,4)))
b <- nco_decision_weights(a,4)
stopifnot(all.equal(b$w1,c(2,.75,1)),all.equal(b$w0,c(.75,1.0625,1)))
# TOST must equal inclusion of a 90% CI, with asymmetric log bounds obtained
# from the requested +/- relative tolerance on the prevalence-ratio scale.
for(beta in c(-.2,-.08,0,.02,.08,.2))for(se in c(.005,.02,.1)) {
 z <- nco_beta_tests(beta,se)
 stopifnot(all(z$equivalent==(z$lower90>z$equivalence_lower & z$upper90<z$equivalence_upper)),
 all(z$reject_zero==(z$lower95>1 | z$upper95<1)))
}
z <- nco_beta_tests(log(1.02),.005)[primary_margin==TRUE]
stopifnot(z$equivalent,z$reject_zero,z$interpretation=="Nonzero but within tolerance",
 z$equivalence_lower==.9,z$equivalence_upper==1.1)
stopifnot(all(is.na(nco_beta_tests(0,0)$p_zero)),all(is.na(nco_beta_tests(0,.01,"Unavailable")$equivalent)))
# End-to-end shared bootstrap with a low-dimensional, identifiable two-site
# initiation model. This exercises resampling, model refits, patient mapping,
# original-patient/clone dependence, and inference on all baseline patients.
set.seed(8);nn <- 800L;M <- 4L;xx <- rbinom(nn,1,.5)
ss <- vapply(seq_len(nn),function(i) {a<-which(runif(M)<plogis(-1.7+xx[i]));if(length(a))a[1] else Inf},numeric(1))
end <- sample(c(1L,4L),nn,TRUE,prob=c(.15,.85))
long <- rbindlist(lapply(seq_len(nn),function(i)data.table(site=if(i<=nn/2)"A" else "B",hospital_block_id=paste0("h",i),
 m=seq_len(end[i]),event_m=as.integer(seq_len(end[i])==end[i] & end[i]<M),censor_m=0L,
 init_m=as.integer(seq_len(end[i])==ss[i]),x=xx[i])))
cfg <- list(baseline="x",tv=character(),horizon=M,tau=M,lag_initial=0,
 terms=list(initiation_denominator=c(".time_f","x")),learners=list(initiation=g6_default_binary_learner()))
d <- g6_prepare_data(as.data.frame(long),"site","hospital_block_id","m","event_m","censor_m","init_m",NULL,"x",character(),M,0)$data
components <- lapply(split(d,d$.site),function(a) {
 u <- g6_first_by_unit(a);ad <- a[a$.time<=pmin(a$.S,M,a$adherence_end_m),]
 fit <- g6_fit_binary(ad,".init",cfg$terms$initiation_denominator,cfg$learners$initiation)
 H <- matrix(NA_real_,nrow(u),M);H[cbind(match(as.character(ad$.uid),as.character(u$.uid)),ad$.time)] <- g6_predict_binary(fit,ad)
 list(n=nrow(u),M=M,S=u$.S,uid=as.character(u$.uid),Hden=H,initiation_fit=fit)
})
work <- tempfile("nco_diagnostic_");dir.create(file.path(work,"sensitive","analysis"),recursive=TRUE)
saveRDS(list(config=cfg,site_components=components),file.path(work,"sensitive","analysis","weight_diagnostics_patient_level.rds"))
write_parquet(long,file.path(work,"sensitive","analysis","pneumonia_ccw_long.parquet"))
cache <- nco_build_diagnostic_cache(work,root,B=30,seed=193)
stopifnot(all(cache$fit_ok),nrow(cache$draws)==nn,all(cache$draws[1:400,]<=400),all(cache$draws[401:800,]>400))
y <- rbinom(nn,1,.2+.4*xx)
c <- data.table(hospital_block_id=paste0("h",seq_len(nn)),prior_nco=y,nco_eligible=TRUE)
r <- nco_evaluate_diagnostic(cache,c,2)
stopifnot(r$tests$status[1]=="ok",r$tests$bootstrap_successful[1]==30L,all(is.finite(r$tests$p_equivalence)),
 r$audit[measure=="baseline_patients",value]==nn,r$audit[measure=="history_supported_patients",value]==nn)
# Missing history is excluded identically from both sides; failed refits do not
# silently acquire SEs from conditional-on-fixed-weight calculations.
c[1:20,nco_eligible:=FALSE];r <- nco_evaluate_diagnostic(cache,c,2)
stopifnot(r$audit[measure=="history_supported_patients",value]==nn-20)
stopifnot(inherits(try(nco_evaluate_diagnostic(cache,c[-1],2),silent=TRUE),"try-error"))
cache$fit_ok[] <- FALSE;r <- nco_evaluate_diagnostic(cache,c,2)
stopifnot(grepl("Insufficient",r$tests$status[1]),all(is.na(r$tests$p_zero)),all(is.na(r$tests$equivalent)))
unlink(work,recursive=TRUE)
cat("PASS: baseline retention, oracle null, survivor-selection counterexample, misspecification, TOST/CI equivalence, shared refitted patient bootstrap and failed-fit status.\n")
