#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"hospital_block_helpers.R"));source(file.path(root,"NCO/nco_helpers.R"))
index <- as.POSIXct("2025-06-01",tz="UTC")
cohort <- data.table(patient_id=paste0("p",1:6),hospital_block_id=paste0("index",1:6),admission_dttm=index)
h <- data.table(patient_id=rep(cohort$patient_id,each=2),hospitalization_id=paste0("h",1:12),
 admission_dttm=rep(c(index-30*86400,index),6),discharge_dttm=rep(c(index-28*86400,index+5*86400),6))
h[hospitalization_id=="h3",discharge_dttm:=index-4*3600]
h[hospitalization_id=="h7",admission_dttm:=index-400*86400]
cw <- data.table(hospitalization_id=paste0("h",seq(2,12,2)))
a <- h[,.(hospitalization_id,admin_dttm=admission_dttm,med_category="cefazolin",med_group="antibiotic",med_route_category="iv",mar_action_category="given",med_dose=1)]
a[hospitalization_id %in% c("h1","h3","h6","h7"),`:=`(med_category="prednisone",med_group="steroid",med_route_category="enteral",med_dose=2)]
a[hospitalization_id=="h7",admin_dttm:=index-200*86400]
a <- a[hospitalization_id!="h9"]
a[hospitalization_id=="h11",admin_dttm:=index+86400]
r <- build_prior_steroid_nco(cohort,cw,h,a,index-500*86400,index+10*86400)
c <- r$cohort
stopifnot(c[patient_id=="p1",prior_steroid]==1L,c[patient_id=="p2",prior_steroid]==0L,
 c[patient_id=="p3",prior_steroid]==0L,c[patient_id=="p4",prior_steroid]==1L,
 is.na(c[patient_id=="p5",prior_steroid]),is.na(c[patient_id=="p6",prior_steroid]))
late <- build_prior_steroid_nco(cohort,cw,h,a,index-300*86400,index+10*86400)$cohort
stopifnot(!any(late$nco_eligible))
bad <- rbind(h,copy(h[1])[,discharge_dttm:=discharge_dttm+86400])
stopifnot(inherits(try(build_prior_steroid_nco(cohort,cw,bad,a,index-500*86400,index+10*86400),silent=TRUE),"try-error"))
y <- rep(c(0,1),20);w1 <- rep(c(1,2,3,1),10);w0 <- rep(c(2,1,1,3),10)
nco <- nco_contrast(y,w1,w0,minimum=2)
primary_if <- .7*nco$influence
cal <- paired_calibration(log(.8),primary_if,nco)
stopifnot(abs(cal[lambda==1,log_rr]-(log(.8)-nco$summary$log_pr))<1e-12,
 abs(cal[lambda==1,se_log_rr]-.3*nco$summary$se_log_pr)<1e-12,
 abs(cal[lambda==0,risk_ratio]-.8)<1e-12)
no_events <- nco_contrast(rep(0,40),w1,w0,minimum=2)
stopifnot(no_events$status!="ok",!"lambda" %in% names(paired_calibration(log(.8),primary_if,no_events)))
empty <- nco_contrast(y,rep(0,40),rep(0,40),minimum=2)
stopifnot(empty$status=="Empty NCO arm",all(c("prevalence_ratio","pr_lower","pr_upper") %in% names(empty$summary)))

x <- data.table(med_category=c(rep("hydrocortisone",6),"fludrocortisone","prednisone","betamethasone","cefazolin"),
 med_group=c(rep("steroid",9),"antibiotic"),med_route_category=c("iv","enteral","im","inhaled","iv","iv","enteral",NA,"im","iv"),
 mar_action_category=c("given","given","given","given","not_given","given","given","given","given","given"),
 med_dose=c(.1,1,2,1,50,0,1,5,1,10))
z <- classify_prior_systemic_steroids(x)
stopifnot(identical(z$systemic_steroid,c(TRUE,TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,NA,TRUE,FALSE)))
b <- copy(a);b[hospitalization_id=="h1",mar_action_category:="not_given"]
z <- build_prior_steroid_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=="p1",prior_steroid]==0L)
b <- rbind(a,copy(a[hospitalization_id=="h1"])[,med_route_category:=NA_character_])
z <- build_prior_steroid_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=="p1",prior_steroid]==1L,z[patient_id=="p1",prior_steroid_blocks]==1L)
b <- copy(a);b[hospitalization_id=="h7",admin_dttm:=index-365*86400]
z <- build_prior_steroid_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=="p4",prior_steroid]==1L)
cat("PASS: prior systemic steroid drugs/routes/actions/doses, chronology, transfer exclusion, missing history, coverage, sparse cells and paired calibration.\n")
b <- copy(a);b[hospitalization_id=='h1',admin_dttm:=h[hospitalization_id=='h1',discharge_dttm]]
z <- build_prior_steroid_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=='p1',prior_steroid]==1L)
empty <- a[0]
z <- build_prior_steroid_nco(cohort,cw,h,empty,index-500*86400,index+10*86400)$cohort
stopifnot(is.na(z[patient_id=='p1',prior_steroid]))
cat('PASS: discharge-time administration and absent historical MAR are handled explicitly.\n')
