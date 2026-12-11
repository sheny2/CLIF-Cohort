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
a <- h[,.(hospitalization_id,recorded_dttm=admission_dttm,out_dttm=discharge_dttm,device_category="Room Air")]
a[hospitalization_id %in% c("h1","h3","h6","h7"),device_category:="IMV"]
a[hospitalization_id=="h7",recorded_dttm:=index-200*86400]
a <- a[hospitalization_id!="h9"]
a[hospitalization_id=="h11",`:=`(device_category="imv",recorded_dttm=index+86400)]
r <- build_prior_imv_nco(cohort,cw,h,a,index-500*86400,index+10*86400)
c <- r$cohort
stopifnot(c[patient_id=="p1",prior_imv]==1L,c[patient_id=="p2",prior_imv]==0L,
 c[patient_id=="p3",prior_imv]==0L,c[patient_id=="p4",prior_imv]==1L,
 is.na(c[patient_id=="p5",prior_imv]),is.na(c[patient_id=="p6",prior_imv]),
 all(c[patient_id %in% c("p1","p2","p3","p4"),nco_eligible]))
late <- build_prior_imv_nco(cohort,cw,h,a,index-300*86400,index+10*86400)$cohort
stopifnot(!any(late$nco_eligible))
bad <- rbind(h,copy(h[1])[,discharge_dttm:=discharge_dttm+86400])
stopifnot(inherits(try(build_prior_imv_nco(cohort,cw,bad,a,index-500*86400,index+10*86400),silent=TRUE),"try-error"))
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
cat("PASS: IMV chronology, connected-transfer exclusion, missing respiratory history, coverage truncation, conflicting IDs, sparse controls and paired covariance.\n")
# Noninvasive devices never count as IMV; unknowns do not become negatives.
b <- copy(a)
b[hospitalization_id=='h1',device_category:='CPAP']
b[hospitalization_id=='h5',device_category:='NIPPV']
z <- build_prior_imv_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=='p1',prior_imv]==0L,z[patient_id=='p3',prior_imv]==0L)
b[hospitalization_id=='h1',device_category:='Other']
z <- build_prior_imv_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(is.na(z[patient_id=='p1',prior_imv]))
b <- rbind(a,copy(a[hospitalization_id=='h1'])[,device_category:='Other'])
z <- build_prior_imv_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=='p1',prior_imv]==1L,z[patient_id=='p1',prior_imv_blocks]==1L)
b <- copy(a);b[hospitalization_id=='h7',recorded_dttm:=index-365*86400]
z <- build_prior_imv_nco(cohort,cw,h,b,index-500*86400,index+10*86400)$cohort
stopifnot(z[patient_id=='p4',prior_imv]==1L)
cat('PASS: CPAP/NIPPV exclusion, unknown devices, positive preservation, deduplication and 365-day boundary.\n')
one <- data.table(patient_id='one',hospital_block_id='index',admission_dttm=index)
hh <- data.table(patient_id='one',hospitalization_id='index',admission_dttm=index,discharge_dttm=index+86400)
empty_resp <- data.table(hospitalization_id=character(),recorded_dttm=as.POSIXct(character(),tz='UTC'),device_category=character())
x <- build_prior_imv_nco(one,data.table(hospitalization_id='index'),hh,empty_resp,index-500*86400,index+86400)$cohort
stopifnot(x$prior_imv==0L,x$nco_eligible)
hh <- rbind(hh,data.table(patient_id='one',hospitalization_id='prior',admission_dttm=index-30*86400,discharge_dttm=index-28*86400))
x <- build_prior_imv_nco(one,data.table(hospitalization_id='index'),hh,empty_resp,index-500*86400,index+86400)$cohort
stopifnot(is.na(x$prior_imv),!x$nco_eligible)
cat('PASS: no prior admission differs from an admission with missing respiratory history.\n')
