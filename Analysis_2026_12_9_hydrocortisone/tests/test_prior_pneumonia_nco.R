#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"hospital_block_helpers.R"));source(file.path(root,"pneumonia_icd_helpers.R"))
source(file.path(root,"NCO/nco_helpers.R"))
index <- as.POSIXct("2025-06-01",tz="UTC")
cohort <- data.table(patient_id=paste0("p",1:8),hospital_block_id=paste0("index",1:8),admission_dttm=index)
h <- data.table(patient_id=rep(cohort$patient_id,each=2),hospitalization_id=paste0("h",1:16),
 admission_dttm=rep(c(index-30*86400,index),8),discharge_dttm=rep(c(index-28*86400,index+5*86400),8))
h[hospitalization_id=="h3",discharge_dttm:=index-4*3600]
h[hospitalization_id=="h7",admission_dttm:=index-400*86400]
cw <- data.table(hospitalization_id=paste0("h",seq(2,16,2)))
d <- h[,.(hospitalization_id,diagnosis_code="J18.9",diagnosis_code_format="ICD10CM",poa_present="yes")]
d[hospitalization_id=="h5",diagnosis_code:="J96.0"] # respiratory failure alone
# Missing historical records and indeterminate POA remain unknown.
d <- d[hospitalization_id!="h9"]
d[hospitalization_id=="h11",poa_present:=NA_character_]
d[hospitalization_id=="h13",poa_present:="no"]
d[hospitalization_id=="h15",`:=`(diagnosis_code="486",diagnosis_code_format="ICD9CM")]
build <- function(hh=h,dd=d,start=index-500*86400) build_prior_pneumonia_nco(cohort,cw,hh,dd,start,index+10*86400)
c <- build()$cohort
stopifnot(c[patient_id=="p1",prior_pneumonia]==1L,c[patient_id=="p2",prior_pneumonia]==0L,
 c[patient_id=="p3",prior_pneumonia]==0L,c[patient_id=="p4",prior_pneumonia]==0L,
 is.na(c[patient_id=="p5",prior_pneumonia]),is.na(c[patient_id=="p6",prior_pneumonia]),
 c[patient_id=="p7",prior_pneumonia]==0L,c[patient_id=="p8",prior_pneumonia]==1L)
stopifnot(!any(build(start=index-300*86400)$cohort$nco_eligible))
bad <- rbind(h,copy(h[1])[,discharge_dttm:=discharge_dttm+86400])
stopifnot(inherits(try(build(hh=bad),silent=TRUE),"try-error"))
# Positive takes precedence over missing/ambiguous extra diagnosis records.
b <- rbind(d,copy(d[1])[,poa_present:=NA_character_])
stopifnot(build(dd=b)$cohort[patient_id=="p1",prior_pneumonia]==1L)
# Window includes exactly day -365, but not older or ongoing/index-connected blocks.
b <- copy(h);b[hospitalization_id=="h1",admission_dttm:=index-365*86400]
stopifnot(build(hh=b)$cohort[patient_id=="p1",prior_pneumonia]==1L)
b[hospitalization_id=="h1",admission_dttm:=index-365*86400-1]
stopifnot(build(hh=b)$cohort[patient_id=="p1",prior_pneumonia]==0L)
b <- copy(h);b[hospitalization_id=="h1",discharge_dttm:=index+86400]
stopifnot(build(hh=b)$cohort[patient_id=="p1",prior_pneumonia]==0L)
b <- copy(h);b[hospitalization_id=="h1",discharge_dttm:=as.POSIXct(NA,tz="UTC")]
stopifnot(is.na(build(hh=b)$cohort[patient_id=="p1",prior_pneumonia]))
# Adjacent transfer components count as one historical pneumonia episode.
b <- rbind(h,copy(h[1])[,`:=`(hospitalization_id="transfer",admission_dttm=index-28*86400+3600,discharge_dttm=index-27*86400)])
bd <- rbind(d,copy(d[1])[,hospitalization_id:="transfer"])
stopifnot(build(hh=b,dd=bd)$cohort[patient_id=="p1",prior_pneumonia_blocks]==1L)
stopifnot(is.na(build(dd=d[0])$cohort[patient_id=="p1",prior_pneumonia]))
x <- data.table(hospitalization_id=as.character(1:8),diagnosis_code=c("J18.9","486","J96.0","U07.1","J69.0","J10.0","J18.9","J18.9"),
 diagnosis_code_format=c("ICD10CM","ICD9CM",rep("ICD10CM",4),"other","ICD10CM"),
 poa_present=c(rep("yes",7),"unknown"))
stopifnot(identical(classify_prior_pneumonia(x)$pneumonia_poa,c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,NA,NA)))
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

cat("PASS: prior POA pneumonia codes, episode chronology, transfers, missing diagnosis/POA, coverage, sparse cells and paired calibration.\n")
