#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"hospital_block_helpers.R"));source(file.path(root,"pneumonia_icd_helpers.R"));source(file.path(root,"NCO/nco_helpers.R"))
stopifnot(nrow(nco_registry())==6L)
stopifnot(format(nco_utc_time("2025-06-01T01:23:45Z"),"%H:%M:%S",tz="UTC")=="01:23:45")
d <- data.table(hospitalization_id=paste0("h",1:9),diagnosis_code=c("S52.501A","M80.00XA","S52.501S","S52.501D","820.8","I10","S72.001A","S72.001A","S72.001A"),
 diagnosis_code_format=c(rep("ICD10CM",4),"ICD9CM",rep("ICD10CM",4)),poa_present=TRUE)
stopifnot(identical(classify_historical_diagnoses(d,"traumatic_fracture")$nco_flag,c(TRUE,FALSE,FALSE,TRUE,TRUE,FALSE,TRUE,TRUE,TRUE)))
cause <- copy(d[7:9]);cause[,diagnosis_code:=c("W19.XXXA","X95.9XXA","I10")]
a <- classify_historical_diagnoses(rbind(d,cause),"accidental_injury")
stopifnot(a[hospitalization_id=="h7",any(nco_flag %in% TRUE)],
 !a[hospitalization_id=="h8",any(nco_flag %in% TRUE)],
 is.na(a[hospitalization_id=="h9" & code=="S72001A",nco_flag]))
index <- as.POSIXct("2025-06-01",tz="UTC")
c <- data.table(patient_id=paste0("p",1:8),hospital_block_id=paste0("b",1:8),admission_dttm=index)
cw <- data.table(hospitalization_id="index_encounter")
e <- data.table(patient_id=c$patient_id,event_id=paste0("e",1:8),event_type="vaccination",event_dttm=index-30*86400,
 status=c("administered","ordered","refused","completed","completed","unknown","administered","administered"))
e[4,event_dttm:=index+3600];e[5,event_dttm:=index-365*86400];e[7,event_dttm:=index-365*86400-1]
e[8,recorded_dttm:=index+86400]
cov <- data.table(patient_id="*",event_type="vaccination",coverage_start=index-500*86400,coverage_end=index+86400,complete_capture=TRUE)
build <- function(events=e,coverage=cov,endpoint="vaccination")build_prior_recorded_nco(c,cw,events,coverage,endpoint)
z <- build()$cohort
stopifnot(z[patient_id=="p1",prior_nco]==1L,z[patient_id=="p2",prior_nco]==0L,z[patient_id=="p3",prior_nco]==0L,
 z[patient_id=="p4",prior_nco]==0L,z[patient_id=="p5",prior_nco]==1L,is.na(z[patient_id=="p6",prior_nco]),
 z[patient_id=="p7",prior_nco]==0L,z[patient_id=="p8",prior_nco]==0L)
z <- build(coverage=data.table())$cohort
stopifnot(!any(z$nco_eligible),z[patient_id=="p1",prior_nco]==1L,is.na(z[patient_id=="p2",prior_nco]))
stopifnot(nrow(build(events=rbind(e,e))$nco_admissions)==2L)
bad <- rbind(e,copy(e[1])[,status:="refused"])
stopifnot(inherits(try(build(events=bad),silent=TRUE),"try-error"))
# Per-patient coverage: no assumption that an absent outpatient patient is negative.
partial <- copy(cov);partial[,patient_id:="p1"]
z <- build(coverage=partial)$cohort
stopifnot(z[patient_id=="p1",nco_eligible],!z[patient_id=="p2",nco_eligible])
# Completed colonoscopy requires screening evidence. A referral never counts.
s <- copy(e);s[,`:=`(event_type="screening_colonoscopy",status="completed",event_dttm=index-30*86400,
 recorded_dttm=as.POSIXct(NA,tz="UTC"),screening_intent=NA,code="45378",code_system="CPT")]
s[1,screening_intent:=TRUE];s[2,screening_intent:=FALSE];s[4,`:=`(code="G0121",code_system="HCPCS")]
s[5,`:=`(screening_intent=TRUE,status="scheduled")]
cov2 <- copy(cov);cov2[,event_type:="screening_colonoscopy"]
z <- build(events=s,coverage=cov2,endpoint="screening_colonoscopy")$cohort
stopifnot(z[patient_id=="p1",prior_nco]==1L,z[patient_id=="p2",prior_nco]==0L,
 is.na(z[patient_id=="p3",prior_nco]),z[patient_id=="p4",prior_nco]==1L,z[patient_id=="p5",prior_nco]==0L)
cat("PASS: fracture/accident phenotypes, actual event status/time, missing intent, duplicates, patient/domain coverage and unknown negatives.\n")
