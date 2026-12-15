#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
source(file.path(root,"hospital_block_helpers.R"));source(file.path(root,"pneumonia_icd_helpers.R"));source(file.path(root,"NCO/nco_helpers.R"))
stopifnot(setequal(nco_registry()$endpoint,c("hospitalization","ed_hospitalization","respiratory_support","traumatic_fracture")))
t0 <- as.POSIXct("2025-06-01",tz="UTC");cutoff <- t0-48*3600
c <- data.table(patient_id=paste0("p",1:12),hospital_block_id=paste0("index",1:12),admission_dttm=t0-4*3600,index_dttm=t0)
c[patient_id=="p5",admission_dttm:=t0-7*86400]
prior <- c[,.(patient_id,hospitalization_id=paste0("prior",patient_id),admission_dttm=t0-10*86400,
 discharge_dttm=t0-5*86400,admission_type_category="ed")]
prior[patient_id=="p1",discharge_dttm:=cutoff]
prior[patient_id=="p2",discharge_dttm:=cutoff+1]
prior[patient_id=="p3",discharge_dttm:=cutoff-1]
prior[patient_id=="p4",admission_dttm:=t0-365*86400-1]
prior[patient_id=="p5",discharge_dttm:=t0-8*86400]
prior[patient_id=="p6",admission_type_category:="direct"]
prior[patient_id=="p7",admission_type_category:=NA_character_]
index <- c[,.(patient_id,hospitalization_id=paste0("current",patient_id),admission_dttm,discharge_dttm=t0+86400,admission_type_category="ed")]
h <- rbind(prior,index);cw <- index[,.(hospitalization_id)]
d <- prior[,.(hospitalization_id,diagnosis_code="S52.501A",diagnosis_code_format="ICD10CM",poa_present=TRUE)]
d[hospitalization_id=="priorp10",diagnosis_code:="M80.00XA"]
d[hospitalization_id=="priorp11",poa_present:=NA]
r <- prior[,.(hospitalization_id,recorded_dttm=admission_dttm+3600,device_category="imv")]
r[hospitalization_id=="priorp1",recorded_dttm:=cutoff]
r[hospitalization_id=="priorp5",device_category:="room_air"]
r <- r[hospitalization_id!="priorp8"]
r[hospitalization_id=="priorp9",recorded_dttm:=t0-20*86400]
r <- rbind(r,data.table(hospitalization_id="currentp5",recorded_dttm=t0-3*86400,device_category="imv"))
build <- function(endpoint,hh=h,dd=d,rr=r,cc=c,start=t0-500*86400)
 build_historical_nco(cc,cw,hh,dd,rr,start,t0+86400,endpoint)
x <- build("hospitalization")$cohort
stopifnot(x[patient_id=="p1",prior_nco]==1L,x[patient_id=="p2",prior_nco]==0L,
 x[patient_id=="p3",prior_nco]==1L,x[patient_id=="p4",prior_nco]==0L,
 all(x$window_end==cutoff),all(x$window_start==t0-365*86400),
 all(x[prior_nco==1L,last_nco_evidence]<=cutoff))
# The T0-48h boundary is inclusive, independent of index admission time.
b <- copy(h);b[hospitalization_id=="priorp4",admission_dttm:=t0-365*86400]
stopifnot(build("hospitalization",hh=b)$cohort[patient_id=="p4",prior_nco]==1L)
x <- build("ed_hospitalization")$cohort
stopifnot(x[patient_id=="p6",prior_nco]==0L,is.na(x[patient_id=="p7",prior_nco]))
# A subsequent ED transfer does not redefine direct origin.
transfer <- copy(prior[patient_id=="p6"])[,`:=`(hospitalization_id="transfer",admission_type_category="ed",
 admission_dttm=t0-5*86400+3600,discharge_dttm=t0-4*86400)]
stopifnot(build("ed_hospitalization",hh=rbind(h,transfer))$cohort[patient_id=="p6",prior_nco]==0L)
x <- build("respiratory_support")$cohort
stopifnot(x[patient_id=="p1",prior_nco]==1L,x[patient_id=="p1",days_since_last_nco]==2,
 x[patient_id=="p2",prior_nco]==0L,x[patient_id=="p5",prior_nco]==0L,
 is.na(x[patient_id=="p8",prior_nco]),is.na(x[patient_id=="p9",prior_nco]))
for(device in c("imv","nippv","cpap","high_flow_nc")) {
 rr <- copy(r);rr[hospitalization_id=="priorp12",device_category:=device]
 stopifnot(build("respiratory_support",rr=rr)$cohort[patient_id=="p12",prior_nco]==1L)
}
for(device in c("room_air","nasal_cannula","face_mask","trach_collar")) {
 rr <- copy(r);rr[hospitalization_id=="priorp12",device_category:=device]
 stopifnot(build("respiratory_support",rr=rr)$cohort[patient_id=="p12",prior_nco]==0L)
}
# Future/missing/out-of-hospital respiratory observations cannot establish support.
rr <- copy(r);rr[hospitalization_id=="priorp12",recorded_dttm:=cutoff+1]
stopifnot(is.na(build("respiratory_support",rr=rr)$cohort[patient_id=="p12",prior_nco]))
x <- build("traumatic_fracture")$cohort
stopifnot(x[patient_id=="p10",prior_nco]==0L,is.na(x[patient_id=="p11",prior_nco]))
missing <- d[hospitalization_id!="priorp12"]
stopifnot(is.na(build("traumatic_fracture",dd=missing)$cohort[patient_id=="p12",prior_nco]))
x <- build("hospitalization",start=t0-300*86400)$cohort
stopifnot(!any(x$nco_eligible))
# Unknown source fields/dates cannot manufacture a negative; known positives dominate ambiguity.
bad <- copy(h);bad[hospitalization_id=="priorp12",discharge_dttm:=as.POSIXct(NA,tz="UTC")]
stopifnot(is.na(build("hospitalization",hh=bad)$cohort[patient_id=="p12",prior_nco]))
extra <- copy(prior[patient_id=="p12"])[,`:=`(hospitalization_id="older",admission_dttm=t0-30*86400,discharge_dttm=t0-29*86400)]
extra_r <- data.table(hospitalization_id="older",recorded_dttm=t0-30*86400+3600,device_category="nippv")
stopifnot(build("respiratory_support",hh=rbind(h,extra),rr=rbind(r,extra_r))$cohort[patient_id=="p12",prior_nco]==1L)
conflict <- rbind(h,copy(h[1])[,discharge_dttm:=discharge_dttm+3600])
stopifnot(inherits(try(build("hospitalization",hh=conflict),silent=TRUE),"try-error"))
cc <- copy(c);cc[,index_dttm:=NULL]
stopifnot(inherits(try(build("hospitalization",cc=cc),silent=TRUE),"try-error"))
code_fixture <- data.table(hospitalization_id=as.character(1:5),diagnosis_code=c("S52.501A","S52.501S","M80.00XA","820.8","I10"),
 diagnosis_code_format=c("ICD10CM","ICD10CM","ICD10CM","ICD9CM","ICD10CM"),poa_present=TRUE)
stopifnot(identical(classify_traumatic_fracture(code_fixture)$nco_flag,c(TRUE,FALSE,FALSE,TRUE,FALSE)))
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
cat("PASS: four hospital-history NCOs, inclusive T0-48h cutoff, transfers, observed respiratory modes, unknowns and paired calibration.\n")
# A source with only the current encounters has no qualifying prior block.
for(id in nco_registry()$endpoint) {
 empty_history <- build(id,hh=index,dd=d[0],rr=r[0])$cohort
 stopifnot(all(empty_history$prior_nco==0L))
}
cat("PASS: no-prior-episode cases complete for all four NCOs.\n")
