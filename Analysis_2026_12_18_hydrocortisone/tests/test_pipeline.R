#!/usr/bin/env Rscript
# Synthetic integration test: creates no real patient data and never touches inputs.
suppressPackageStartupMessages({library(data.table);library(arrow)})
file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",file,fixed=TRUE))))
work <- file.path("/tmp",paste0("clif_dec9_",Sys.getpid()));dir.create(work)
data <- file.path(work,"data");dir.create(data)
Sys.unsetenv(c("NCO_EVENTS_PATH","NCO_EVENT_COVERAGE_PATH","NCO_HOSPITALIZATION_PATH","NCO_DIAGNOSIS_PATH","NCO_RESPIRATORY_PATH","NCO_CANDIDATES"))
source(file.path(root,"variable_rules.R"))
stopifnot(identical(screen_measurements(c(0,29,30,37,45,46),"temperature"),c(NA_real_,NA_real_,30,37,45,NA_real_)))
stopifnot(identical(screen_measurements(c(.5,50,2),"fio2"),c(.5,.5,NA_real_)))
stopifnot(identical(map_support(c("imv","nippv","cpap","high_flow_nc","room_air","face_mask","other")),
 c("imv","nippv_cpap","nippv_cpap","hfno","room_air","conventional_oxygen",NA_character_)))
set.seed(152026)
n <- 350L;t0 <- as.POSIXct("2024-01-15 12:00:00",tz="UTC")+seq_len(n)*86400
patient <- sprintf("p%04d",seq_len(n));hospital <- sprintf("h%04d",seq_len(n))
dead <- runif(n)<.23; deathhours <- sample(c(5,14,30,60,120,250,450,650),n,TRUE)
dischargehours <- sample(5:16,n,TRUE)*24
dischargehours[dead & seq_len(n)%%2==0] <- pmin(dischargehours[dead&seq_len(n)%%2==0],deathhours[dead&seq_len(n)%%2==0])
dischargehours[c(7,8)] <- 12;dead[c(7,8)] <- FALSE
write <- function(x,f)write_parquet(x,file.path(data,paste0("clif_",f,".parquet")))
write(data.table(patient_id=patient,sex_category=sample(c("male","female"),n,TRUE),race_category="White",ethnicity_category="Not Hispanic",
 death_dttm=as.POSIXct(ifelse(dead,as.numeric(t0)+deathhours*3600,NA_real_),origin="1970-01-01",tz="UTC")),"patient")
sites <- rep(c("JHH","BMC","SMH","HCG","SUB"),length.out=n)
write(data.table(patient_id=patient,hospitalization_id=hospital,admission_dttm=t0-4*3600,
 discharge_dttm=t0+dischargehours*3600,age_at_admission=sample(25:90,n,TRUE),admission_type_category="ed",
 discharge_category=ifelse(dead&deathhours==dischargehours,"expired",ifelse(seq_len(n)%%17==0,"hospice","home")),hospital_id=sites),"hospitalization")
dx <- data.table(hospitalization_id=hospital,diagnosis_code="J18.9",diagnosis_code_format="ICD10CM",diagnosis_primary=TRUE,poa_present=TRUE)
chronic <- data.table(hospitalization_id=hospital,diagnosis_code=sample(c("J44","E1165","D80","C78","C90","I50","N18","I10"),n,TRUE),
 diagnosis_code_format="ICD10CM",diagnosis_primary=FALSE,poa_present=TRUE)
covid <- copy(dx[1:2]); covid[,diagnosis_code:="U07.1"]; covid[2,poa_present:=FALSE]
write(rbind(dx,chronic,covid),"hospital_diagnosis")
write(data.table(patient_id=patient,start_dttm=t0-3600,code_status_category="full"),"code_status")
write(data.table(hospitalization_id=hospital,admin_dttm=t0-3600,med_category="norepinephrine",med_dose=0,
 med_dose_unit="mcg/kg/min",mar_action_category="stopped"),"medication_admin_continuous")
write(data.table(hospitalization_id=hospital,hospital_id=sites,in_dttm=t0-4*3600,out_dttm=t0+dischargehours*3600,
 location_category=sample(c("icu","ed","ward"),n,TRUE)),"adt")
vitals <- labs <- respiratory <- assessment <- list()
for(i in seq_len(n)) {
 hours <- seq(0,dischargehours[i],6)
 support <- c("imv","nippv","high_flow_nc")[(i%%3)+1]
 if(i==5)support<-"high_flow_nc"
 device <- ifelse(hours<48,support,ifelse(hours<96,"nasal_cannula","room_air"))
 if(i==5)device[]<-"high_flow_nc"
 respiratory[[i]] <- data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]+hours*3600,
  device_category=device,fio2_set=ifelse(hours<48,.6,.3),lpm_set=40,tracheostomy=FALSE)
 sp <- if(i==5)98 else if(i==6)99 else 95
 temp_hours <- c(-1,hours)
 if(i==2)temp_hours<-c(2,hours[hours>0])
 if(i==3)temp_hours<-numeric()
 temp <- data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]+temp_hours*3600,vital_category="temp_c",
 vital_value=36.8+rnorm(length(temp_hours),0,.7))
 if(i==1)temp<-rbind(temp,data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i],vital_category="temp_c",vital_value=0))
 vitals[[i]] <- rbind(temp,data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]+hours*3600,vital_category="spo2",vital_value=sp),
  data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]+hours*3600,vital_category="map",vital_value=70+runif(length(hours),0,30)),
  data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]-3600,vital_category="weight_kg",vital_value=80))
 lh <- c(-1,if(dischargehours[i]>=24)seq(24,dischargehours[i],24) else numeric()); cats<-c("wbc","glucose_serum","albumin","platelet_count","bilirubin_total","creatinine","lactate","ph_arterial","pco2_arterial")
 lab <- CJ(h=lh,lab_category=cats)
 lab[,lab_value_numeric:=fcase(lab_category=="wbc",10+runif(.N,0,10),lab_category=="glucose_serum",100+runif(.N,0,150),
  lab_category=="albumin",2+runif(.N,0,2),lab_category=="platelet_count",100+runif(.N,0,200),lab_category=="bilirubin_total",runif(.N,.3,2),
  lab_category=="creatinine",runif(.N,.5,3),lab_category=="lactate",1,lab_category=="ph_arterial",7.3,default=45)]
 lab[,`:=`(hospitalization_id=hospital[i],lab_collect_dttm=t0[i]+h*3600)];lab[,h:=NULL]
 if(i==4)lab[lab_category=="glucose_serum",lab_value_numeric:=2007]
 labs[[i]]<-lab
 assessment[[i]]<-data.table(hospitalization_id=hospital[i],recorded_dttm=t0[i]+hours*3600,assessment_category="gcs_total",numerical_value=sample(10:15,length(hours),TRUE))
}
extra_vitals <- rbindlist(lapply(seq_len(n),function(i) data.table(
 hospitalization_id=hospital[i],recorded_dttm=t0[i]-3600,
 vital_category=c("resp_rate","heart_rate","sbp"),vital_value=c(15+i%%25,70+i%%40,100+i%%45))))
write(rbind(rbindlist(vitals),extra_vitals),"vitals");write(rbindlist(labs),"labs");r <- rbindlist(respiratory)
r[,peep_set:=ifelse(device_category%in%c("imv","nippv"),5+seq_len(.N)%%10,NA_real_)]
r[,lpm_set:=ifelse(device_category=="high_flow_nc",30+seq_len(.N)%%30,NA_real_)]
write(r,"respiratory_support");write(rbindlist(assessment),"patient_assessments")
group <- sample(c("early","late","never"),n,TRUE)
init <- ifelse(group=="early",runif(n,.5,23),ifelse(group=="late",runif(n,30,150),800))
med <- data.table(hospitalization_id=hospital,admin_dttm=t0+init*3600,med_group="steroid",med_category="hydrocortisone",
 med_route_category="iv",med_dose=50,med_dose_unit="mg",mar_action_category="given")
med[7,mar_action_category:="not_given"]
med[8,admin_dttm:=t0[8]+6*3600]
write(med,"medication_admin_intermittent")
# Historical source fixture: non-pneumonia admissions, ED origins, fracture and support evidence.
old_h <- as.data.table(read_parquet(file.path(data,"clif_hospitalization.parquet")))
old_a <- as.data.table(read_parquet(file.path(data,"clif_adt.parquet")))
prior_h <- copy(old_h[seq_len(.N)%%5L!=0L])
prior_h[, `:=`(hospitalization_id=paste0("prior_",hospitalization_id),
 admission_dttm=admission_dttm-100*86400,discharge_dttm=admission_dttm-98*86400,
 discharge_category="home",admission_type_category=rep(c("ed","direct","transfer"),length.out=.N))]
prior_a <- prior_h[,.(hospitalization_id,hospital_id,in_dttm=admission_dttm,out_dttm=discharge_dttm,
 location_category=rep(c("icu","ward"),length.out=.N))]
anchor_h <- copy(old_h[1]);anchor_h[,`:=`(patient_id="source_anchor",hospitalization_id="source_anchor",
 admission_dttm=as.POSIXct("2022-01-01",tz="UTC"),discharge_dttm=as.POSIXct("2022-01-03",tz="UTC"))]
anchor_a <- anchor_h[,.(hospitalization_id,hospital_id,in_dttm=admission_dttm,out_dttm=discharge_dttm,location_category="ward")]
write(rbind(old_h,prior_h,anchor_h),"hospitalization")
write(rbind(old_a,prior_a,anchor_a),"adt")
old_dx <- as.data.table(read_parquet(file.path(data,"clif_hospital_diagnosis.parquet")))
prior_dx <- prior_h[,.(hospitalization_id,diagnosis_code="I10",
 diagnosis_code_format="ICD10CM",diagnosis_primary=TRUE,poa_present=TRUE)]
anchor_dx <- anchor_h[,.(hospitalization_id,diagnosis_code="I10",diagnosis_code_format="ICD10CM",diagnosis_primary=TRUE,poa_present=TRUE)]
injury_dx <- prior_dx[seq_len(.N)%%3L==0L];injury_dx[,diagnosis_code:="S52.501A"]
accident_dx <- copy(injury_dx);accident_dx[,diagnosis_code:="W19.XXXA"]
write(rbindlist(list(old_dx,prior_dx,anchor_dx,injury_dx,accident_dx),fill=TRUE),"hospital_diagnosis")
old_r <- as.data.table(read_parquet(file.path(data,"clif_respiratory_support.parquet")))
prior_r <- prior_h[,.(hospitalization_id,recorded_dttm=admission_dttm+3600,
 device_category=rep(c("imv","room_air","nasal_cannula","nippv","high_flow_nc","cpap"),length.out=.N))]
write(rbindlist(list(old_r,prior_r),fill=TRUE),"respiratory_support")

Sys.setenv(COVID_POLICY="include",TREATMENT_GRACE_HOURS=24,CLIF_DATA_CUTOFF_DATE="2026-10-31")
run <- function(script,args) {
 log <- file.path(work,paste0(substr(script,1,2),".log"))
 status<-system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(root,script)),vapply(args,shQuote,character(1))),stdout=log,stderr=log)
 if(status!=0){cat(readLines(log),sep="\n");stop("Failed: ",script,"; fixture: ",work)}
}
cohort<-file.path(work,"cohort");profile<-file.path(work,"profile");candidate<-file.path(work,"candidate");treatment<-file.path(work,"treatment")
run("01_build_adult_pneumonia_cohort.R",c(data,cohort))
c<-as.data.table(read_parquet(file.path(cohort,"adult_pneumonia_cohort.parquet")))
stopifnot(!"p0005"%in%c$patient_id,nrow(c)==n-1)
stopifnot(c[patient_id=="p0001",covid_poa]==1L,c[patient_id=="p0002",covid_poa]==0L)
Sys.setenv(COVID_POLICY="exclude")
exclude_cohort <- file.path(work,"cohort_covid_excluded")
run("01_build_adult_pneumonia_cohort.R",c(data,exclude_cohort))
ce <- as.data.table(read_parquet(file.path(exclude_cohort,"adult_pneumonia_cohort.parquet")))
stopifnot(setequal(ce$hospital_block_id,c[patient_id!="p0001",hospital_block_id]),
          all(ce$covid_poa==0L),nrow(ce)==nrow(c)-1L)
Sys.setenv(COVID_POLICY="include")

design01 <- fread(file.path(cohort,"adult_pneumonia_cohort_design.csv"))
stopifnot(as.numeric(design01[parameter=="hfno_spo2_max",value])==97)
run("02_profile_glucocorticoid_sources.R",c(data,profile))
run("03_extract_candidate_steroid_administrations.R",c(data,cohort,candidate))
run("04_define_steroid_treatment.R",c(candidate,cohort,treatment,"24"))
eda<-file.path(work,"eda");eda_sensitive<-file.path(work,"eda_sensitive")
run("05_cohort_summary_eda.R",c(data,cohort,treatment,eda,"1","2026-10-31",eda_sensitive))
result<-file.path(work,"result")
run("07_prepare_and_run_five_methods.R",c(data,cohort,treatment,result,"2026-10-31"))
long<-as.data.table(read_parquet(file.path(result,"sensitive","analysis","pneumonia_ccw_long.parquet")))
primary <- as.data.table(read_parquet(file.path(result,"sensitive","analysis","pneumonia_ccw_cohort.parquet")))
stopifnot(primary[post_discharge_death_ignored & !grepl("hospice|expired",tolower(discharge_category)),all(delta==0L)],
          primary[event_type=="hospice_discharge",sum(delta==1L)]>0L)
stopifnot(setequal(list.dirs(result,full.names=FALSE,recursive=FALSE),c("aggregate","sensitive")))
overall <- fread(file.path(eda,"cohort_overall_summary.csv"))
stopifnot(as.integer(overall[parameter=="outcome_within_28d_n",value])==sum(primary$delta))
timing <- fread(file.path(eda,"outcome_and_treatment_six_hour_counts.csv"))
stopifnot(sum(timing[event_type=="In-hospital death or hospice discharge",n_reportable])==sum(primary$delta))
stopifnot(!any(grepl("^(ph|paco2|support_score)(_|$)",names(long))))
stopifnot(all(is.na(long$sf_ratio[long$spo2>97])))
estimates <- fread(file.path(result,"aggregate","analysis","five_method_results.csv"))
stopifnot(nrow(estimates)==5,all(is.finite(as.matrix(estimates[,.(risk_difference,risk_ratio,rmst_difference_days)]))))
fill<-as.data.table(read_parquet(file.path(result,"sensitive","analysis","adjacent_fill_rows_temperature.parquet")))
b2<-c[patient_id=="p0002",hospital_block_id]
stopifnot(fill[hospital_block_id==b2&m==1,future],fill[hospital_block_id==b2&m==1,distance_hours]==2)
b1<-c[patient_id=="p0001",hospital_block_id]
stopifnot(long[hospital_block_id==b1&m==1,temperature]>=30)
spec<-fread(file.path(result,"aggregate","analysis","ipcw_model_specification.csv"))
stopifnot(!any(grepl("support_score|paco2|^ph_|sf_ratio_model|sf_ratio_missing",spec$term)),
 any(grepl("^sf_",spec$term)),all(is.na(long$sf_ratio[long$spo2>97])))
states<-fread(file.path(eda,"respiratory_support_proportions_full_cohort.csv"))
stopifnot(all(abs(states[,sum(proportion),by=.(site,hours)]$V1-1)<1e-10))
# Step 05 trajectories must use the same observed treatment groups as 07.
split_dir <- file.path(eda,"support_by_treatment")
split <- fread(file.path(split_dir,"respiratory_support_by_treatment.csv"))
stopifnot(!any(c("patient_id","hospital_block_id","hospitalization_id")%in%names(split)),
 all(abs(split[,sum(proportion),by=.(site,treatment_group,hours)]$V1-1)<1e-10))
split_n <- unique(split[site=="All sites",.(treatment_group,denominator)])
stopifnot(split_n[treatment_group=="Early treated",denominator]==sum(primary$S<=4),
 split_n[treatment_group=="Comparison",denominator]==sum(primary$S>4))
for (window in c(96,672)) for (scope in c("overall","by_site"))
 stopifnot(file.exists(file.path(eda,"figures","support_by_treatment",paste0("respiratory_support_by_treatment_",scope,"_",window,"h.png"))))
diag<-readRDS(file.path(result,"sensitive","analysis","weight_diagnostics_patient_level.rds"))
stopifnot(primary[patient_id=="p0007",early_alive_discharge_untreated],
  !primary[patient_id=="p0008",early_alive_discharge_untreated])
component <- diag$site_components[[primary[patient_id=="p0007",site]]]
source(file.path(root,"06_generalized_five_methods.R"))
prepared <- g6_prepare_data(as.data.frame(long),"site","hospital_block_id","m","event_m","censor_m","init_m",NULL,
  diag$config$baseline,diag$config$tv,diag$config$horizon,diag$config$lag_initial)$data
uid <- as.character(unique(prepared$.uid[prepared$patient_id=="p0007"]))
i <- match(uid,component$uid)
stopifnot(all(component$R1[i,]),all(component$R0[i,]),
  all(component$raw_W1[i,2:112]==component$raw_W1[i,2]),
  all(component$raw_W0[i,2:112]==component$raw_W0[i,2]))
for(component in diag$site_components) {
 late<-which(component$S>diag$config$tau&component$S<=diag$config$horizon)
 for(i in late)stopifnot(component$R0[i,component$S[i]])
 # With no natural censoring, adherence weights freeze after grace.
 stopifnot(all(abs(component$raw_W0[,5]-component$raw_W0[,4])<1e-10))
}
# Configurability check: same source/qualifying doses, fresh 96-hour analysis.
Sys.setenv(TREATMENT_GRACE_HOURS=96)
result96 <- file.path(work,"result96")
run("07_prepare_and_run_five_methods.R",c(data,cohort,treatment,result96,"2026-10-31"))
diag96 <- readRDS(file.path(result96,"sensitive","analysis","weight_diagnostics_patient_level.rds"))
stopifnot(diag96$config$tau==16L)
late96 <- 0L
for(component in diag96$site_components) {
 late <- which(component$S>16 & component$S<=112)
 late96 <- late96+length(late)
 for(i in late)stopifnot(component$R0[i,component$S[i]])
 stopifnot(all(abs(component$raw_W0[,17]-component$raw_W0[,16])<1e-10))
}
stopifnot(late96>0)
spec <- fread(file.path(result,"aggregate","analysis","ipcw_model_specification.csv"))
stopifnot(all(c("severity_resp_rate_model","severity_peep_set_model")%in%names(long)))
design <- readRDS(file.path(result,"sensitive","analysis","analysis_design.rds"))
stopifnot(identical(design$initiation_confounder_specification,"Analysis_2026_12_2"))
init_terms <- diag$config$terms$initiation_denominator
stopifnot(identical(init_terms,design$initiation_terms),
 !any(grepl("severity_|covid_poa|copd_exacerbation_poa|asthma_exacerbation_poa",init_terms)),
 any(grepl("temperature_model",init_terms)),any(grepl("lag_temperature_model",init_terms)))
# No independently fitted local CCW/meta-analysis is produced or required.
stopifnot(!dir.exists(file.path(result,"aggregate","local_ccw_meta")))
qual <- as.data.table(read_parquet(file.path(treatment,"qualifying_steroid_administrations.parquet")))
stopifnot(all(qual$med_category_clean=="hydrocortisone"),all(qual$dose_mg>=50),all(qual$med_route_clean=="iv"))
figures <- list.files(work,pattern="\\.(png|pdf)$",recursive=TRUE,full.names=TRUE)
stopifnot(length(figures)>0,all(grepl("/figures/",figures)),
 !any(grepl("plot_treatment_timing|plot_outcome_timing",figures)),
 !dir.exists(file.path(result,"aggregate","analysis","figures","plots")))
method_figures <- list.files(file.path(result,"aggregate","analysis","figures"),recursive=TRUE)
stopifnot(!any(grepl("screened_time_ranges|respiratory_support_",method_figures)))
Sys.setenv(NCO_BOOTSTRAP_REPS=30,NCO_MIN_CELL_N=2,NCO_COVERAGE_START_DATE="2022-01-01")
run("NCO/09_historical_nco_panel.R",c(result,data))
run("09_prepare_paper_outputs.R",c(result,cohort))
nco_terms <- fread(file.path(result,"aggregate","nco_panel","diagnostics","initiation_model_terms.csv"))$term
stopifnot(identical(nco_terms,diag$config$terms$initiation_denominator))
nco <- fread(file.path(result,"aggregate","nco_panel","summaries","beta_nco_tests.csv"))
summary <- fread(file.path(result,"aggregate","nco_panel","summaries","candidate_summary.csv"))
stopifnot(nrow(summary)==4L,all(summary$eligible_patients>0L),all(c("hospitalization","ed_hospitalization","respiratory_support","traumatic_fracture") %in% summary$nco))
stopifnot(nrow(nco)==12L,setequal(nco$tolerance,c(.05,.10,.20)),sum(nco$primary_margin)==4L,
 all(nco$diagnostic_version=="baseline_standardized_initiation_v1"))
for(id in summary$nco) {
 hist <- as.data.table(read_parquet(file.path(result,"sensitive","nco_panel",id,"prior_nco_cohort.parquet")))
 stopifnot(all(hist$window_end==hist$index_dttm-48*3600),
   all(hist[prior_nco==1,last_nco_evidence]<=hist[prior_nco==1,window_end]))
 config <- fread(file.path(result,"aggregate","nco_panel","candidates",id,"diagnostics","nco_run_configuration.csv"))
 stopifnot(config[parameter=="minimum_gap_before_t0_hours",value]=="48")
}
paper <- file.path(result,"aggregate","paper")
stopifnot(file.exists(file.path(paper,"text","cohort_description_and_results.txt")),
 nrow(fread(file.path(paper,"tables","table2_effect_estimates.csv")))==5L,
 file.exists(file.path(paper,"tables","table3_nco_diagnostics.csv")),
 file.exists(file.path(paper,"figures","method_rd_main.pdf")))
# Structural and rendered plot verification is separate from numerical checks.
source(file.path(root,"paper_plot_helpers.R"))
p <- clean_paper_plot(ggplot2::ggplot()+ggplot2::labs(title="Keep",subtitle="Drop",caption="Drop",tag="Drop"))
stopifnot(is.null(p$labels$subtitle),is.null(p$labels$caption),is.null(p$labels$tag),p$labels$title=="Keep")
cat("PASS: hydrocortisone enhanced 01--07 pipeline with historical NCO panel and paper outputs, December 2 cohort, composite endpoint agreement across EDA/methods, two-folder outputs, 24h/96h strategies, and weight diagnostics.\nFixture/output: ",work,"\n",sep="")
