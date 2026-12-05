#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(arrow);library(data.table)})
f<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]);root<-dirname(dirname(normalizePath(gsub('~+~',' ',f,fixed=TRUE))))
a<-commandArgs(TRUE);if(!length(a))stop('Supply a synthetic test_pipeline.R fixture directory')
w<-tempfile('dec2_rules_');dir.create(w);d<-file.path(w,'data');dir.create(d)
file.copy(list.files(file.path(a[1],'data'),full.names=TRUE),d)
read<-function(n)as.data.table(read_parquet(file.path(d,paste0('clif_',n,'.parquet'))))
write<-function(x,n)write_parquet(x,file.path(d,paste0('clif_',n,'.parquet')))
h<-read('hospitalization');t0<-setNames(as.numeric(h$admission_dttm)+4*3600,h$hospitalization_id)
dx<-read('hospital_diagnosis');dx[hospitalization_id=='h0009'&diagnosis_code=='J18.9',diagnosis_code:='U07.1'];write(dx,'hospital_diagnosis')
l<-read('labs');l[hospitalization_id%in%c('h0012','h0015','h0018','h0027','h0030')&lab_category=='lactate',lab_value_numeric:=5];write(l,'labs')
p<-read('medication_admin_continuous')
for(i in c(15,18,21,24,27,30)) {
 id<-sprintf('h%04d',i);dose<-switch(as.character(i),'15'=.1,'18'=0,'21'=.1,'24'=.3,'27'=.25,'30'=8)
 p[hospitalization_id==id,`:=`(med_dose=dose,mar_action_category='verify',med_dose_unit=if(i==30)'mcg/min' else 'mcg/kg/min')]
}
write(p,'medication_admin_continuous')
v<-read('vitals');v<-v[!(hospitalization_id=='h0030'&vital_category=='weight_kg')]
v<-rbind(v,data.table(hospitalization_id='h0030',recorded_dttm=as.POSIXct(t0[['h0030']]+3600,origin='1970-01-01',tz='UTC'),vital_category='weight_kg',vital_value=80));write(v,'vitals')
cs<-read('code_status');cs[patient_id=='p0033',`:=`(start_dttm=start_dttm-10*86400,code_status_category='dnr')];write(cs,'code_status')
r<-read('respiratory_support')
for(id in c('h0010','h0013')) {
 first<-copy(r[hospitalization_id==id][1]);first[,`:=`(device_category='high_flow_nc',fio2_set=NA_real_)]
 later<-copy(first);later[,`:=`(recorded_dttm=recorded_dttm+2*3600,fio2_set=.6)]
 r<-rbind(r[hospitalization_id!=id],first,later)
 v<-v[!(hospitalization_id==id&vital_category=='spo2')]
 v<-rbind(v,data.table(hospitalization_id=id,recorded_dttm=as.POSIXct(t0[[id]]+if(id=='h0013')3*3600 else 0,origin='1970-01-01',tz='UTC'),vital_category='spo2',vital_value=95))
}
write(r,'respiratory_support');write(v,'vitals')
write_parquet(data.table(hospitalization_id=character(),admin_dttm=as.POSIXct(character(),tz="UTC"),
 med_group=character(),med_route_category=character(),mar_action_category=character()),
 file.path(d,"clif_medication_admin_intermittent.parquet"))
log<-file.path(w,'01.log');out<-file.path(w,'cohort')
status<-system2(file.path(R.home('bin'),'Rscript'),c(shQuote(file.path(root,'01_build_adult_pneumonia_cohort.R')),shQuote(d),shQuote(out)),stdout=log,stderr=log)
if(status!=0){cat(readLines(log),sep='\n');stop('01 failed')}
x<-as.data.table(read_parquet(file.path(out,'adult_pneumonia_cohort.parquet')))
stopifnot(all(c('p0009','p0012','p0018','p0021','p0027','p0013')%in%x$patient_id),
 !any(c('p0015','p0024','p0030','p0033','p0010')%in%x$patient_id))
z<-as.data.table(read_parquet(file.path(out,'adult_pneumonia_respiratory_eligibility.parquet')))
cw<-as.data.table(read_parquet(file.path(out,'hospital_block_crosswalk_all.parquet')))
z<-merge(z,unique(cw[,.(hospital_block_id,patient_id)]),by='hospital_block_id')
stopifnot(z[patient_id=='p0030',weight_after_time_zero],z[patient_id=='p0030',exclude_high_lactate]==1L)
source(file.path(root,'pneumonia_icd_helpers.R'))
codes<-c('A37.00','A48.1','B25.0','B44.0','U07.1','B97.29','B95.3','A40.3','J17.9')
stopifnot(all(classify_pneumonia_icd(codes,rep('ICD10CM',length(codes)))$is_qualifying_pneumonia_code==1L))
cat('PASS: added codes, prior FiO2, post weight fallback, zero pressor, targeted lactate, exact .25, and historical code status.\n')
