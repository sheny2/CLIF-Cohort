suppressPackageStartupMessages(library(data.table))
f<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]);root<-dirname(dirname(normalizePath(gsub('~+~',' ',f,fixed=TRUE))))
source(file.path(root,'protocol_helpers.R'));source(file.path(root,'pneumonia_icd_helpers.R'))
codes<-c('J18.9','J12.82','A37.01','A37.00','A48.1','U07.1','B97.29','B95.3','A40.3')
stopifnot(identical(classify_pneumonia_icd(codes,rep('ICD10CM',length(codes)))$is_qualifying_pneumonia_code,c(1L,1L,1L,0L,1L,0L,0L,0L,0L)))
pr<-data.table(hospital_block_id='A',drug=c('norepinephrine','norepinephrine','vasopressin'),seconds=c(0,3600,0),active=c(1L,0L,1L),dose=c(8,0,1.8),unit=c('mcgmin','mcgmin','unitshr'))
g<-data.table(hospital_block_id='A',seconds=c(1800,7200,90001),weight_kg=80)
v<-pressor_at(pr,g)
stopifnot(all.equal(v$ne_equivalent,c(.175,.075,0)),identical(v$vaso_any,c(1L,1L,0L)))
# Do not reinterpret unknown active dose units as zero exposure or zero severity.
pr[drug=='vasopressin',unit:='unknown'];v<-pressor_at(pr,g)
stopifnot(v$vaso_any[1]==1L,is.na(v$ne_equivalent[1]),v$ne_missing[1]==1L)
# Suppress a shock-associated course through pressor cessation, but permit a new course or another drug.
protocol_pressors<-function(...)data.table(hospital_block_id='A',drug='norepinephrine',seconds=c(0,7200),active=c(1L,0L),dose=c(1,0),unit='mcgkgmin')
w<-tempfile();dir.create(w);arrow::write_parquet(data.table(hospitalization_id='h',hospital_block_id='A'),file.path(w,'adult_pneumonia_hospitalization_crosswalk.parquet'))
a<-data.table(hospital_block_id='A',admin_dttm=as.POSIXct(c(3600,10800,14400,108000),origin='1970-01-01',tz='UTC'),med_category_clean=c('hydrocortisone','hydrocortisone','dexamethasone','hydrocortisone'),mar_action_clean='given',med_route_clean='iv',qualifies_as_treatment=1L,qualification_reason='qualifying')
y<-classify_hydrocortisone_courses(a,NULL,'unused',w)
stopifnot(identical(y$qualifies_as_treatment,c(0L,0L,1L,1L)))
cat('PASS: anchors/modifiers, pressor timing/units, unknown rates, and hydrocortisone courses.\n')
source(file.path(root,'protocol_helpers.R'))
id<-LETTERS[1:12];t0<-as.POSIXct('2024-01-03',tz='UTC')
e<-data.table(hospital_block_id=id,respiratory_failure_start=t0)
xw<-data.table(hospital_block_id=id,hospitalization_id=id)
h<-data.table(hospitalization_id=id,patient_id=id,admission_dttm=t0-6*3600,discharge_dttm=t0+86400,hospital_block_id=id)
h[hospitalization_id=='K',admission_dttm:=t0-50*3600]
dx<-data.table(hospitalization_id=id,diagnosis_code=c('J18.9','A41.9','J96.01','J96.9','U07.1','J18.9','J18.9','J18.9','J18.9','J18.9','J18.9','R09.02'),diagnosis_code_format='ICD10CM',diagnosis_primary=1L,poa_present=1L)
dx[hospitalization_id=='J',diagnosis_primary:=NA_integer_]
dx<-rbind(dx,data.table(hospitalization_id=c('B','C','D','F','I','L'),diagnosis_code=c('J18.9','J18.9','J18.9','U07.1','Z79.52','J18.9'),diagnosis_code_format='ICD10CM',diagnosis_primary=0L,poa_present=1L))
protocol_read<-function(data_dir,table,ids,columns=NULL) {
 switch(table,
 clif_medication_admin_continuous=data.table(hospitalization_id='H',admin_dttm=t0-3600,med_category='phenylephrine',med_dose=1,med_dose_unit='mcg/kg/min',mar_action_category='going'),
 clif_medication_admin_intermittent=data.table(hospitalization_id='G',admin_dttm=t0-3600,med_category='prednisone',med_route_category='im',mar_action_category='given'),
 clif_adt=data.table(hospitalization_id=h$hospitalization_id,in_dttm=h$admission_dttm))
}
Sys.setenv(INCLUDE_J969=0,FULL_LOOKBACK_ONLY=0)
o<-apply_protocol_eligibility(e,xw,h,dx,'unused',data.table(hospital_block_id=id,weight_kg=80),w)
stopifnot(setequal(o[protocol_eligible==TRUE,hospital_block_id],c('A','B','C','K')))
stopifnot(o[hospital_block_id=='K',steroid_history]=='observed_free_48h',o[hospital_block_id=='A',steroid_history]=='no_record_partial_window')
Sys.setenv(INCLUDE_J969=1);o<-apply_protocol_eligibility(e,xw,h,dx,'unused',data.table(hospital_block_id=id,weight_kg=80),w)
stopifnot('D'%in%o[protocol_eligible==TRUE,hospital_block_id])
Sys.setenv(FULL_LOOKBACK_ONLY=1);o<-apply_protocol_eligibility(e,xw,h,dx,'unused',data.table(hospital_block_id=id,weight_kg=80),w)
stopifnot(identical(o[protocol_eligible==TRUE,hospital_block_id],'K'))
cat('PASS: same-encounter diagnosis, COVID, any pressor, prior/chronic steroids, and eligibility sensitivities.\n')
Sys.setenv(INCLUDE_J969=0,FULL_LOOKBACK_ONLY=0)
# A block may qualify initially on another encounter, while its time-zero encounter has no diagnoses.
e<-rbind(e,data.table(hospital_block_id='M',respiratory_failure_start=t0))
xw<-rbind(xw,data.table(hospital_block_id='M',hospitalization_id='M'))
h<-rbind(h,data.table(hospitalization_id='M',patient_id='M',admission_dttm=t0-3600,discharge_dttm=t0+86400,hospital_block_id='M'))
# Missing unrelated codes must not make COVID/chronic-steroid absence indeterminate.
dx<-rbind(dx,data.table(hospitalization_id='K',diagnosis_code=NA_character_,diagnosis_code_format='ICD10CM',diagnosis_primary=0L,poa_present=NA_integer_))
o<-apply_protocol_eligibility(e,xw,h,dx,'unused',data.table(hospital_block_id=c(id,'M'),weight_kg=80),w)
stopifnot(!anyNA(o$protocol_eligible),!o[hospital_block_id=='M',protocol_eligible],o[hospital_block_id=='K',protocol_eligible])
cat('PASS: no time-zero encounter diagnoses and missing unrelated diagnosis codes.\n')
