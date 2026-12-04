suppressPackageStartupMessages({library(arrow);library(data.table)})
f<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root<-dirname(dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE))))
w<-tempfile('drug_definitions_',tmpdir='/private/tmp');dir.create(w)
dir.create(file.path(w,'candidate'));dir.create(file.path(w,'cohort'))
t0<-as.POSIXct('2024-01-01',tz='UTC')
drugs<-c('dexamethasone','hydrocortisone','prednisone','methylprednisolone','prednisolone')
threshold<-c(6,50,40,32,40)
c<-data.table(patient_id=paste0('p',1:6),hospital_block_id=paste0('b',1:6),respiratory_failure_start=t0,admission_dttm=t0-3600,discharge_dttm=t0+86400*10)
# Patient 6 receives all five drugs: the analyses must be allowed to overlap.
a<-data.table(patient_id=c(c$patient_id[1:5],rep('p6',5)),hospital_block_id=c(c$hospital_block_id[1:5],rep('b6',5)),admin_dttm=t0+3600,
 med_group='steroid',med_category=rep(drugs,2),med_dose=rep(threshold,2),med_dose_unit='mg',med_route_category=rep(c('iv','iv','enteral','iv','enteral'),2),mar_action_category='given',hours_from_time_zero=1)
# Given prior exposure must not remove patients; non-target drugs must not count.
write_parquet(c,file.path(w,'cohort','adult_pneumonia_cohort.parquet'))
write_parquet(a,file.path(w,'candidate','candidate_steroid_administrations_in_final_cohort.parquet'))
for(drug in drugs) {
 Sys.setenv(TARGET_STEROID=drug)
 out<-file.path(w,drug)
 log<-file.path(w,paste0(drug,'.log'))
 status<-system2('Rscript',c(shQuote(file.path(root,'04_define_steroid_treatment.R')),shQuote(file.path(w,'candidate')),shQuote(file.path(w,'cohort')),shQuote(out),'24'),stdout=log,stderr=log)
 if(status!=0){cat(readLines(log),sep='\n');stop('04 failed')}
 q<-as.data.table(read_parquet(file.path(out,'qualifying_steroid_administrations.parquet')))
 ass<-as.data.table(read_parquet(file.path(out,'steroid_treatment_assignment.parquet')))
 def<-fread(file.path(out,'steroid_treatment_definition.csv'))
 stopifnot(nrow(q)==2,all(q$med_category_clean==drug),nrow(ass)==6,sum(ass$treated_within_grace)==2,ass[patient_id=='p6',treated_within_grace]==1,def[parameter=='target_drug',value]==drug)
}
cat('PASS: all five dose/route rules, drug isolation, overlapping patients, common cohort, target metadata\n')
