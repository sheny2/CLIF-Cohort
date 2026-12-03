protocol_read <- function(data_dir, table, ids, columns=NULL) {
 ds <- arrow::open_dataset(file.path(data_dir,paste0(table,".parquet")))
 z <- dplyr::filter(ds, .data$hospitalization_id %in% ids)
 if(!is.null(columns)) z <- dplyr::select(z,dplyr::all_of(intersect(columns,names(ds))))
 data.table::as.data.table(dplyr::collect(z))
}
protocol_pressors <- function(data_dir,xw) {
 z <- protocol_read(data_dir,"clif_medication_admin_continuous",unique(xw$hospitalization_id),
 c("hospitalization_id","admin_dttm","med_category","med_dose","med_dose_unit","mar_action_category"))
 z[,hospitalization_id:=as.character(hospitalization_id)]
 z <- merge(z,unique(xw[,.(hospitalization_id,hospital_block_id)]),by="hospitalization_id",allow.cartesian=TRUE)
 z[,drug:=gsub("[^a-z0-9]","",tolower(med_category))]
 z[drug %in% c("angiotensin","angiotensinii","angiotensin2"),drug:="angiotensin"]
 z <- z[drug %in% c("norepinephrine","epinephrine","phenylephrine","dopamine","metaraminol","vasopressin","angiotensin")]
 z[,`:=`(seconds=as.numeric(as.POSIXct(admin_dttm,tz="UTC")),dose=as.numeric(med_dose),
 unit=gsub("[^a-z]","",tolower(gsub("μ","u",med_dose_unit,fixed=TRUE))),
 action=tolower(as.character(mar_action_category)))]
 z[,active:=as.integer(is.finite(dose)&dose>0 & !(!is.na(action)&grepl("stop|hold|held|pause|discontinu|cancel|not_given",action)))]
 # In contradictory simultaneous records, stop/zero takes precedence.
 data.table::setorder(z,hospital_block_id,drug,seconds,-active)
 z
}
pressor_at <- function(pr,g) {
 out <- data.table::copy(g);out[,`:=`(vaso_any=0L,ne_equivalent=0,ne_missing=0L)]
 for(d in unique(pr$drug)) {
  z<-pr[drug==d];data.table::setkey(z,hospital_block_id,seconds)
  j<-z[g,on=.(hospital_block_id,seconds<=seconds),mult="last",
   .(active=x.active,dose=x.dose,unit=x.unit,age=(i.seconds-x.seconds)/3600)]
  on<-!is.na(j$active)&j$active==1L & is.finite(j$age)&j$age<=24
  rate<-rep(NA_real_,nrow(g));u<-j$unit;v<-j$dose;w<-g$weight_kg
  if(d=="vasopressin") {
   rate[u %in% c("unitsmin","unitmin","umin")]<-v[u %in% c("unitsmin","unitmin","umin")]
   k<-u %in% c("unitshr","unitshr","unitsh","unitshour","uhr","uh","unithr");rate[k]<-v[k]/60
  } else {
   k<-u %in% c("mcgkgmin","ugkgmin","microgramkgmin");rate[k]<-v[k]
   k<-u %in% c("mcgmin","ugmin","microgrammin");rate[k]<-v[k]/w[k]
   k<-u %in% c("mcgkghr","ugkghr");rate[k]<-v[k]/60
   k<-u %in% c("mgmin");rate[k]<-v[k]*1000/w[k]
   k<-u %in% c("mghr","mghour");rate[k]<-v[k]*1000/60/w[k]
   k<-u %in% c("mcghr","ughr");rate[k]<-v[k]/60/w[k]
   k<-u %in% c("ngkgmin");rate[k]<-v[k]/1000
  }
  factor<-switch(d,phenylephrine=.1,dopamine=.01,metaraminol=1/8,vasopressin=2.5,angiotensin=10,1)
  out[,vaso_any:=pmax(vaso_any,as.integer(on))]
  out[on & !is.finite(rate),ne_missing:=1L]
  out[,ne_equivalent:=ne_equivalent+ifelse(on & is.finite(rate),rate*factor,0)]
 }
 out[ne_missing==1L,ne_equivalent:=NA_real_]
 out
}
apply_protocol_eligibility <- function(episodes,xw,hosp,dx,data_dir,weights,output_dir) {
 e<-merge(episodes[,.(hospital_block_id,respiratory_failure_start)],xw[,.(hospital_block_id,hospitalization_id)],by="hospital_block_id",allow.cartesian=TRUE)
 h<-hosp[,.(hospitalization_id=as.character(hospitalization_id),adm=as.POSIXct(admission_dttm,tz="UTC"),disc=as.POSIXct(discharge_dttm,tz="UTC"),patient_id)]
 e<-merge(e,h,by="hospitalization_id");e<-e[adm<=respiratory_failure_start & disc>=respiratory_failure_start]
 data.table::setorder(e,hospital_block_id,-adm,hospitalization_id);e<-e[!duplicated(hospital_block_id)]
 d<-data.table::copy(dx);d[,hospitalization_id:=as.character(hospitalization_id)]
 d[,`:=`(code=normalize_icd_code(diagnosis_code),primary=normalize_diagnosis_primary(diagnosis_primary),poa=normalize_poa_present(poa_present))]
 d[,anchor:=classify_pneumonia_icd(diagnosis_code,diagnosis_code_format)$is_qualifying_pneumonia_code==1L]
 inc_unspec<-Sys.getenv("INCLUDE_J969","0")=="1"
 d[,allowed_principal:=grepl("^A4[01]|^J96[02]|^J80$",code) | (inc_unspec & grepl("^J969",code))]
 f<-d[,.(has_principal=any(primary==1L,na.rm=TRUE),
 diagnosis_ok=any(primary==1L & anchor & poa==1L,na.rm=TRUE) | (any(primary==1L & allowed_principal,na.rm=TRUE) & any(primary==0L & anchor & poa==1L,na.rm=TRUE)),
 covid=any(code %in% c("U071","J1282")),b9729=any(code=="B9729",na.rm=TRUE),chronic_steroid=any(code=="Z7952",na.rm=TRUE)),by=hospitalization_id]
 e<-merge(e,f,by="hospitalization_id",all.x=TRUE)
 e[,diagnosis_records_missing:=!hospitalization_id %in% f$hospitalization_id]
 for(flag in c("has_principal","diagnosis_ok","covid","b9729","chronic_steroid")) {
  data.table::set(e,which(e$diagnosis_records_missing),flag,FALSE)
 }
 e[format(respiratory_failure_start,"%Y")=="2020" & b9729==TRUE,covid:=TRUE]
 # Include prior encounters for the same patients when inspecting the 48-hour exposure window.
 hx<-merge(h[,.(hospitalization_id,patient_id)],e[,.(patient_id,hospital_block_id,respiratory_failure_start)],by="patient_id",allow.cartesian=TRUE)
 meds<-protocol_read(data_dir,"clif_medication_admin_intermittent",unique(hx$hospitalization_id),c("hospitalization_id","admin_dttm","med_category","med_route_category","mar_action_category"))
 meds[,hospitalization_id:=as.character(hospitalization_id)]
 meds<-meds[tolower(mar_action_category)=="given" & tolower(med_route_category) %in% c("iv","enteral","im") & tolower(med_category) %in% c("dexamethasone","methylprednisolone","prednisone","prednisolone","hydrocortisone")]
 meds<-merge(meds,hx,by="hospitalization_id",allow.cartesian=TRUE)
 meds[,hours:=as.numeric(difftime(as.POSIXct(admin_dttm,tz="UTC"),respiratory_failure_start,units="hours"))]
 e[,prior_steroid:=hospital_block_id %in% meds[hours>= -48 & hours<0,hospital_block_id]]
 adt<-protocol_read(data_dir,"clif_adt",unique(xw$hospitalization_id),c("hospitalization_id","in_dttm"));adt[,hospitalization_id:=as.character(hospitalization_id)]
 adt<-merge(adt,xw[,.(hospitalization_id,hospital_block_id)],by="hospitalization_id")
 first<-adt[,.(first_adt=if(all(is.na(in_dttm))) NA_real_ else min(as.numeric(as.POSIXct(in_dttm,tz="UTC")),na.rm=TRUE)),by=hospital_block_id]
 adm<-merge(xw[,.(hospitalization_id,hospital_block_id)],h[,.(hospitalization_id,adm)],by="hospitalization_id")[,.(block_adm=min(as.numeric(adm))),by=hospital_block_id]
 e<-merge(merge(e,first,by="hospital_block_id",all.x=TRUE),adm,by="hospital_block_id",all.x=TRUE)
 e[,steroid_lookback_observed_h:=pmax(0,pmin(48,(as.numeric(respiratory_failure_start)-pmin(block_adm,first_adt,na.rm=TRUE))/3600))]
 e[,steroid_history:=data.table::fcase(prior_steroid,"exposed",steroid_lookback_observed_h>=48,"observed_free_48h",default="no_record_partial_window")]
 pr<-protocol_pressors(data_dir,xw)
 g<-merge(e[,.(hospital_block_id,seconds=as.numeric(respiratory_failure_start))],weights[,.(hospital_block_id,weight_kg)],by="hospital_block_id",all.x=TRUE)
 v<-pressor_at(pr,g);e<-merge(e,v[,.(hospital_block_id,vaso_any,ne_missing)],by="hospital_block_id",all.x=TRUE)
 e[,`:=`(protocol_diagnosis=has_principal & diagnosis_ok,protocol_noncovid=!covid,protocol_no_pressor=vaso_any==0L,
 protocol_steroid_free=!prior_steroid & !chronic_steroid)]
 e[,protocol_eligible:=protocol_diagnosis & protocol_noncovid & protocol_no_pressor & protocol_steroid_free &
  (Sys.getenv("FULL_LOOKBACK_ONLY","0")!="1" | steroid_lookback_observed_h>=48)]
 if(anyNA(e$protocol_eligible)) {
  arrow::write_parquet(e[is.na(protocol_eligible)],file.path(output_dir,"protocol_indeterminate_audit.parquet"))
  flags<-c("protocol_diagnosis","protocol_noncovid","protocol_no_pressor","protocol_steroid_free","steroid_lookback_observed_h")
  details<-paste(flags,vapply(flags,function(v)sum(is.na(e[[v]])),integer(1)),sep="=",collapse=", ")
  stop("Indeterminate protocol eligibility: missing counts ",details,"; see protocol_indeterminate_audit.parquet")
 }
 arrow::write_parquet(e,file.path(output_dir,"protocol_eligibility_audit.parquet"))
 aggregate <- Sys.getenv("SUMMARY_EDA_DIR",output_dir)
 dir.create(aggregate,recursive=TRUE,showWarnings=FALSE)
 data.table::fwrite(e[,.(blocks=.N),by=.(diagnosis_records_missing,has_principal,diagnosis_ok,covid,prior_steroid,chronic_steroid,vaso_any)],file.path(aggregate,"protocol_eligibility_counts.csv"))
 data.table::fwrite(merge(e[,.(hospitalization_id)],d[primary==1L,.(hospitalization_id,code)],by="hospitalization_id",allow.cartesian=TRUE)[,.(encounters=data.table::uniqueN(hospitalization_id)),by=code],file.path(aggregate,"protocol_principal_codes.csv"))
 data.table::fwrite(e[,.(blocks=.N,median_observed_h=median(steroid_lookback_observed_h),min_observed_h=min(steroid_lookback_observed_h),max_observed_h=max(steroid_lookback_observed_h)),by=steroid_history],file.path(aggregate,"steroid_lookback_summary.csv"))
 e[,.(hospital_block_id,protocol_eligible,protocol_diagnosis,protocol_noncovid,protocol_no_pressor,protocol_steroid_free,has_principal,steroid_lookback_observed_h,steroid_history)]
}
protocol_attrition<-function(e,h,xw) {
 keep<-rep(TRUE,nrow(e));out<-list()
 for(v in c("has_principal","protocol_diagnosis","protocol_noncovid","protocol_no_pressor","protocol_steroid_free","protocol_eligible")) {
  keep<-keep & e[[v]];ids<-e$hospital_block_id[keep]
  out[[v]]<-data.table::data.table(step=paste("Protocol:",v),n_hospital_blocks=length(ids),n_patients=data.table::uniqueN(h[hospital_block_id %in% ids,patient_id]),n_source_hospitalizations=data.table::uniqueN(xw[hospital_block_id %in% ids,hospitalization_id]))
 }
 data.table::rbindlist(out)
}
classify_hydrocortisone_courses<-function(a,cohort,data_dir,cohort_dir) {
 xw<-data.table::as.data.table(arrow::read_parquet(file.path(cohort_dir,"adult_pneumonia_hospitalization_crosswalk.parquet")))
 pr<-protocol_pressors(data_dir,xw)
 g<-a[,.(hospital_block_id,seconds=as.numeric(admin_dttm))];g[,weight_kg:=NA_real_]
 v<-pressor_at(pr,g);a[,vaso_at_dose:=v$vaso_any]
 data.table::setorder(a,hospital_block_id,admin_dttm)
 a[,hydro_course_suppressed:=FALSE]
 hydro<-a[med_category_clean=="hydrocortisone" & mar_action_clean=="given" & med_route_clean %in% c("iv","enteral","im"),.(row=.I,hospital_block_id,admin_dttm,vaso_at_dose)]
 # .I above indexes the original administration table.
 hydro[,course:=cumsum(c(TRUE,diff(as.numeric(admin_dttm))>86400)),by=hospital_block_id]
 hydro[,suppress:=cummax(vaso_at_dose)==1L,by=.(hospital_block_id,course)]
 a[hydro$row[hydro$suppress],`:=`(hydro_course_suppressed=TRUE,qualifies_as_treatment=0L,qualification_reason="hydrocortisone_course_started_on_pressors")]
 a
}
add_severity_covariates<-function(long,cohort,data_dir,cohort_dir,aggregate_dir,tau) {
 xw<-data.table::as.data.table(arrow::read_parquet(file.path(cohort_dir,"adult_pneumonia_hospitalization_crosswalk.parquet")))
 pr<-protocol_pressors(data_dir,xw)
 g<-long[,.(hospital_block_id,seconds=as.numeric(decision_dttm))]
 g<-merge(g,cohort[,.(hospital_block_id,weight_kg)],by="hospital_block_id",all.x=TRUE,sort=FALSE)
 g[,key:=.I]
 # Preserve row alignment explicitly after joining weight.
 g<-long[,.(hospital_block_id,seconds=as.numeric(decision_dttm))];g[,weight_kg:=cohort$weight_kg[match(hospital_block_id,cohort$hospital_block_id)]]
 v<-pressor_at(pr,g)
 long[,`:=`(vaso_any=v$vaso_any,ne_missing=v$ne_missing,ne_equivalent_log=log1p(v$ne_equivalent))]
 pool<-long[m<=tau & m<=S & m<=adherence_end_m & is.finite(ne_equivalent_log),ne_equivalent_log]
 long[!is.finite(ne_equivalent_log),ne_equivalent_log:=if(length(pool))median(pool) else 0]
 lab<-protocol_read(data_dir,"clif_labs",unique(xw$hospitalization_id),c("hospitalization_id","lab_collect_dttm","lab_category","lab_value_numeric"))
 lab[,hospitalization_id:=as.character(hospitalization_id)]
 lab<-lab[tolower(lab_category)=="lactate" & is.finite(lab_value_numeric) & lab_value_numeric>=0]
 lab<-merge(lab,xw[,.(hospitalization_id,hospital_block_id)],by="hospitalization_id")
 lab[,`:=`(seconds=as.numeric(as.POSIXct(lab_collect_dttm,tz="UTC")),observed=as.numeric(as.POSIXct(lab_collect_dttm,tz="UTC")))]
 data.table::setkey(lab,hospital_block_id,seconds)
 z<-lab[g,on=.(hospital_block_id,seconds<=seconds),mult="last",.(value=x.lab_value_numeric,age=(i.seconds-x.observed)/3600)]
 z[!is.finite(age)|age>12,value:=NA_real_]
 long[,`:=`(lactate_missing=as.integer(!is.finite(z$value)),lactate_log=log1p(z$value))]
 pool<-long[m<=tau & m<=S & m<=adherence_end_m & is.finite(lactate_log),lactate_log]
 long[!is.finite(lactate_log),lactate_log:=if(length(pool))median(pool) else 0]
 data.table::fwrite(long[m<=tau,.(rows=.N,missing_ne=sum(ne_missing),missing_lactate=sum(lactate_missing)),by=m],file.path(aggregate_dir,"severity_availability.csv"))
 long
}
