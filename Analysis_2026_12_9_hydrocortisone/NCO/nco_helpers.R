# POA pneumonia in any diagnosis position; respiratory failure and etiology-only
# codes (e.g. U07.1 alone) do not establish this pneumonia-specific NCO.
classify_prior_pneumonia <- function(diagnosis) {
  d <- data.table::copy(data.table::as.data.table(diagnosis))
  required <- c("hospitalization_id","diagnosis_code","diagnosis_code_format","poa_present")
  if(!all(required %in% names(d))) stop("Historical diagnosis source lacks required columns")
  d[, hospitalization_id := as.character(hospitalization_id)]
  d[, `:=`(code=normalize_icd_code(diagnosis_code),format=normalize_icd_format(diagnosis_code_format),
           poa=tolower(trimws(as.character(poa_present))))]
  d[, pneumonia_code := (format %in% "ICD10CM" & grepl("^J(12|13|14|15|16|17|18)",code)) |
                        (format %in% "ICD9CM" & grepl("^48[0-6]",code))]
  d[, pneumonia_poa := as.logical(NA)]
  d[!is.na(format) & !is.na(code) & nzchar(code) & !pneumonia_code,pneumonia_poa:=FALSE]
  d[pneumonia_code & poa %in% c("1","true","t","yes","y"),pneumonia_poa:=TRUE]
  d[pneumonia_code & poa %in% c("0","false","f","no","n"),pneumonia_poa:=FALSE]
  d
}

# Candidate-specific classification, before episode aggregation.
nco_registry <- function() data.table::data.table(
 endpoint=c("pneumonia","traumatic_fracture","accidental_injury","vaccination","preventive_visit","screening_colonoscopy"),
 label=c("Pneumonia hospitalization","Traumatic fracture care","Documented accidental injury","Vaccine administration","Preventive physical/wellness visit","Screening colonoscopy"),
 source=c(rep("hospital_diagnosis",3),rep("recorded_events",3)),
 definition=c("POA ICD-10 J12-J18 or ICD-9 480-486",
 "POA traumatic fracture codes; excludes pathological/stress fractures and ICD-10 sequelae",
 "POA injury plus an accidental external-cause code in the same encounter; missing intent is unknown",
 "Dated administered/completed vaccine record; orders/refusals excluded",
 "Dated completed preventive physical or wellness service; not a diagnostic office visit",
 "Dated completed colonoscopy with explicit screening intent or HCPCS G0105/G0121"))

classify_historical_diagnoses <- function(diagnosis,endpoint) {
 if(endpoint=="pneumonia") {
   d <- classify_prior_pneumonia(diagnosis)
   data.table::setnames(d,"pneumonia_poa","nco_flag");return(d)
 }
 if(!endpoint %in% c("traumatic_fracture","accidental_injury")) stop("Unknown diagnosis NCO")
 d <- classify_prior_pneumonia(diagnosis)
 icd10 <- d$format %in% "ICD10CM";icd9 <- d$format %in% "ICD9CM"
 # Site-specific traumatic fractures and physeal fractures, excluding sequelae.
 fracture <- (icd10 & grepl("^(S(02|12|22|32|42|52|62|72|82|92)|S(49|59|79)[01]|S89[0-3]|T(02|08|10|12|142))",d$code) &
   !grepl("S$",d$code)) | (icd9 & grepl("^8([01][0-9]|2[0-9])",d$code))
 injury <- (icd10 & grepl("^(S|T([0-6][0-9]|7[0-9]))",d$code) & !grepl("S$",d$code)) |
   (icd9 & grepl("^(8[0-9][0-9]|9([0-4][0-9]|5[0-9]))",d$code))
 accident <- (icd10 & grepl("^(V[0-9][0-9]|W[0-9][0-9]|X[0-5][0-9])",d$code) & !grepl("S$",d$code)) |
   (icd9 & grepl("^E(8[0-9][0-9]|9[0-2][0-9])",d$code))
 intentional_or_unknown <- (icd10 & grepl("^(X([6-7][0-9]|8[0-4])|Y([0-2][0-9]|3[0-6]))",d$code)) |
   (icd9 & grepl("^E9[5-8][0-9]",d$code))
 eligible <- if(endpoint=="traumatic_fracture") fracture else injury
 d[,nco_flag:=as.logical(NA)]
 d[!is.na(format)&!is.na(code)&nzchar(code)&!eligible,nco_flag:=FALSE]
 d[eligible & poa %in% c("0","false","f","no","n"),nco_flag:=FALSE]
 d[eligible & poa %in% c("1","true","t","yes","y"),nco_flag:=TRUE]
 if(endpoint=="accidental_injury") {
   d[,injury_candidate:=eligible]
   d[,accident_documented:=accident];d[,other_intent_documented:=intentional_or_unknown]
   intents <- d[,.(has_accident=any(accident_documented),has_other=any(other_intent_documented)),by=hospitalization_id]
   d <- merge(d,intents,by="hospitalization_id",all.x=TRUE,sort=FALSE)
   d[nco_flag %in% TRUE & !has_accident,nco_flag:=NA]
   d[injury_candidate & has_other,nco_flag:=NA] # ambiguous/mixed intent is not assumed accidental
 }
 d
}

build_prior_diagnosis_nco <- function(cohort,crosswalk,hospitalization,diagnosis,
                                      coverage_start,coverage_end,endpoint="pneumonia") {
  c <- data.table::copy(data.table::as.data.table(cohort))
  h <- data.table::copy(data.table::as.data.table(hospitalization))
  cw <- data.table::as.data.table(crosswalk)
  d <- classify_historical_diagnoses(diagnosis,endpoint)
  stopifnot(!anyDuplicated(c$patient_id),!anyDuplicated(c$hospital_block_id))
  for(v in c("patient_id","hospitalization_id")) h[,(v):=as.character(get(v))]
  for(v in c("admission_dttm","discharge_dttm")) h[,(v):=as.POSIXct(get(v),tz="UTC")]
  conflicts <- h[,.(versions=data.table::uniqueN(paste(patient_id,admission_dttm,discharge_dttm))),by=hospitalization_id][versions>1L]
  if(nrow(conflicts)) stop("Conflicting historical hospitalization IDs")
  h <- unique(h,by="hospitalization_id")
  if(!all(as.character(cw$hospitalization_id) %in% h$hospitalization_id))
    stop("Historical hospitalization source lacks selected index encounters")
  c[, `:=`(window_end=as.POSIXct(admission_dttm,tz="UTC"),
            window_start=as.POSIXct(admission_dttm,tz="UTC")-365*86400)]
  c[, full_source_window := window_start>=coverage_start & window_end<=coverage_end]
  bad_h <- h[is.na(admission_dttm)|is.na(discharge_dttm)|admission_dttm>=discharge_dttm]
  valid <- h[!is.na(admission_dttm)&!is.na(discharge_dttm)&admission_dttm<discharge_dttm]
  blocks <- assign_patient_blocks_base(valid,6)
  data.table::setnames(blocks,"hospital_block_id","history_block_id")
  index_blocks <- unique(blocks[hospitalization_id %in% cw$hospitalization_id,history_block_id])
  episodes <- blocks[,.(episode_start=min(admission_dttm),episode_end=max(discharge_dttm)),by=.(patient_id,history_block_id)]
  episodes <- merge(episodes,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
  history <- episodes[!history_block_id %in% index_blocks & episode_start>=window_start & episode_end<window_end]
  flags <- d[,.(nco_event=if(any(nco_flag %in% TRUE)) TRUE else
    if(anyNA(nco_flag)) NA else FALSE),by=hospitalization_id]
  entries <- merge(blocks[,.(hospitalization_id,history_block_id)],flags,by="hospitalization_id",all.x=TRUE)
  episode_flags <- entries[,.(nco_event=if(any(nco_event %in% TRUE)) TRUE else
    if(anyNA(nco_event)) NA else FALSE),by=history_block_id]
  history <- merge(history,episode_flags,by="history_block_id",all.x=TRUE)
  hits <- history[nco_event %in% TRUE]
  counts <- if(nrow(hits)) hits[,.(prior_nco_blocks=.N,last_nco_admission=max(episode_start)),by=hospital_block_id] else
    data.table::data.table(hospital_block_id=character(),prior_nco_blocks=integer(),
      last_nco_admission=as.POSIXct(character(),tz="UTC"))
  c <- merge(c,counts,by="hospital_block_id",all.x=TRUE,sort=FALSE)
  c[is.na(prior_nco_blocks),prior_nco_blocks:=0L]
  uncertain <- unique(history[is.na(nco_event),hospital_block_id])
  if(nrow(bad_h)) {
    uncertain_h <- merge(bad_h,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
    uncertain <- union(uncertain,uncertain_h[is.na(admission_dttm) |
      (admission_dttm>=window_start & admission_dttm<window_end),hospital_block_id])
  }
  c[, history_uncertain := hospital_block_id %in% uncertain]
  c[, prior_nco := as.integer(prior_nco_blocks>0L)]
  c[prior_nco==0L & history_uncertain,prior_nco:=NA_integer_]
  c[, nco_eligible := full_source_window & !is.na(prior_nco)]
  c[, days_since_last_nco := as.numeric(difftime(window_end,last_nco_admission,units="days"))]
  list(cohort=c,nco_admissions=hits,history=history,
    mapping=d[,.(rows=.N),by=.(format,code,poa,nco_flag)],
    audit=data.table::data.table(measure=c("historical_hospitalization_rows","historical_diagnosis_rows",
       "invalid_hospitalization_dates","index_connected_blocks_excluded","eligible_prior_blocks","prior_blocks_missing_or_ambiguous_diagnoses"),
       value=c(nrow(h),nrow(d),nrow(bad_h),length(index_blocks),nrow(history),sum(is.na(history$nco_event)))))
}
# Backwards-compatible helper for the focused pneumonia fixture.
build_prior_pneumonia_nco <- function(...) {
 z <- build_prior_diagnosis_nco(...,endpoint="pneumonia")
 data.table::setnames(z$cohort,c("prior_nco","prior_nco_blocks","last_nco_admission","days_since_last_nco"),
   c("prior_pneumonia","prior_pneumonia_blocks","last_pneumonia_admission","days_since_last_pneumonia"))
 z$pneumonia_admissions <- z$nco_admissions
 data.table::setnames(z$history,"nco_event","pneumonia")
 z
}

# Preserve UTC clock time in normalized CSV/ISO timestamps rather than allowing
# a permissive date-only parser to discard the time after a literal T.
nco_utc_time <- function(x) {
 if(inherits(x,"POSIXt"))return(as.POSIXct(x,tz="UTC"))
 if(inherits(x,"Date"))return(as.POSIXct(x,tz="UTC"))
 if(is.logical(x)&&all(is.na(x)))return(as.POSIXct(rep(NA_real_,length(x)),origin="1970-01-01",tz="UTC"))
 z <- trimws(as.character(x));z[z==""] <- NA_character_
 z <- sub("Z$","",gsub("T"," ",z,fixed=TRUE))
 date <- !is.na(z)&grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$",z)
 z[date] <- paste(z[date],"00:00:00")
 valid <- is.na(z)|grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}([.][0-9]+)?$",z)
 if(any(!valid))stop("Normalized NCO timestamps must be UTC YYYY-MM-DD HH:MM:SS or ISO with Z")
 out <- as.POSIXct(z,format="%Y-%m-%d %H:%M:%OS",tz="UTC")
 if(any(!is.na(z)&is.na(out)))stop("Invalid normalized NCO timestamp")
 out
}

# Normalized outpatient/registry events are explicit observed clinical events.
# No absent row is interpreted as a negative without patient/domain coverage.
build_prior_recorded_nco <- function(cohort,crosswalk,events,coverage,endpoint) {
 c <- data.table::copy(data.table::as.data.table(cohort))
 e <- data.table::copy(data.table::as.data.table(events))
 cov <- data.table::copy(data.table::as.data.table(coverage))
 if(!all(c("patient_id","event_id","event_type","event_dttm","status") %in% names(e)))
   stop("NCO events require patient_id,event_id,event_type,event_dttm,status")
 for(v in c("patient_id","event_id","event_type","status")) e[,(v):=as.character(get(v))]
 e[,event_type:=tolower(trimws(event_type))];e[,status:=tolower(trimws(status))]
 e[,event_dttm:=nco_utc_time(event_dttm)]
 for(v in c("recorded_dttm")) {
   if(!v %in% names(e))e[,(v):=as.POSIXct(NA,tz="UTC")]
   e[,(v):=nco_utc_time(get(v))]
 }
 for(v in c("hospitalization_id","code","code_system")) if(!v %in% names(e))e[,(v):=NA_character_]
 if(!"screening_intent" %in% names(e))e[,screening_intent:=NA]
 e <- e[event_type==endpoint & patient_id %in% c$patient_id]
 if(any(is.na(e$event_id)|!nzchar(e$event_id)))stop("Missing event ID in selected NCO source")
 # Conflicting duplicated clinical events must be resolved upstream.
 if(any(e[,.(versions=data.table::uniqueN(.SD)),by=.(patient_id,event_id)]$versions>1L))stop("Conflicting duplicate NCO events")
 e <- unique(e,by=c("patient_id","event_id"))
 c[,`:=`(window_end=as.POSIXct(admission_dttm,tz="UTC"),window_start=as.POSIXct(admission_dttm,tz="UTC")-365*86400)]
 e <- merge(e,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",all=FALSE)
 e[,in_window:=!is.na(event_dttm)&event_dttm>=window_start & event_dttm<window_end &
    (is.na(recorded_dttm)|recorded_dttm<window_end) & !hospitalization_id %in% crosswalk$hospitalization_id]
 e[,qualifying:=status %in% c("given","administered","completed","performed")]
 if(endpoint=="screening_colonoscopy")e[,qualifying:=qualifying &
   (tolower(as.character(screening_intent)) %in% c("true","t","1","yes","y") |
    (toupper(code_system) %in% c("HCPCS","CPT/HCPCS") & toupper(code) %in% c("G0105","G0121")))]
 # A screening referral/diagnosis is never a performed procedure.
 e[status %in% c("ordered","scheduled","cancelled","canceled","refused","not_given","not_done"),qualifying:=FALSE]
 hits <- e[in_window & qualifying]
 counts <- if(nrow(hits)) hits[,.(prior_nco_blocks=.N,last_nco_admission=max(event_dttm)),by=hospital_block_id] else
   data.table::data.table(hospital_block_id=character(),prior_nco_blocks=integer(),last_nco_admission=as.POSIXct(character(),tz="UTC"))
 c <- merge(c,counts,by="hospital_block_id",all.x=TRUE,sort=FALSE)
 c[is.na(prior_nco_blocks),prior_nco_blocks:=0L]
 c[,full_source_window:=FALSE]
 if(nrow(cov)) {
   required <- c("patient_id","event_type","coverage_start","coverage_end","complete_capture")
   if(!all(required %in% names(cov)))stop("NCO coverage requires patient_id,event_type,coverage_start,coverage_end,complete_capture")
   cov[,`:=`(patient_id=as.character(patient_id),event_type=tolower(as.character(event_type)),
     coverage_start=nco_utc_time(coverage_start),coverage_end=nco_utc_time(coverage_end))]
   cov <- cov[event_type==endpoint & tolower(as.character(complete_capture)) %in% c("true","1","yes","y")]
   # Each interval must explicitly cover a full window; do not bridge gaps.
   for(i in seq_len(nrow(cov)))c[(as.character(patient_id)==cov$patient_id[i] | cov$patient_id[i]=="*") &
     !is.na(cov$coverage_start[i]) & !is.na(cov$coverage_end[i]) & window_start>=cov$coverage_start[i] &
       window_end<=cov$coverage_end[i],full_source_window:=TRUE]
 }
 e[,could_be_prior:=(is.na(recorded_dttm)|recorded_dttm<window_end) &
    !hospitalization_id %in% crosswalk$hospitalization_id &
    (is.na(event_dttm)|(event_dttm>=window_start & event_dttm<window_end))]
 uncertain_status <- is.na(e$status)|!e$status %in% c("given","administered","completed","performed","ordered","scheduled","cancelled","canceled","refused","not_given","not_done")
 uncertain_date <- is.na(e$event_dttm) & e$status %in% c("given","administered","completed","performed")
 uncertain_screening <- if(endpoint=="screening_colonoscopy")
   e$status %in% c("completed","performed") & !e$qualifying &
   !tolower(as.character(e$screening_intent)) %in% c("false","f","0","no","n") else rep(FALSE,nrow(e))
 ambiguous <- e[could_be_prior & (uncertain_status|uncertain_date|uncertain_screening),hospital_block_id]
 c[,history_uncertain:=hospital_block_id %in% ambiguous]
 c[,prior_nco:=data.table::fifelse(prior_nco_blocks>0L,1L,data.table::fifelse(full_source_window & !history_uncertain,0L,NA_integer_))]
 c[,nco_eligible:=full_source_window & !is.na(prior_nco)]
 c[,days_since_last_nco:=as.numeric(difftime(window_end,last_nco_admission,units="days"))]
 list(cohort=c,nco_admissions=hits,history=e,
   mapping=e[,.(rows=.N),by=.(event_type,status,code_system,code,qualifying)],
   audit=data.table::data.table(measure=c("source_events","selected_domain_events","qualifying_events","coverage_rows"),
     value=c(nrow(events),nrow(e),nrow(hits),nrow(cov))))
}


nco_contrast <- function(y,w1,w0,minimum=10L) {
  keep <- is.finite(y)
  w1 <- ifelse(keep & is.finite(w1) & w1>0,w1,0)
  w0 <- ifelse(keep & is.finite(w0) & w0>0,w0,0)
  y[!keep] <- 0
  cells <- c(sum(w1>0 & y==1),sum(w1>0 & y==0),sum(w0>0 & y==1),sum(w0>0 & y==0))
  status <- if (any(cells<minimum)) "Sparse positive/negative NCO cells" else "ok"
  if (!sum(w1) || !sum(w0)) return(list(status="Empty NCO arm",influence=rep(NA_real_,length(y)),
    summary=data.table::data.table(status="Empty NCO arm",n_early=sum(w1>0),n_control=sum(w0>0),
      positive_early=cells[1],negative_early=cells[2],positive_control=cells[3],negative_control=cells[4],
      prevalence_early=NA_real_,prevalence_control=NA_real_,difference=NA_real_,se_difference=NA_real_,
      log_pr=NA_real_,se_log_pr=NA_real_,prevalence_ratio=NA_real_,pr_lower=NA_real_,pr_upper=NA_real_,
      ess_early=NA_real_,ess_control=NA_real_)))
  p1 <- sum(w1*y)/sum(w1); p0 <- sum(w0*y)/sum(w0)
  influence_rd <- w1*(y-p1)/sum(w1)-w0*(y-p0)/sum(w0)
  ok <- p1>0 && p0>0 && p1<1 && p0<1
  influence <- if(ok) w1*(y-p1)/sum(w1)/p1-w0*(y-p0)/sum(w0)/p0 else rep(NA_real_,length(y))
  log_pr <- if(ok) log(p1/p0) else NA_real_
  se <- if(ok) sqrt(sum(influence^2)) else NA_real_
  if(!ok) status <- "Zero or unit weighted NCO prevalence"
  list(status=status,influence=influence,
    summary=data.table::data.table(status=status,n_early=sum(w1>0),n_control=sum(w0>0),
      positive_early=cells[1],negative_early=cells[2],positive_control=cells[3],negative_control=cells[4],
      prevalence_early=p1,prevalence_control=p0,difference=p1-p0,se_difference=sqrt(sum(influence_rd^2)),
      log_pr=log_pr,se_log_pr=se,prevalence_ratio=exp(log_pr),
      pr_lower=exp(log_pr-qnorm(.975)*se),pr_upper=exp(log_pr+qnorm(.975)*se),
      ess_early=sum(w1)^2/sum(w1^2),ess_control=sum(w0)^2/sum(w0^2)))
}

# Same original-patient contributions as 06, retained for paired covariance.
primary_log_rr_influence <- function(component,fit,RW1,RW0) {
  u1 <- u0 <- numeric(component$n)
  for(m in seq_len(component$M)) {
    if(RW1[m]>0 && fit$lambda1[m]<1) u1 <- u1 + component$W1[,m]/RW1[m] *
      (component$D1[,m]-fit$lambda1[m]*component$R1[,m])/(1-fit$lambda1[m])
    if(RW0[m]>0 && fit$lambda0[m]<1) u0 <- u0 + component$W0[,m]/RW0[m] *
      (component$D0[,m]-fit$lambda0[m]*component$R0[,m])/(1-fit$lambda0[m])
  }
  if(fit$psi1<=0 || fit$psi0<=0) return(rep(NA_real_,component$n))
  tail(fit$S1,1)*u1/fit$psi1-tail(fit$S0,1)*u0/fit$psi0
}

paired_calibration <- function(primary,primary_if,nco,lambdas=c(0,.5,1,1.5,2)) {
  if(nco$status!="ok" || !is.finite(primary) || any(!is.finite(primary_if)))
    return(data.table::data.table(status=paste("Calibration unavailable:",nco$status)))
  data.table::rbindlist(lapply(lambdas,function(k) {
    estimate <- primary-k*nco$summary$log_pr
    se <- sqrt(sum((primary_if-k*nco$influence)^2))
    data.table::data.table(lambda=k,method=if(k==0)"Uncalibrated" else if(k==1)"NCO calibrated" else "Bias-transport sensitivity",
      log_rr=estimate,se_log_rr=se,risk_ratio=exp(estimate),
      lower=exp(estimate-qnorm(.975)*se),upper=exp(estimate+qnorm(.975)*se),
      primary_nco_covariance=sum(primary_if*nco$influence),
      status="Exploratory; assumes specified log-scale bias transport")
  }))
}
