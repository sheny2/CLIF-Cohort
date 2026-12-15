# Four hospital-history NCOs. All historical information must precede T0 by 48h.
nco_registry <- function() data.table::data.table(
 endpoint=c("hospitalization","ed_hospitalization","respiratory_support","traumatic_fracture"),
 label=c("Previous hospitalization","Previous ED-origin hospitalization","Previous respiratory support","Previous traumatic fracture care"),
 source=c("hospitalization","hospitalization","respiratory_support","hospital_diagnosis"),
 definition=c("Any separate completed prior hospitalization block",
 "Completed prior block whose first component admission originated in the ED; any diagnosis",
 "Observed IMV, NIPPV/CPAP or HFNO in a separate completed prior block",
 "POA traumatic fracture care in a separate completed prior block; excludes pathological/stress fractures and ICD-10 sequelae"))

classify_traumatic_fracture <- function(diagnosis) {
 d <- data.table::copy(data.table::as.data.table(diagnosis))
 required <- c("hospitalization_id","diagnosis_code","diagnosis_code_format","poa_present")
 if(!all(required %in% names(d)))stop("Historical diagnosis source lacks required columns")
 d[,hospitalization_id:=as.character(hospitalization_id)]
 d[,`:=`(code=normalize_icd_code(diagnosis_code),format=normalize_icd_format(diagnosis_code_format),
          poa=tolower(trimws(as.character(poa_present))))]
 fracture <- (d$format %in% "ICD10CM" &
   grepl("^(S(02|12|22|32|42|52|62|72|82|92)|S(49|59|79)[01]|S89[0-3]|T(02|08|10|12|142))",d$code) & !grepl("S$",d$code)) |
   (d$format %in% "ICD9CM" & grepl("^8([01][0-9]|2[0-9])",d$code))
 d[,nco_flag:=as.logical(NA)]
 d[!is.na(format)&!is.na(code)&nzchar(code)&!fracture,nco_flag:=FALSE]
 d[fracture & poa %in% c("0","false","f","no","n"),nco_flag:=FALSE]
 d[fracture & poa %in% c("1","true","t","yes","y"),nco_flag:=TRUE]
 d
}

nco_time_zero <- function(c) {
 column <- if("index_dttm" %in% names(c))"index_dttm" else if("respiratory_failure_start" %in% names(c))"respiratory_failure_start" else
   stop("NCO requires respiratory-failure T0 (index_dttm/respiratory_failure_start); admission time is not a substitute")
 value <- nco_utc_time(c[[column]])
 if(anyNA(value))stop("Missing respiratory-failure T0 in NCO cohort")
 value
}

nco_any <- function(z) if(any(z %in% TRUE)) TRUE else if(anyNA(z)) NA else FALSE

build_historical_nco <- function(cohort,crosswalk,hospitalization,diagnosis=NULL,respiratory=NULL,
                                coverage_start,coverage_end,endpoint) {
 c <- data.table::copy(data.table::as.data.table(cohort))
 h <- data.table::copy(data.table::as.data.table(hospitalization))
 cw <- data.table::as.data.table(crosswalk)
 if(!endpoint %in% nco_registry()$endpoint)stop("Unknown current NCO endpoint")
 stopifnot(!anyDuplicated(c$patient_id),!anyDuplicated(c$hospital_block_id))
 for(v in c("patient_id","hospitalization_id"))h[,(v):=as.character(get(v))]
 for(v in c("admission_dttm","discharge_dttm"))h[,(v):=nco_utc_time(get(v))]
 required_versions <- c("patient_id","admission_dttm","discharge_dttm")
 if(endpoint=="ed_hospitalization") {
   if(!"admission_type_category" %in% names(h))stop("Historical hospitalization lacks admission_type_category")
   required_versions <- c(required_versions,"admission_type_category")
 }
 if(any(h[,.(versions=data.table::uniqueN(.SD)),by=hospitalization_id,.SDcols=required_versions]$versions>1L))
   stop("Conflicting historical hospitalization IDs/dates/origin")
 h <- unique(h,by="hospitalization_id")
 if(!all(as.character(cw$hospitalization_id) %in% h$hospitalization_id))stop("History source lacks selected index encounters")
 c[,nco_time_zero:=nco_time_zero(c)]
 c[,`:=`(window_start=nco_time_zero-365*86400,window_end=nco_time_zero-48*3600)]
 c[,full_source_window:=window_start>=coverage_start & window_end<=coverage_end]
 bad_h <- h[is.na(admission_dttm)|is.na(discharge_dttm)|admission_dttm>=discharge_dttm]
 valid <- h[!is.na(admission_dttm)&!is.na(discharge_dttm)&admission_dttm<discharge_dttm]
 blocks <- assign_patient_blocks_base(valid,6)
 data.table::setnames(blocks,"hospital_block_id","history_block_id")
 index_blocks <- unique(blocks[hospitalization_id %in% cw$hospitalization_id,history_block_id])
 episodes <- blocks[,.(episode_start=min(admission_dttm),episode_end=max(discharge_dttm)),by=.(patient_id,history_block_id)]
 episodes <- merge(episodes,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
 # Inclusive 48h boundary: the entire historical block must end by T0-48h.
 history <- episodes[!history_block_id %in% index_blocks & episode_start>=window_start & episode_end<=window_end]
 linked <- merge(blocks,history[,.(history_block_id,hospital_block_id,window_start,window_end)],by="history_block_id",allow.cartesian=TRUE)
 if(endpoint=="hospitalization") {
   history[,nco_event:=TRUE]
   mapping <- data.table::data.table(classification="completed prior block",rows=nrow(history))
   entries <- linked[,.(history_block_id,evidence_dttm=discharge_dttm,flag=TRUE)]
 } else if(endpoint=="ed_hospitalization") {
   first <- linked[component_order==1L]
   first[,origin:=tolower(trimws(gsub("[_-]+"," ",as.character(admission_type_category))))]
   first[,flag:=data.table::fifelse(!is.na(origin)&!origin %in% c("","unknown","unspecified","other","na","n/a"),
     origin %in% c("ed","emergency","emergency department"),NA)]
   mapping <- first[,.(rows=.N),by=.(origin,flag)]
   entries <- first[,.(history_block_id,evidence_dttm=discharge_dttm,flag)]
 } else if(endpoint=="traumatic_fracture") {
   d <- classify_traumatic_fracture(diagnosis)
   flags <- d[,.(flag=nco_any(nco_flag)),by=hospitalization_id]
   records <- merge(linked,flags,by="hospitalization_id",all.x=TRUE)
   entries <- records[,.(history_block_id,evidence_dttm=discharge_dttm,flag)]
   mapping <- d[,.(rows=.N),by=.(format,code,poa,nco_flag)]
 } else {
   r <- data.table::copy(data.table::as.data.table(respiratory))
   if(!all(c("hospitalization_id","recorded_dttm","device_category") %in% names(r)))stop("Historical respiratory source lacks required columns")
   r[,`:=`(hospitalization_id=as.character(hospitalization_id),recorded_dttm=nco_utc_time(recorded_dttm),
      device=gsub("[^a-z0-9]+","_",tolower(trimws(as.character(device_category)))))]
   # Use actual observations, never future/nearest/rolling imputations.
   records <- merge(linked,r,by="hospitalization_id",all.x=TRUE,allow.cartesian=TRUE)
   records[,valid_time:=!is.na(recorded_dttm)&recorded_dttm>=admission_dttm & recorded_dttm<=discharge_dttm &
      recorded_dttm>=window_start & recorded_dttm<=window_end]
   positive <- c("imv","nippv","cpap","high_flow_nc")
   negative <- c("room_air","nasal_cannula","face_mask","trach_collar")
   records[,flag:=as.logical(NA)]
   records[valid_time & device %in% positive,flag:=TRUE]
   records[valid_time & device %in% negative,flag:=FALSE]
   entries <- records[,.(history_block_id,evidence_dttm=recorded_dttm,flag)]
   mapping <- records[,.(rows=.N),by=.(device,valid_time,flag)]
 }
 if(endpoint!="hospitalization") {
   flags <- entries[,.(nco_event=nco_any(flag)),by=history_block_id]
   history <- merge(history,flags,by="history_block_id",all.x=TRUE)
 }
 # Latest evidence is at or before cutoff; hospital diagnosis/origin evidence is
 # dated by discharge, since these tables do not provide diagnosis event times.
 evidence <- if(any(entries$flag %in% TRUE))entries[flag %in% TRUE,.(last_evidence=max(evidence_dttm)),by=history_block_id] else
   data.table::data.table(history_block_id=character(),last_evidence=as.POSIXct(character(),tz="UTC"))
 history <- merge(history,evidence,by="history_block_id",all.x=TRUE)
 hits <- history[nco_event %in% TRUE]
 counts <- if(nrow(hits))hits[,.(prior_nco_blocks=.N,last_nco_admission=max(episode_start),
    last_nco_evidence=max(last_evidence)),by=hospital_block_id] else data.table::data.table(hospital_block_id=character(),prior_nco_blocks=integer(),
    last_nco_admission=as.POSIXct(character(),tz="UTC"),last_nco_evidence=as.POSIXct(character(),tz="UTC"))
 c <- merge(c,counts,by="hospital_block_id",all.x=TRUE,sort=FALSE)
 c[is.na(prior_nco_blocks),prior_nco_blocks:=0L]
 uncertain <- history[is.na(nco_event),hospital_block_id]
 if(nrow(bad_h)) {
   bad <- merge(bad_h,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
   uncertain <- union(uncertain,bad[is.na(admission_dttm)|
     (admission_dttm>=window_start & admission_dttm<=window_end),hospital_block_id])
 }
 c[,history_uncertain:=hospital_block_id %in% uncertain]
 c[,prior_nco:=as.integer(prior_nco_blocks>0L)]
 c[prior_nco==0L & history_uncertain,prior_nco:=NA_integer_]
 c[,nco_eligible:=full_source_window & !is.na(prior_nco)]
 c[,days_since_last_nco:=as.numeric(difftime(nco_time_zero,last_nco_evidence,units="days"))]
 list(cohort=c,nco_admissions=hits,history=history,mapping=mapping,
   audit=data.table::data.table(measure=c("historical_hospitalization_rows","invalid_hospitalization_dates","index_connected_blocks_excluded",
      "eligible_prior_blocks","prior_blocks_with_unknown_evidence","minimum_gap_hours"),
      value=c(nrow(h),nrow(bad_h),length(index_blocks),nrow(history),sum(is.na(history$nco_event)),48)))
}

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
