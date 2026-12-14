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

build_prior_pneumonia_nco <- function(cohort,crosswalk,hospitalization,diagnosis,
                                      coverage_start,coverage_end) {
  c <- data.table::copy(data.table::as.data.table(cohort))
  h <- data.table::copy(data.table::as.data.table(hospitalization))
  cw <- data.table::as.data.table(crosswalk)
  d <- classify_prior_pneumonia(diagnosis)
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
  flags <- d[,.(pneumonia=if(any(pneumonia_poa %in% TRUE)) TRUE else
    if(anyNA(pneumonia_poa)) NA else FALSE),by=hospitalization_id]
  entries <- merge(blocks[,.(hospitalization_id,history_block_id)],flags,by="hospitalization_id",all.x=TRUE)
  episode_flags <- entries[,.(pneumonia=if(any(pneumonia %in% TRUE)) TRUE else
    if(anyNA(pneumonia)) NA else FALSE),by=history_block_id]
  history <- merge(history,episode_flags,by="history_block_id",all.x=TRUE)
  hits <- history[pneumonia %in% TRUE]
  counts <- if(nrow(hits)) hits[,.(prior_pneumonia_blocks=.N,last_pneumonia_admission=max(episode_start)),by=hospital_block_id] else
    data.table::data.table(hospital_block_id=character(),prior_pneumonia_blocks=integer(),
      last_pneumonia_admission=as.POSIXct(character(),tz="UTC"))
  c <- merge(c,counts,by="hospital_block_id",all.x=TRUE,sort=FALSE)
  c[is.na(prior_pneumonia_blocks),prior_pneumonia_blocks:=0L]
  uncertain <- unique(history[is.na(pneumonia),hospital_block_id])
  if(nrow(bad_h)) {
    uncertain_h <- merge(bad_h,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
    uncertain <- union(uncertain,uncertain_h[is.na(admission_dttm) |
      (admission_dttm>=window_start & admission_dttm<window_end),hospital_block_id])
  }
  c[, history_uncertain := hospital_block_id %in% uncertain]
  c[, prior_pneumonia := as.integer(prior_pneumonia_blocks>0L)]
  c[prior_pneumonia==0L & history_uncertain,prior_pneumonia:=NA_integer_]
  c[, nco_eligible := full_source_window & !is.na(prior_pneumonia)]
  c[, days_since_last_pneumonia := as.numeric(difftime(window_end,last_pneumonia_admission,units="days"))]
  list(cohort=c,pneumonia_admissions=hits,history=history,
    mapping=d[,.(rows=.N),by=.(format,code,poa,pneumonia_poa)],
    audit=data.table::data.table(measure=c("historical_hospitalization_rows","historical_diagnosis_rows",
       "invalid_hospitalization_dates","index_connected_blocks_excluded","eligible_prior_blocks","prior_blocks_missing_or_ambiguous_diagnoses"),
       value=c(nrow(h),nrow(d),nrow(bad_h),length(index_blocks),nrow(history),sum(is.na(history$pneumonia)))))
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
