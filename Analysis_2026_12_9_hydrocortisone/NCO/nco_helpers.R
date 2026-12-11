# Historical systemic exposure: any positive given dose, without a treatment-dose threshold.
classify_prior_systemic_steroids <- function(a) {
 a <- data.table::copy(data.table::as.data.table(a))
 clean <- function(x) tolower(trimws(as.character(x)))
 a[, `:=`(drug=clean(med_category),route=clean(med_route_category),action=clean(mar_action_category),dose=suppressWarnings(as.numeric(med_dose)))]
 drugs <- c("hydrocortisone","methylprednisolone","dexamethasone","prednisone","prednisolone","betamethasone")
 if(!"med_group" %in% names(a)) a[,med_group:=NA_character_]
 a[, systemic_steroid := FALSE]
 candidate <- a$drug %in% drugs
 unknown_drug <- (!a$drug %in% c(drugs,"fludrocortisone") & clean(a$med_group) %in% "steroid") | ((is.na(a$drug)|a$drug=="") & is.na(a$med_group))
 a[unknown_drug,systemic_steroid:=NA]
 a[candidate,systemic_steroid:=NA]
 a[candidate & action %in% "not_given",systemic_steroid:=FALSE]
 a[candidate & is.finite(dose) & dose<=0,systemic_steroid:=FALSE]
 a[(candidate | unknown_drug) & route %in% c("inhaled","topical","ophthalmic","otic","intra_articular","intraarticular","nasal","intranasal","rectal"),systemic_steroid:=FALSE]
 a[candidate & action %in% "given" & route %in% c("iv","enteral","im") & is.finite(dose) & dose>0,systemic_steroid:=TRUE]
 a
}

# Historical systemic corticosteroid outcome, with completed index-independent hospitalization blocks.
# Data capture is within this extract; absence is never evidence of outside-system absence.
build_prior_steroid_nco <- function(cohort, crosswalk, hospitalization, medication,
                                coverage_start, coverage_end) {
  c <- data.table::copy(data.table::as.data.table(cohort))
  h <- data.table::copy(data.table::as.data.table(hospitalization))
  a <- data.table::copy(data.table::as.data.table(medication))
  cw <- data.table::as.data.table(crosswalk)
  stopifnot(!anyDuplicated(c$patient_id), !anyDuplicated(c$hospital_block_id))
  for (v in c("patient_id", "hospitalization_id")) h[, (v) := as.character(get(v))]
  for (v in c("admission_dttm", "discharge_dttm")) h[, (v) := as.POSIXct(get(v), tz="UTC")]
  a[, hospitalization_id := as.character(hospitalization_id)]
  a[, admin_dttm := as.POSIXct(admin_dttm, tz="UTC")]
  a <- classify_prior_systemic_steroids(a)
  conflicts <- h[, .(versions=data.table::uniqueN(paste(patient_id,admission_dttm,discharge_dttm))), by=hospitalization_id][versions>1L]
  if (nrow(conflicts)) stop("Conflicting historical hospitalization IDs")
  h <- unique(h, by="hospitalization_id")
  if (!all(as.character(cw$hospitalization_id) %in% h$hospitalization_id))
    stop("Historical hospitalization source lacks selected index encounters")
  c[, `:=`(window_end=as.POSIXct(admission_dttm,tz="UTC"),
            window_start=as.POSIXct(admission_dttm,tz="UTC")-365*86400)]
  c[, full_source_window := window_start >= coverage_start & window_end <= coverage_end]
  bad_h <- h[is.na(admission_dttm)|is.na(discharge_dttm)|admission_dttm>=discharge_dttm]
  valid <- h[!is.na(admission_dttm)&!is.na(discharge_dttm)&admission_dttm<discharge_dttm]
  blocks <- assign_patient_blocks_base(valid,6)
  data.table::setnames(blocks,"hospital_block_id","history_block_id")
  index_blocks <- unique(blocks[hospitalization_id %in% cw$hospitalization_id,history_block_id])
  episodes <- blocks[,.(episode_start=min(admission_dttm),episode_end=max(discharge_dttm)),by=.(patient_id,history_block_id)]
  episodes <- merge(episodes,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
  history <- episodes[!history_block_id %in% index_blocks & episode_end<window_end & episode_end>=window_start]
  linked <- merge(blocks[,.(hospitalization_id,history_block_id,admission_dttm,discharge_dttm)],
                  history[,.(history_block_id,hospital_block_id,window_start,window_end)],by="history_block_id",allow.cartesian=TRUE)
  records <- merge(linked,a,by="hospitalization_id",all.x=TRUE,allow.cartesian=TRUE)
  records[, valid_time := !is.na(admin_dttm) & admin_dttm>=admission_dttm & admin_dttm<=discharge_dttm]
  records[, qualifying_steroid := valid_time & systemic_steroid %in% TRUE &
             admin_dttm>=window_start & admin_dttm<window_end]
  hits <- unique(records[qualifying_steroid %in% TRUE,.(hospital_block_id,history_block_id,admin_dttm)])
  counts <- if(nrow(hits)) hits[,.(prior_steroid_blocks=data.table::uniqueN(history_block_id),last_steroid_administration=max(admin_dttm)),by=hospital_block_id] else
    data.table::data.table(hospital_block_id=character(),prior_steroid_blocks=integer(),last_steroid_administration=as.POSIXct(character(),tz="UTC"))
  c <- merge(c,counts,by="hospital_block_id",all.x=TRUE,sort=FALSE)
  c[is.na(prior_steroid_blocks),prior_steroid_blocks:=0L]
  # Missing medication history or ambiguous historical dates make an observed negative unknown.
  uncertain <- unique(records[!valid_time | is.na(systemic_steroid),hospital_block_id])
  if (nrow(bad_h)) {
    uncertain_h <- merge(bad_h,c[,.(patient_id,hospital_block_id,window_start,window_end)],by="patient_id",allow.cartesian=TRUE)
    uncertain <- union(uncertain,uncertain_h[is.na(admission_dttm)|
      (admission_dttm<window_end & (is.na(discharge_dttm)|discharge_dttm>=window_start)),hospital_block_id])
  }
  c[, history_uncertain := hospital_block_id %in% uncertain]
  c[, prior_steroid := as.integer(prior_steroid_blocks>0L)]
  c[prior_steroid==0L & history_uncertain,prior_steroid:=NA_integer_]
  c[, nco_eligible := full_source_window & !is.na(prior_steroid)]
  c[, days_since_last_steroid := as.numeric(difftime(window_end,last_steroid_administration,units="days"))]
  list(cohort=c,steroid_administrations=hits,history=history,
       mapping=a[,.(rows=.N),by=.(drug,route,action,systemic_steroid)],
       audit=data.table::data.table(measure=c("historical_hospitalization_rows","historical_medication_rows","invalid_hospitalization_dates","index_connected_blocks_excluded"),
                                   value=c(nrow(h),nrow(a),nrow(bad_h),length(index_blocks))))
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
