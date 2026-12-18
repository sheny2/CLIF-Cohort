# Baseline-standardized sequential initiation-model diagnostic.
# At each observed untreated decision: I(A=1)/h and I(A=0)/(1-h).
# All other baseline patients contribute 1 to BOTH arms. Average over grace
# intervals, so each patient (not decision row or clone) remains the unit.
nco_decision_weights <- function(x,tau,H=x$Hden) {
 h <- H[,seq_len(tau),drop=FALSE]
 active <- is.finite(h)
 if(any(h[active]<=0|h[active]>=1))stop("Invalid initiation probability")
 a <- outer(x$S,seq_len(tau),`==`)
 w1 <- w0 <- matrix(1,x$n,tau)
 w1[active] <- as.numeric(a[active])/h[active]
 w0[active] <- as.numeric(!a[active])/(1-h[active])
 list(w1=rowMeans(w1),w0=rowMeans(w0),active=rowSums(active),
      active_fraction=mean(active))
}

nco_build_diagnostic_cache <- function(run,root,B=499L,seed=20261217L) {
 if(!is.finite(B)||B<25L)stop("NCO_BOOTSTRAP_REPS must be >=25 (499 default)")
 saved <- readRDS(file.path(run,"sensitive","analysis","weight_diagnostics_patient_level.rds"));cfg <- saved$config
 long <- as.data.frame(arrow::read_parquet(file.path(run,"sensitive","analysis","pneumonia_ccw_long.parquet")))
 prepared <- g6_prepare_data(long,"site","hospital_block_id","m","event_m","censor_m","init_m",NULL,cfg$baseline,cfg$tv,cfg$horizon,cfg$lag_initial)$data
 components <- saved$site_components
 uid <- unlist(lapply(components,`[[`,"uid"),use.names=FALSE)
 point <- lapply(components,nco_decision_weights,tau=cfg$tau)
 w1 <- unlist(lapply(point,`[[`,"w1"),use.names=FALSE);w0 <- unlist(lapply(point,`[[`,"w0"),use.names=FALSE)
 active <- unlist(lapply(point,`[[`,"active"),use.names=FALSE)
 map <- unique(data.table::as.data.table(prepared)[,.(uid=as.character(.uid),hospital_block_id=as.character(.id))])
 if(anyDuplicated(uid)||!all(uid %in% map$uid))stop("Diagnostic patient mapping mismatch")
 N <- length(uid);draws <- matrix(NA_integer_,N,B);bw1 <- bw0 <- matrix(NA_real_,N,B)
 fit_ok <- rep(TRUE,B);failures <- list();set.seed(seed)
 # Refit initiation models once per site/replicate, shared by all NCOs.
 offset <- 0L
 for(k in seq_along(components)) {
  x <- components[[k]];n <- x$n;pos <- offset+seq_len(n)
  d <- prepared[as.character(prepared$.uid) %in% x$uid,,drop=FALSE]
  ad <- d[d$.time<=pmin(d$.S,cfg$tau,d$adherence_end_m),,drop=FALSE]
  ad_idx <- split(seq_len(nrow(ad)),as.character(ad$.uid))
  cells <- cbind(match(as.character(ad$.uid),x$uid),ad$.time)
  for(b in seq_len(B)) {
   take <- sample.int(n,n,replace=TRUE);draws[pos,b] <- pos[take]
   rows <- unlist(ad_idx[x$uid[take]],use.names=FALSE)
   z <- tryCatch({
    fit <- g6_fit_binary(ad[rows,,drop=FALSE],".init",cfg$terms$initiation_denominator,cfg$learners$initiation)
    if(inherits(fit$model,"glm")&&!isTRUE(fit$model$converged))stop("Bootstrap initiation fit did not converge")
    observed <- unique(rows)
    H <- matrix(NA_real_,n,x$M);H[cells[observed,,drop=FALSE]] <- g6_predict_binary(fit,ad[observed,,drop=FALSE])
    nco_decision_weights(x,cfg$tau,H)
   },error=function(e) {
    failures[[length(failures)+1L]] <<- data.table::data.table(site=names(components)[k],replicate=b,reason=conditionMessage(e));NULL
   })
   if(is.null(z)){fit_ok[b] <- FALSE;next}
   bw1[pos,b] <- z$w1[take];bw0[pos,b] <- z$w0[take]
  }
  offset <- offset+n
 }
 list(version="baseline_standardized_initiation_v1",uid=uid,hospital_block_id=map$hospital_block_id[match(uid,map$uid)],
  initiation_terms=cfg$terms$initiation_denominator,
  w1=w1,w0=w0,active=active,draws=draws,bw1=bw1,bw0=bw0,fit_ok=fit_ok,failures=data.table::rbindlist(failures),B=B,seed=seed,tau=cfg$tau,
  source_models_converged=all(vapply(components,function(x)!inherits(x$initiation_fit$model,"glm")||isTRUE(x$initiation_fit$model$converged),logical(1))),
  note="Unstabilized initiation-action IPW; neutral equal contribution outside observed decisions; no primary-outcome survival risk-set restriction or clipping. Bootstrap refits initiation models only; primary outcome/censoring models are not used.")
}

nco_beta_tests <- function(beta,se,status="ok") {
 if(status=="ok" && (!is.finite(beta)||!is.finite(se)||se<=0))status <- "Nonestimable beta or standard error"
 data.table::rbindlist(lapply(c(.10,.05,.20),function(tolerance) {
  valid <- status=="ok" && is.finite(beta)&&is.finite(se)&&se>0
  lo <- log1p(-tolerance);hi <- log1p(tolerance)
  p0 <- if(valid)2*pnorm(-abs(beta/se)) else NA_real_
  pe <- if(valid)max(pnorm((beta-lo)/se,lower.tail=FALSE),pnorm((beta-hi)/se)) else NA_real_
  data.table::data.table(tolerance=tolerance,primary_margin=tolerance==.10,beta_nco=beta,se_beta=se,
   prevalence_ratio=exp(beta),lower95=if(valid)exp(beta-qnorm(.975)*se) else NA_real_,upper95=if(valid)exp(beta+qnorm(.975)*se) else NA_real_,
   lower90=if(valid)exp(beta-qnorm(.95)*se) else NA_real_,upper90=if(valid)exp(beta+qnorm(.95)*se) else NA_real_,
   equivalence_lower=1-tolerance,equivalence_upper=1+tolerance,p_zero=p0,p_equivalence=pe,
   reject_zero=if(valid)p0<.05 else NA,equivalent=if(valid)pe<.05 else NA,
   interpretation=if(!valid)status else if(pe<.05 && p0<.05)"Nonzero but within tolerance" else if(pe<.05)"Within tolerance" else if(p0<.05)"Association detected; equivalence not established" else "Inconclusive")
 }))
}

nco_evaluate_diagnostic <- function(cache,cohort,minimum=10L) {
 if(anyDuplicated(cache$hospital_block_id)||anyDuplicated(cohort$hospital_block_id)||
    !setequal(cache$hospital_block_id,cohort$hospital_block_id))stop("Diagnostic must represent the entire original baseline cohort")
 ix <- match(cache$hospital_block_id,cohort$hospital_block_id)
 if(anyNA(ix))stop("Diagnostic cache/cohort mismatch")
 y <- cohort$prior_nco[ix];eligible <- cohort$nco_eligible[ix]
 y[!eligible] <- NA_real_
 point <- nco_contrast(y,cache$w1,cache$w0,minimum)
 betas <- rep(NA_real_,cache$B)
 for(b in which(cache$fit_ok)) {
  yy <- y[cache$draws[,b]]
  betas[b] <- nco_contrast(yy,cache$bw1[,b],cache$bw0[,b],minimum=1L)$summary$log_pr
 }
 good <- is.finite(betas);required <- max(25L,ceiling(.8*cache$B))
 se <- if(sum(good)>=required)sd(betas[good]) else NA_real_
 status <- point$status
 if(status=="ok"&&sum(good)<required)status <- "Insufficient successful patient-bootstrap replicates"
 # A nonconverged source model is not rescued by a bootstrap SE.
 if(status=="ok" && (!is.finite(se)||se<=0))status <- "Degenerate bootstrap standard error"
 if(status=="ok" && !isTRUE(cache$source_models_converged))status <- "Nonconverged source initiation model"
 tests <- nco_beta_tests(point$summary$log_pr,se,status)
 tests[,`:=`(bootstrap_requested=cache$B,bootstrap_successful=sum(good),status=status,
             diagnostic_population="Baseline history-supported patients; common observed initiation decisions; neutral resolved-patient contributions")]
 list(point=point,tests=tests,bootstrap_beta=betas,eligible=eligible,
  audit=data.table::data.table(measure=c("baseline_patients","history_supported_patients","patients_with_decisions","patients_without_decisions","total_observed_decisions"),
    value=c(length(y),sum(eligible),sum(eligible & cache$active>0),sum(eligible & cache$active==0),sum(cache$active[eligible]))))
}
