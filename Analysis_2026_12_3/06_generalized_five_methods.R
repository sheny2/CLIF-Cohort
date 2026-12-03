#!/usr/bin/env Rscript
# Dedicated five-method library for the November 15, 2026 standalone analysis.
# Strategy 1: initiate by grace end; strategy 0: initiation later or never.
# Site-specific logistic initiation models use untreated grace-period rows.
# Adherence weights freeze after grace; natural-censoring weights may continue.
# Raw/clipped weights, probabilities and fit objects are retained for diagnostics.
# Six-hour risk-set boundaries and fixed-nuisance influence-function inference
# follow the original five-method implementation; see README for limitations.

`%||%` <- function(x, y) if (is.null(x)) y else x
G6_DISCHARGE_RULE <- "untreated_alive_discharge_by_grace_compatible_both_v1"

g6_clamp_prob <- function(p, eps = 1e-6) {
  pmin(pmax(as.numeric(p), eps), 1 - eps)
}

g6_default_binary_learner <- function() {
  list(
    fit = function(formula, data) {
      glm(formula, data = data, family = binomial())
    },
    predict = function(model, newdata) {
      predict(model, newdata = newdata, type = "response")
    }
  )
}

g6_validate_learner <- function(x, name) {
  if (!is.list(x) || !is.function(x$fit) || !is.function(x$predict))
    stop("Learner '", name, "' must contain fit() and predict() functions.")
  x
}

g6_make_formula <- function(response, terms) {
  if (response == ".A") terms <- terms[!grepl("\\.time", terms)]
  terms <- unique(terms[nzchar(terms)])
  reformulate(if (length(terms)) terms else "1", response = response)
}

g6_first_by_unit <- function(d) {
  d[!duplicated(d$.uid), , drop = FALSE]
}

g6_prepare_data <- function(data, site_col, id_col, time_col, event_col,
                            censor_col, initiation_col, treatment_col,
                            baseline_covariates, time_varying_covariates,
                            horizon, lag_initial) {
  if (!is.data.frame(data)) data <- as.data.frame(data)

  user_cols <- c(id_col, time_col, event_col, censor_col, initiation_col,
                 treatment_col, site_col, baseline_covariates,
                 time_varying_covariates)
  user_cols <- unique(user_cols[!is.na(user_cols) & nzchar(user_cols)])
  missing_cols <- setdiff(user_cols, names(data))
  if (length(missing_cols))
    stop("Missing input columns: ", paste(missing_cols, collapse = ", "))

  covars <- unique(c(baseline_covariates, time_varying_covariates))
  if (length(intersect(baseline_covariates, time_varying_covariates)))
    stop("A covariate cannot be both baseline and time-varying.")
  if (any(make.names(covars) != covars))
    stop("Covariate names must be syntactically valid R names.")

  reserved <- c(".site", ".id", ".uid", ".time", ".time_f", ".event",
                ".censor", ".init", ".trt", ".trt_lag", ".S")
  if (length(intersect(names(data), reserved)))
    stop("Input uses reserved internal columns: ",
         paste(intersect(names(data), reserved), collapse = ", "))

  d <- data
  d$.site <- if (is.null(site_col)) "site_1" else as.character(d[[site_col]])
  d$.id <- as.character(d[[id_col]])
  d$.uid <- interaction(d$.site, d$.id, drop = TRUE, lex.order = TRUE)
  d$.time <- as.integer(d[[time_col]])
  d$.event <- as.integer(d[[event_col]])
  d$.censor <- if (is.null(censor_col)) 0L else as.integer(d[[censor_col]])

  if (anyNA(d[, c(".site", ".id", ".time", ".event", ".censor", covars),
                    drop = FALSE]))
    stop("Missing values are not allowed in required columns or covariates.")
  if (any(!d$.event %in% 0:1) || any(!d$.censor %in% 0:1))
    stop("Event and censoring indicators must be binary.")
  if (any(d$.event + d$.censor > 1))
    stop("Event and natural censoring cannot occur in the same interval.")

  d <- d[order(d$.site, d$.id, d$.time), , drop = FALSE]
  rownames(d) <- NULL
  split_rows <- split(seq_len(nrow(d)), d$.uid)
  bad_sequence <- vapply(split_rows, function(ii) {
    !identical(d$.time[ii], seq_len(length(ii)))
  }, logical(1))
  if (any(bad_sequence))
    stop("Every subject must have consecutive rows starting at interval 1.")
  if (any(d$.time < 1L | d$.time > horizon))
    stop("Observed interval values must lie in 1:horizon.")

  terminal_bad <- vapply(split_rows, function(ii) {
    term <- which(d$.event[ii] == 1L | d$.censor[ii] == 1L)
    length(term) > 1L || (length(term) == 1L && term != length(ii)) ||
      (length(term) == 0L && d$.time[ii[length(ii)]] != horizon)
  }, logical(1))
  if (any(terminal_bad))
    stop("Each subject must end at event/censoring or at the horizon.")

  if (!is.null(initiation_col)) {
    d$.init <- as.integer(d[[initiation_col]])
    if (any(!d$.init %in% 0:1))
      stop("initiation_col must be binary.")
    n_init <- vapply(split(seq_len(nrow(d)), d$.uid),
                     function(ii) sum(d$.init[ii]), numeric(1))
    if (any(n_init > 1L))
      stop("initiation_col may equal 1 at most once per subject.")
  } else if (!is.null(treatment_col)) {
    d$.trt <- as.integer(d[[treatment_col]])
    if (any(!d$.trt %in% 0:1))
      stop("treatment_col must be binary.")
    nonabsorbing <- vapply(split(seq_len(nrow(d)), d$.uid), function(ii) {
      any(diff(d$.trt[ii]) < 0)
    }, logical(1))
    if (any(nonabsorbing))
      stop("treatment_col must be absorbing (it cannot return from 1 to 0).")
    d$.init <- unlist(lapply(split(d$.trt, d$.uid),
                             function(x) as.integer(x == 1L &
                               c(0L, head(x, -1L)) == 0L)),
                      use.names = FALSE)
  } else {
    stop("Supply initiation_col or treatment_col.")
  }

  S_map <- vapply(split(seq_len(nrow(d)), d$.uid), function(ii) {
    z <- d$.time[ii][d$.init[ii] == 1L]
    if (length(z)) z[1] else Inf
  }, numeric(1))
  d$.S <- unname(S_map[as.character(d$.uid)])
  d$.trt <- as.integer(d$.time >= d$.S)
  d$.trt_lag <- unlist(lapply(split(d$.trt, d$.uid),
                              function(x) c(0L, head(x, -1L))),
                       use.names = FALSE)
  d$.time_f <- factor(d$.time, levels = seq_len(horizon))
  if (!"adherence_end_m" %in% names(d)) d$adherence_end_m <- horizon
  if (!"early_alive_discharge_untreated" %in% names(d)) d$early_alive_discharge_untreated <- FALSE
  if (anyNA(d$adherence_end_m) || any(d$adherence_end_m < 0 | d$adherence_end_m > horizon) ||
      anyNA(d$early_alive_discharge_untreated)) stop("Invalid discharge-adherence fields")
  for (v in c("adherence_end_m", "early_alive_discharge_untreated")) {
    if (any(vapply(split(d[[v]],d$.uid),function(x)length(unique(x))!=1L,logical(1))))
      stop("Discharge-adherence fields must be constant per subject")
  }

  baseline_bad <- vapply(baseline_covariates, function(v) {
    any(vapply(split(d[[v]], d$.uid),
               function(x) length(unique(x)) != 1L, logical(1)))
  }, logical(1))
  if (any(baseline_bad))
    stop("Baseline covariates vary within subject: ",
         paste(baseline_covariates[baseline_bad], collapse = ", "))

  lag_names <- if(length(time_varying_covariates)) paste0("lag_", time_varying_covariates) else character()
  for (j in seq_along(time_varying_covariates)) {
    v <- time_varying_covariates[j]
    d[[lag_names[j]]] <- unlist(lapply(split(d[[v]], d$.uid),
                                       function(x) c(lag_initial,
                                                     head(x, -1L))),
                                use.names = FALSE)
  }

  list(data = d, lag_names = lag_names)
}

g6_default_terms <- function(baseline, tv, lags, include_lags,
                             transition_include_treatment,
                             transition_include_time) {
  history <- c(baseline, tv, if (include_lags) lags)
  trans <- c(baseline, lags,
             if (transition_include_treatment) ".trt_lag",
             if (transition_include_time) ".time_f")
  list(
    initiation_denominator = c(".time_f", history),
    initiation_numerator = ".time_f",
    censoring_denominator = c(".time_f", history, ".trt"),
    censoring_numerator = ".time_f",
    outcome = c(".time_f", history, ".trt"),
    transition = trans
  )
}

g6_merge_terms <- function(defaults, user) {
  if (is.null(user)) return(defaults)
  bad <- setdiff(names(user), names(defaults))
  if (length(bad))
    stop("Unknown model_terms entries: ", paste(bad, collapse = ", "))
  for (nm in names(user)) defaults[[nm]] <- user[[nm]]
  defaults
}

g6_fit_binary <- function(data, response, terms, learner) {
  form <- g6_make_formula(response, terms)
  observed_response <- data[[response]]
  if (length(unique(observed_response)) < 2L) {
    probability <- g6_clamp_prob(mean(observed_response))
    constant_learner <- list(
      fit = function(formula, data) list(probability = probability),
      predict = function(model, newdata) {
        rep(model$probability, nrow(newdata))
      }
    )
    return(list(
      model = constant_learner$fit(form, data),
      learner = constant_learner,
      formula = form,
      constant = TRUE
    ))
  }
  list(model = learner$fit(form, data), learner = learner, formula = form)
}

g6_predict_binary <- function(fit, newdata) {
  g6_clamp_prob(fit$learner$predict(fit$model, newdata))
}

g6_common_init_numerator <- function(d, horizon) {
  ad <- d[d$.time <= pmin(d$.S, horizon, d$adherence_end_m), , drop = FALSE]
  out <- numeric(horizon)
  for (m in seq_len(horizon)) {
    rows <- ad$.time == m
    out[m] <- if (any(rows)) mean(ad$.init[rows]) else 0
  }
  g6_clamp_prob(out)
}

g6_local_components <- function(d, cfg, common_init_num = NULL) {
  M <- cfg$horizon
  units <- g6_first_by_unit(d)
  uid <- as.character(units$.uid)
  n <- length(uid)
  ii <- match(as.character(d$.uid), uid)
  mm <- d$.time
  cell <- cbind(ii, mm)

  obs <- event <- censor <- matrix(FALSE, n, M)
  obs[cell] <- TRUE
  event[cell] <- d$.event == 1L
  censor[cell] <- d$.censor == 1L

  init_rows <- d$.time <= pmin(d$.S, cfg$tau, d$adherence_end_m)
  ad <- d[init_rows, , drop = FALSE]
  afit <- g6_fit_binary(ad, ".init", cfg$terms$initiation_denominator,
                        cfg$learners$initiation)
  Hden <- Hnum <- matrix(NA_real_, n, M)
  acell <- cbind(match(as.character(ad$.uid), uid), ad$.time)
  Hden[acell] <- g6_predict_binary(afit, ad)
  if (is.null(common_init_num)) {
    nfit <- g6_fit_binary(ad, ".init", cfg$terms$initiation_numerator,
                          cfg$learners$initiation)
    Hnum[acell] <- g6_predict_binary(nfit, ad)
  } else {
    if (length(common_init_num) != M || any(!is.finite(common_init_num))) {
      stop("common_init_num must contain one finite probability per interval.")
    }
    Hnum[acell] <- g6_clamp_prob(common_init_num[ad$.time])
  }

  cd <- d[d$.event == 0L & d$.time <= d$adherence_end_m, , drop = FALSE]
  cfit <- g6_fit_binary(cd, ".censor", cfg$terms$censoring_denominator,
                        cfg$learners$censoring)
  cnfit <- g6_fit_binary(cd, ".censor", cfg$terms$censoring_numerator,
                         cfg$learners$censoring)
  cd1 <- cd
  Son1 <- ifelse(cd$early_alive_discharge_untreated, Inf, ifelse(cd$.S <= cfg$tau, cd$.S, cfg$tau))
  cd1$.trt <- as.integer(cd1$.time >= Son1)
  cd0 <- cd
  cd0$.trt <- as.integer(cd0$.S > cfg$tau & cd0$.time > cfg$tau & cd0$.time >= cd0$.S)
  Cden1 <- Cden0 <- Cnum <- matrix(NA_real_, n, M)
  ccell <- cbind(match(as.character(cd$.uid), uid), cd$.time)
  Cden1[ccell] <- g6_predict_binary(cfit, cd1)
  Cden0[ccell] <- g6_predict_binary(cfit, cd0)
  Cnum[ccell] <- g6_predict_binary(cnfit, cd)

  S <- units$.S
  C1 <- ifelse(S <= cfg$tau | units$early_alive_discharge_untreated, M + 1, cfg$tau)
  C0 <- ifelse(is.finite(S) & S <= cfg$tau, S - 1L, M + 1)
  W1 <- W0 <- matrix(1, n, M)

  for (i in seq_len(n)) {
    aw1 <- aw0 <- nw1 <- nw0 <- 1
    for (m in seq_len(M)) {
      hd <- Hden[i, m]; hn <- Hnum[i, m]
      if (is.finite(hd) && is.finite(hn)) {
        if (m <= cfg$tau && m <= units$adherence_end_m[i]) {
          if (S[i] == m) aw1 <- aw1 * hn / hd
          if (S[i] > m) aw1 <- aw1 * (1 - hn) / (1 - hd)
        }
        if (m <= cfg$tau && m <= units$adherence_end_m[i] && S[i] > m) aw0 <- aw0 * (1 - hn) / (1 - hd)
      }

      W1[i, m] <- aw1 * nw1
      W0[i, m] <- aw0 * nw0

      if (m < units$adherence_end_m[i] && obs[i, m] && !event[i, m] && !censor[i, m] &&
          is.finite(Cden1[i, m]) && is.finite(Cden0[i, m]) &&
          is.finite(Cnum[i, m])) {
        nw1 <- nw1 * (1 - Cnum[i, m]) / (1 - Cden1[i, m])
        nw0 <- nw0 * (1 - Cnum[i, m]) / (1 - Cden0[i, m])
      }
    }
  }

  clip <- function(W) {
    vals <- W[obs & is.finite(W)]
    q <- quantile(vals, probs = cfg$trunc, names = FALSE, na.rm = TRUE)
    pmin(pmax(W, q[1]), q[2])
  }
  raw_W1 <- W1; raw_W0 <- W0
  W1 <- clip(W1); W0 <- clip(W0)

  R1 <- R0 <- D1 <- D0 <- matrix(FALSE, n, M)
  for (m in seq_len(M)) {
    R1[, m] <- obs[, m] & m <= C1
    R0[, m] <- obs[, m] & m <= C0
    D1[, m] <- R1[, m] & event[, m]
    D0[, m] <- R0[, m] & event[, m]
  }

  list(n = n, M = M, uid = uid, S = S, obs = obs, event = event,
       censor = censor, W1 = W1, W0 = W0, R1 = R1, R0 = R0,
       D1 = D1, D0 = D0, raw_W1 = raw_W1, raw_W0 = raw_W0,
       Hden = Hden, Hnum = Hnum, adherence_end_m = units$adherence_end_m,
       early_alive_discharge_untreated = units$early_alive_discharge_untreated,
       initiation_fit = afit, censoring_fit = cfit,
       censoring_numerator_fit = cnfit)
}

g6_local_stats <- function(x) {
  list(
    M = x$M,
    dw1 = colSums(x$W1 * x$D1), rw1 = colSums(x$W1 * x$R1),
    dw0 = colSums(x$W0 * x$D0), rw0 = colSums(x$W0 * x$R0),
    local = x
  )
}

g6_contrasts <- function(S1, S0, M) {
  psi1 <- 1 - S1[M + 1L]
  psi0 <- 1 - S0[M + 1L]
  RMST1 <- sum(S1[seq_len(M)])
  RMST0 <- sum(S0[seq_len(M)])
  list(S1 = S1, S0 = S0, psi1 = psi1, psi0 = psi0,
       RD = psi1 - psi0, RR = psi1 / psi0,
       OR = (psi1 / (1 - psi1)) / (psi0 / (1 - psi0)),
       RMST1 = RMST1, RMST0 = RMST0, RMST_diff = RMST1 - RMST0)
}

g6_local_influence <- function(x, lambda1, lambda0, S1, S0, RW1, RW0,
                               est) {
  n <- x$n; M <- x$M
  cumU1 <- cumU0 <- numeric(n)
  IF_RMST1 <- IF_RMST0 <- numeric(n)
  for (m in seq_len(M)) {
    IF_RMST1 <- IF_RMST1 - S1[m] * cumU1
    IF_RMST0 <- IF_RMST0 - S0[m] * cumU0
    if (RW1[m] > 0 && lambda1[m] < 1)
      cumU1 <- cumU1 + (x$W1[, m] / RW1[m]) *
        (x$D1[, m] - lambda1[m] * x$R1[, m]) / (1 - lambda1[m])
    if (RW0[m] > 0 && lambda0[m] < 1)
      cumU0 <- cumU0 + (x$W0[, m] / RW0[m]) *
        (x$D0[, m] - lambda0[m] * x$R0[, m]) / (1 - lambda0[m])
  }
  IF1 <- S1[M + 1L] * cumU1
  IF0 <- S0[M + 1L] * cumU0
  p1 <- min(max(est$psi1, 1e-8), 1 - 1e-8)
  p0 <- min(max(est$psi0, 1e-8), 1 - 1e-8)
  list(
    sum_RD2 = sum((IF1 - IF0)^2),
    sum_logRR2 = sum((IF1 / p1 - IF0 / p0)^2),
    sum_logOR2 = sum((IF1 / (p1 * (1 - p1)) -
                       IF0 / (p0 * (1 - p0)))^2),
    sum_RMSTdiff2 = sum((IF_RMST1 - IF_RMST0)^2),
    sum_RMST1_2 = sum(IF_RMST1^2),
    sum_RMST0_2 = sum(IF_RMST0^2)
  )
}

g6_central_ccw <- function(stats) {
  M <- stats[[1]]$M
  add <- function(nm) Reduce(`+`, lapply(stats, `[[`, nm))
  DW1 <- add("dw1"); RW1 <- add("rw1")
  DW0 <- add("dw0"); RW0 <- add("rw0")
  lambda1 <- ifelse(RW1 > 0, DW1 / RW1, 0)
  lambda0 <- ifelse(RW0 > 0, DW0 / RW0, 0)
  S1 <- c(1, cumprod(1 - lambda1))
  S0 <- c(1, cumprod(1 - lambda0))
  est <- g6_contrasts(S1, S0, M)
  infl <- lapply(stats, function(s)
    g6_local_influence(s$local, lambda1, lambda0, S1, S0, RW1, RW0, est))
  agg <- function(nm) sqrt(sum(vapply(infl, `[[`, numeric(1), nm)))
  z <- qnorm(0.975)
  se_rd <- agg("sum_RD2"); se_rr <- agg("sum_logRR2")
  se_or <- agg("sum_logOR2"); se_rm <- agg("sum_RMSTdiff2")
  c(est, list(
    lambda1 = lambda1, lambda0 = lambda0,
    SE_RD = se_rd, SE_logRR = se_rr, SE_logOR = se_or,
    SE_RMSTdiff = se_rm,
    SE_RMST1 = agg("sum_RMST1_2"), SE_RMST0 = agg("sum_RMST0_2"),
    CI_RD = est$RD + c(-1, 1) * z * se_rd,
    CI_RR = exp(log(est$RR) + c(-1, 1) * z * se_rr),
    CI_OR = exp(log(est$OR) + c(-1, 1) * z * se_or),
    CI_RMSTdiff = est$RMST_diff + c(-1, 1) * z * se_rm,
    variance_type = paste(
      "federated influence function; fitted weights, estimated common",
      "numerator, and adaptive truncation cutoffs treated as fixed"
    )
  ))
}

g6_result_rows <- function(fit, method) {
  estimands <- c("psi1", "psi0", "RD", "RR", "OR",
                 "RMST1", "RMST0", "RMST_diff")
  se_map <- c(RD = "SE_RD", RR = "SE_logRR", OR = "SE_logOR",
              RMST1 = "SE_RMST1", RMST0 = "SE_RMST0",
              RMST_diff = "SE_RMSTdiff")
  ci_map <- c(RD = "CI_RD", RR = "CI_RR", OR = "CI_OR",
              RMST_diff = "CI_RMSTdiff")
  do.call(rbind, lapply(estimands, function(e) {
    se_name <- unname(se_map[e])
    ci_name <- unname(ci_map[e])
    se <- if (is.na(se_name)) NA_real_ else fit[[se_name]] %||% NA_real_
    ci <- if (is.na(ci_name)) c(NA_real_, NA_real_) else
      fit[[ci_name]] %||% c(NA_real_, NA_real_)
    data.frame(method = method, estimand = e, estimate = fit[[e]],
               se = se, ci_lo = ci[1], ci_hi = ci[2],
               stringsAsFactors = FALSE)
  }))
}

g6_grouped_stats_from_component <- function(x, tau, weighted = TRUE) {
  group1 <- x$S <= tau
  arm1 <- matrix(group1, nrow = x$n, ncol = x$M)
  arm0 <- !arm1
  local <- list(
    n = x$n,
    M = x$M,
    W1 = if (weighted) x$W1 else matrix(1, x$n, x$M),
    W0 = if (weighted) x$W0 else matrix(1, x$n, x$M),
    R1 = x$obs & arm1,
    R0 = x$obs & arm0,
    D1 = x$obs & x$event & arm1,
    D0 = x$obs & x$event & arm0
  )
  g6_local_stats(local)
}

g6_ipcw_no_clone_from_components <- function(components, cfg) {
  stats <- lapply(
    components,
    g6_grouped_stats_from_component,
    tau = cfg$tau,
    weighted = TRUE
  )
  g6_central_ccw(stats)
}

g6_perprotocol_from_components <- function(components, cfg) {
  stats <- lapply(
    components,
    g6_grouped_stats_from_component,
    tau = cfg$tau,
    weighted = FALSE
  )
  g6_central_ccw(stats)
}

g6_landmark_local_stats <- function(site_data, cfg, p_num) {
  tau <- cfg$tau
  M <- cfg$horizon
  landmark <- site_data[
    site_data$.time == tau & site_data$.event == 0L & site_data$.censor == 0L,
    ,
    drop = FALSE
  ]
  if (!nrow(landmark)) {
    return(NULL)
  }

  landmark$.A <- as.integer(landmark$.S <= tau)
  propensity_terms <- setdiff(
    cfg$terms$initiation_denominator,
    c(".time_f", ".trt", ".trt_lag")
  )
  fit <- NULL
  if (length(unique(landmark$.A)) < 2L) {
    p_den <- rep(g6_clamp_prob(mean(landmark$.A)), nrow(landmark))
  } else {
    fit <- g6_fit_binary(
      landmark,
      ".A",
      propensity_terms,
      cfg$learners$initiation
    )
    p_den <- g6_predict_binary(fit, landmark)
    if (any(!is.finite(p_den))) {
      p_den <- rep(g6_clamp_prob(mean(landmark$.A)), nrow(landmark))
    }
  }

  weights <- ifelse(
    landmark$.A == 1L,
    p_num / p_den,
    (1 - p_num) / (1 - p_den)
  )
  limits <- quantile(
    weights[is.finite(weights)],
    probs = cfg$trunc,
    names = FALSE,
    na.rm = TRUE
  )
  raw_weights <- weights
  weights <- pmin(pmax(weights, limits[1L]), limits[2L])
  uid <- as.character(landmark$.uid)
  names(weights) <- uid
  n <- length(uid)
  obs <- event <- matrix(FALSE, n, M)
  rows <- site_data$.uid %in% landmark$.uid & site_data$.time > tau
  post <- site_data[rows, , drop = FALSE]
  if (nrow(post)) {
    cell <- cbind(match(as.character(post$.uid), uid), post$.time)
    obs[cell] <- TRUE
    event[cell] <- post$.event == 1L
  }
  arm1 <- matrix(landmark$.A == 1L, nrow = n, ncol = M)
  post_time <- matrix(rep(seq_len(M) > tau, each = n), nrow = n)
  local <- list(
    n = n,
    M = M,
    W1 = matrix(weights, nrow = n, ncol = M),
    W0 = matrix(weights, nrow = n, ncol = M),
    R1 = obs & arm1 & post_time,
    R0 = obs & !arm1 & post_time,
    D1 = obs & event & arm1 & post_time,
    D0 = obs & event & !arm1 & post_time
  )
  out <- g6_local_stats(local)
  out$diagnostics <- list(uid=uid, A=landmark$.A, propensity=p_den,
    raw_weights=raw_weights, weights=weights, fit=fit)
  out$eligible <- n
  out$treated <- sum(landmark$.A)
  out
}

g6_run_landmark_ipw_general <- function(d, cfg) {
  site_data <- split(d, d$.site)
  counts <- vapply(site_data, function(x) {
    landmark <- x[
      x$.time == cfg$tau & x$.event == 0L & x$.censor == 0L,
      ,
      drop = FALSE
    ]
    c(
      treated = sum(landmark$.S <= cfg$tau),
      eligible = nrow(landmark)
    )
  }, numeric(2))
  totals <- rowSums(counts)
  if (totals[["eligible"]] <= 0) {
    stop("No participants are alive and observed at the landmark.")
  }
  p_num <- g6_clamp_prob(totals[["treated"]] / totals[["eligible"]])
  stats <- Filter(
    Negate(is.null),
    lapply(site_data, g6_landmark_local_stats, cfg = cfg, p_num = p_num)
  )
  fit <- g6_central_ccw(stats)
  fit$landmark_diagnostics <- lapply(stats, `[[`, "diagnostics")
  fit$landmark_eligible <- as.integer(totals[["eligible"]])
  fit$landmark_treated <- as.integer(totals[["treated"]])
  fit
}

run_pneumonia_five_methods <- function(
    data,
    id_col,
    time_col,
    event_col,
    grace_period,
    baseline_covariates = character(),
    time_varying_covariates = character(),
    site_col = NULL,
    censor_col = NULL,
    initiation_col = NULL,
    treatment_col = NULL,
    horizon = NULL,
    weight_truncation = c(0.01, 0.99),
    include_lagged_tv = TRUE,
    lag_initial = 0,
    model_terms = NULL,
    learners = NULL,
    verbose = TRUE) {

  horizon <- as.integer(horizon %||% max(data[[time_col]], na.rm = TRUE))
  tau <- as.integer(grace_period)
  if (length(tau) != 1L || is.na(tau) || tau < 1L || tau >= horizon) {
    stop("grace_period must be one integer in 1:(horizon - 1).")
  }

  prepared <- g6_prepare_data(
    data = data,
    site_col = site_col,
    id_col = id_col,
    time_col = time_col,
    event_col = event_col,
    censor_col = censor_col,
    initiation_col = initiation_col,
    treatment_col = treatment_col,
    baseline_covariates = baseline_covariates,
    time_varying_covariates = time_varying_covariates,
    horizon = horizon,
    lag_initial = lag_initial
  )
  d <- prepared$data
  lag_names <- prepared$lag_names

  default_learner <- g6_default_binary_learner()
  learners <- learners %||% list()
  resolved_learners <- list(
    initiation = g6_validate_learner(
      learners$initiation %||% default_learner,
      "initiation"
    ),
    censoring = g6_validate_learner(
      learners$censoring %||% default_learner,
      "censoring"
    ),
    outcome = g6_validate_learner(
      learners$outcome %||% default_learner,
      "outcome"
    )
  )
  terms <- g6_default_terms(
    baseline_covariates,
    time_varying_covariates,
    lag_names,
    include_lagged_tv,
    transition_include_treatment = FALSE,
    transition_include_time = FALSE
  )
  terms <- g6_merge_terms(terms, model_terms)
  cfg <- list(
    tau = tau,
    horizon = horizon,
    baseline = baseline_covariates,
    tv = time_varying_covariates,
    lag_names = lag_names,
    terms = terms,
    learners = resolved_learners,
    trunc = weight_truncation,
    lag_initial = lag_initial,
    discharge_rule = G6_DISCHARGE_RULE
  )

  if (verbose) {
    message(sprintf(
      "Running Hopkins pneumonia five-method set: N=%d, sites=%d, tau=%d, horizon=%d",
      length(unique(d$.uid)),
      length(unique(d$.site)),
      tau,
      horizon
    ))
  }

  common_init_num <- g6_common_init_numerator(d, horizon)
  site_components <- lapply(
    split(d, d$.site),
    g6_local_components,
    cfg = cfg,
    common_init_num = common_init_num
  )
  site_stats <- lapply(site_components, g6_local_stats)
  fits <- list(
    fed_ccw = g6_central_ccw(site_stats),
    pooled_ccw_site_stratified = g6_central_ccw(site_stats),
    landmark_ipw = g6_run_landmark_ipw_general(d, cfg),
    ipcw_no_clone = g6_ipcw_no_clone_from_components(site_components, cfg),
    perprotocol_naive = g6_perprotocol_from_components(site_components, cfg)
  )
  identity_fields <- c(
    "psi1", "psi0", "RD", "RR", "OR", "RMST1", "RMST0", "RMST_diff",
    "SE_RD", "SE_logRR", "SE_logOR", "SE_RMSTdiff", "SE_RMST1", "SE_RMST0"
  )
  identity_differences <- vapply(identity_fields, function(field) {
    abs(
      as.numeric(fits$fed_ccw[[field]]) -
        as.numeric(fits$pooled_ccw_site_stratified[[field]])
    )
  }, numeric(1))
  if (any(identity_differences > 1e-12, na.rm = TRUE)) {
    stop("Federated CCW failed the site-stratified pooled identity check.")
  }
  estimates <- do.call(rbind, Map(g6_result_rows, fits, names(fits)))
  rownames(estimates) <- NULL

  invisible(list(
    estimates = estimates,
    fits = fits,
    data = d,
    config = cfg,
    site_components = site_components,
    common_init_numerator = common_init_num,
    identity_check = data.frame(
      quantity = identity_fields,
      absolute_difference = identity_differences,
      tolerance = 1e-12,
      passed = identity_differences <= 1e-12,
      stringsAsFactors = FALSE
    )
  ))
}
