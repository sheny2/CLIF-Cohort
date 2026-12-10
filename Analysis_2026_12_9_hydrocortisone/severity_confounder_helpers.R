# Additional decision-history features. Optional fields are audited, never fabricated.
prior_severity_value <- function(grid, source, time_col, value_col, max_hours, bounds) {
  x <- copy(as.data.table(source))
  x[, value := suppressWarnings(as.numeric(get(value_col)))]
  x[, seconds := as.numeric(as.POSIXct(get(time_col), tz="UTC"))]
  x <- x[is.finite(value) & value >= bounds[1] & value <= bounds[2] & is.finite(seconds),
         .(hospital_block_id, seconds, value)]
  if (!nrow(x)) return(rep(NA_real_, nrow(grid)))
  # Multiple simultaneous values are summarized without depending on row order.
  x <- x[, .(value=median(value)), by=.(hospital_block_id,seconds)]
  setkey(x,hospital_block_id,seconds)
  q <- grid[,.(hospital_block_id,seconds=as.numeric(decision_dttm)-1e-6)]
  x[, observed_seconds := seconds]
  z <- x[q,on=.(hospital_block_id,seconds),roll=TRUE]
  age <- (as.numeric(grid$decision_dttm)-z$observed_seconds)/3600
  z$value[!is.finite(age) | age > max_hours | age <= 0] <- NA_real_
  z$value
}

add_severity_confounders <- function(long,cohort,data_dir,map_blocks,out,grace_hours) {
  read_optional <- function(file,cols) {
    path <- file.path(data_dir,file)
    if (!file.exists(path)) return(data.table())
    ds <- arrow::open_dataset(path)
    if (!all(cols %in% ds$schema$names)) return(data.table())
    crosswalk <- get("crosswalk",envir=environment(map_blocks))
    ids <- unique(as.character(crosswalk$hospitalization_id))
    z <- ds |> dplyr::filter(.data$hospitalization_id %in% ids) |>
      dplyr::select(dplyr::all_of(cols)) |> dplyr::collect() |> as.data.table()
    map_blocks(z)
  }
  norm <- function(x) gsub("[^a-z0-9]+","_",tolower(trimws(as.character(x))))
  specs <- list()
  v <- read_optional("clif_vitals.parquet",c("hospitalization_id","recorded_dttm","vital_category","vital_value"))
  if(nrow(v)) v[,category:=norm(vital_category)]
  for (name in c("resp_rate","heart_rate","sbp","map")) {
    bounds <- switch(name,resp_rate=c(1,100),heart_rate=c(10,300),sbp=c(30,300),map=c(20,200))
    specs[[paste0("severity_",name)]] <- list(x=if(nrow(v))v[category==name] else v,t="recorded_dttm",v="vital_value",h=12,b=bounds)
  }
  labfile <- file.path(data_dir,"clif_labs.parquet")
  ds <- arrow::open_dataset(labfile)
  # Result time avoids treating a blood draw as available before it was reported.
  time <- if("lab_result_dttm"%in%ds$schema$names) "lab_result_dttm" else "lab_collect_dttm"
  l <- read_optional("clif_labs.parquet",c("hospitalization_id",time,"lab_category","lab_value_numeric"))
  aliases <- list(lactate=c("lactate","lactate_serum","lactate_arterial"),bun=c("bun","urea_nitrogen","blood_urea_nitrogen"),
    ph=c("ph_arterial","arterial_ph"),paco2=c("pco2_arterial","paco2","arterial_pco2"),pao2=c("po2_arterial","pao2","arterial_po2"),
    creatinine=c("creatinine","creatinine_serum","serum_creatinine"))
  if(nrow(l))l[,category:=norm(lab_category)]
  for(name in names(aliases)) {
    bounds <- switch(name,lactate=c(0,30),bun=c(0,250),ph=c(6.5,8),paco2=c(10,200),pao2=c(20,700),creatinine=c(0,30))
    specs[[paste0("severity_",name)]] <- list(x=if(nrow(l))l[category%in%aliases[[name]]] else l,t=time,v="lab_value_numeric",h=24,b=bounds)
  }
  for(name in c("fio2_set","peep_set","lpm_set","resp_rate_obs")) {
    r <- read_optional("clif_respiratory_support.parquet",c("hospitalization_id","recorded_dttm","device_category",name))
    if(nrow(r)) {
      if(name=="fio2_set")r[get(name)>1 & get(name)<=100,(name):=get(name)/100]
      if(name=="peep_set")r <- r[norm(device_category)%in%c("imv","nippv","cpap")]
      if(name=="lpm_set")r <- r[norm(device_category)=="high_flow_nc"]
    }
    bounds <- switch(name,fio2_set=c(.21,1),peep_set=c(0,40),lpm_set=c(0,100),resp_rate_obs=c(1,100))
    specs[[paste0("severity_",name)]] <- list(x=r,t="recorded_dttm",v=name,h=6,b=bounds)
  }
  candidates <- names(specs)
  for(name in candidates) {
    s <- specs[[name]]
    long[,(name):=if(nrow(s$x))prior_severity_value(long,s$x,s$t,s$v,s$h,s$b) else NA_real_]
  }
  p <- read_optional("clif_medication_admin_continuous.parquet",c("hospitalization_id","admin_dttm",
    "med_category","med_dose","med_dose_unit","mar_action_category"))
  dose <- active <- vector("list",3)
  drugs <- c("norepinephrine","epinephrine","vasopressin")
  for(j in seq_along(drugs)) {
    if(!nrow(p)) { dose[[j]] <- active[[j]] <- rep(NA_real_,nrow(long)); next }
    x <- copy(p[norm(med_category)==drugs[j]])
    x[,seconds:=as.numeric(as.POSIXct(admin_dttm,tz="UTC"))]
    x <- x[is.finite(seconds)][order(seconds)]
    x <- x[, .SD[.N],by=.(hospital_block_id,seconds)]
    if(!nrow(x)) {dose[[j]] <- active[[j]] <- rep(0,nrow(long));next}
    x[,observed_seconds:=seconds]
    setkey(x,hospital_block_id,seconds)
    z <- x[long[,.(hospital_block_id,seconds=as.numeric(decision_dttm)-1e-6)],roll=TRUE]
    d <- suppressWarnings(as.numeric(z$med_dose)); action <- norm(z$mar_action_category)
    stopped <- action%in%c("stopped","stop","held","hold","paused","not_given") | (!is.na(d)&d==0)
    a <- ifelse(stopped,0,ifelse(d>0 & action%in%c("given","started","start","rate_change","rate_verify","verify","continued","new_bag","rate_dose_change","rate_dose_verify"),1,NA_real_))
    no_record <- is.na(z$observed_seconds)
    stale <- !no_record & (as.numeric(long$decision_dttm)-z$observed_seconds)>24*3600
    a[no_record] <- 0; a[stale] <- NA_real_
    unit <- gsub("[^a-z]","",tolower(as.character(z$med_dose_unit)))
    converted <- ifelse(unit%in%c("mcgkgmin","ugkgmin"),d,NA_real_)
    converted[a==0 & !is.na(a)] <- 0
    converted[no_record] <- 0; converted[stale] <- NA_real_
    active[[j]] <- a; dose[[j]] <- converted
  }
  long[,severity_catecholamine_active:=pmax(active[[1]],active[[2]])]
  long[,severity_catecholamine_mcg_kg_min:=pmax(dose[[1]],dose[[2]])]
  long[,severity_vasopressin_active:=active[[3]]]
  candidates <- c(candidates,"severity_catecholamine_active","severity_catecholamine_mcg_kg_min","severity_vasopressin_active")
  long[,severity_hours_since_admission:=pmax(0,as.numeric(difftime(index_dttm,admission_dttm,units="hours")))]
  candidates <- c(candidates,"severity_hours_since_admission")
  setorder(long,hospital_block_id,m)
  for(name in c("severity_fio2_set","severity_creatinine")) {
    change <- paste0(name,"_change6h")
    long[,(change):=get(name)-shift(get(name)),by=hospital_block_id]
    candidates <- c(candidates,change)
  }
  decisions <- long$m<=grace_hours/6 & long$m<=long$S & long$m<=long$adherence_end_m
  audit <- rbindlist(lapply(candidates,function(name) long[decisions,
    .(rows=.N,observed=sum(is.finite(get(name))),observed_percent=100*mean(is.finite(get(name)))),by=site][,variable:=name]))
  fwrite(audit,file.path(out,"additional_severity_covariate_coverage.csv"))
  usable <- candidates[vapply(candidates,function(name) {
    x <- long[[name]][decisions]
    mean(is.finite(x))>=.1 && uniqueN(x[is.finite(x)])>1
  },logical(1))]
  fwrite(data.table(variable=candidates,included=candidates%in%usable,
    rule="At least 10% observed untreated decision rows and nonconstant observed values; no future filling"),
    file.path(out,"additional_severity_covariate_selection.csv"))
  list(long=long,variables=usable)
}
