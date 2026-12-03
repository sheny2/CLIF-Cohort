# Single source of analytic screening and categorical respiratory support rules.
# Bounds are inclusive, intentionally broad, and are analytic exclusions rather
# than assertions that every excluded extreme is a verified source-data error.
measurement_rules <- function() data.table::data.table(
 variable=c("temperature","spo2","map_value","wbc","glucose","albumin",
            "platelet","bilirubin","creatinine","gcs","fio2","sf_ratio","nonresp_sofa_proxy"),
 lower=c(30,70,0,0,0,0,0,0,0,3,.21,70,0),
 upper=c(45,100,250,500,2000,15,2000,80,30,15,1,462,17),
 unit=c("C","percent","mmHg","10^3/uL","mg/dL","g/dL","10^3/uL","mg/dL","mg/dL",
        "3-15","fraction","percent / fraction","proxy points"),
 action="Outside range becomes missing BEFORE temporal selection; never delete a patient solely for one invalid record",
 additional_rule=c(rep("",10),"Convert 21-100 percent form to fraction before screening",
                   "Only construct when the selected SpO2 is <=97%; never cap saturation", "Requires all five proxy components"))

screen_measurements <- function(x, variable) {
 z <- suppressWarnings(as.numeric(x))
 if(variable=="fio2") z[is.finite(z)&z>=21&z<=100] <- z[is.finite(z)&z>=21&z<=100]/100
 rule <- measurement_rules(); v <- variable; rule <- rule[rule$variable==v]
 if(nrow(rule)) z[!is.finite(z)|z<rule$lower|z>rule$upper] <- NA_real_
 else z[!is.finite(z)] <- NA_real_
 z
}
SUPPORT_LEVELS <- c("room_air","conventional_oxygen","hfno","nippv_cpap","imv")
map_support <- function(x) {
 x <- gsub("[^a-z0-9]+","_",tolower(trimws(as.character(x))))
 data.table::fcase(x=="room_air","room_air",
  x %in% c("nasal_cannula","face_mask","trach_collar"),"conventional_oxygen",
  x=="high_flow_nc","hfno", x %in% c("nippv","cpap"),"nippv_cpap",
  x=="imv","imv",default=NA_character_)
}

fill_adjacent_measurements <- function(answer,x,grid,variable,tau,aggregate_dir,sensitive_dir) {
 answer
}
