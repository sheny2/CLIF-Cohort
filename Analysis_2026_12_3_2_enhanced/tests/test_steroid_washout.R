#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", f, fixed=TRUE))))
source(file.path(root, "steroid_washout_helpers.R"))
t0 <- as.POSIXct("2024-01-03", tz="UTC")
blocks <- data.table(hospital_block_id=paste0("b",1:8), patient_id=paste0("p",1:8),
                     respiratory_failure_start=t0)
ids <- data.table(hospitalization_id=paste0("prior",1:8),patient_id=paste0("p",1:8))
med <- data.table(hospitalization_id=ids$hospitalization_id,
 admin_dttm=t0+c(-48*3600,-48*3600-1,0,-1,-1,-1,-1,-1),
 med_group=c(rep("steroid",7),"antibiotic"),
 med_route_category=c(rep("iv",4),"enteral","inhaled","iv","iv"),
 mar_action_category=c(rep("given",6),"not_given","given"))
# Administrations are in previous admissions, not the selected blocks.
x <- flag_prior_systemic_steroids(blocks,med,ids)
stopifnot(identical(x$prior_systemic_steroid_48h,c(1L,0L,0L,1L,1L,0L,0L,0L)),
 identical(flag_prior_systemic_steroids(blocks,med[0],ids)$prior_systemic_steroid_48h,rep(0L,8)))
cat("PASS: 48-hour boundary, time-zero boundary, prior admissions, any systemic drug/dose, given-only routes, empty history.\n")
