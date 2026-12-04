#!/usr/bin/env Rscript
# Validate a completed synthetic support-subgroup run against its parent cohort.
suppressPackageStartupMessages({library(arrow);library(data.table)})
a<-commandArgs(TRUE)
if(length(a)!=2L)stop('Supply parent RUN_ROOT and completed support_subgroups directory')
parent<-as.data.table(read_parquet(file.path(a[1],'sensitive','cohort','adult_pneumonia_cohort.parquet')))
ids<-character()
for(g in c('imv','nippv','high_flow_nc')) {
 p<-file.path(a[2],g)
 x<-as.data.table(read_parquet(file.path(p,'sensitive','analysis','pneumonia_ccw_cohort.parquet')))
 d<-readRDS(file.path(p,'sensitive','analysis','analysis_design.rds'))
 stopifnot(setequal(x$hospital_block_id,parent[respiratory_support_category==g,hospital_block_id]),
   identical(d$support_subgroup,g),identical(d$target_drug,'all'),
   file.exists(file.path(p,'aggregate','analysis','additional_severity_covariate_selection.csv')),
   file.exists(file.path(p,'aggregate','local_ccw_meta','COMPLETE.txt')))
 ids<-c(ids,as.character(x$hospital_block_id))
}
stopifnot(!anyDuplicated(ids),setequal(ids,as.character(parent$hospital_block_id)))
five<-fread(file.path(a[2],'subgroup_five_method_results.csv'))
six<-fread(file.path(a[2],'subgroup_six_method_results.csv'))
stopifnot(nrow(five)==15,nrow(six)==18,
 all(five[,uniqueN(method_key),by=support_subgroup]$V1==5),
 file.exists(file.path(a[2],'subgroup_diagnostic_summary.csv')),
 file.exists(file.path(a[2],'subgroup_ccw_rd_forest.png')))
cat('PASS: exact parent-cohort partition, three combined-drug subgroup fits, enhanced audits, combined tables and RD forest\n')
