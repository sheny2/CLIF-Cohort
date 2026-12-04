suppressPackageStartupMessages({library(data.table);library(arrow)})
f <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", f, fixed=TRUE))))
source(file.path(root,"severity_confounder_helpers.R"))
t0<-as.POSIXct('2024-01-01',tz='UTC')
d<-tempfile('pressor_test_',tmpdir='/private/tmp');dir.create(d)
write_parquet(data.table(hospitalization_id='h',lab_collect_dttm=t0-3600,lab_category='lactate',lab_value_numeric=2),file.path(d,'clif_labs.parquet'))
write_parquet(data.table(hospitalization_id='h',admin_dttm=t0+c(-1,7,9)*3600,med_category='norepinephrine',med_dose=c(.1,0,.2),med_dose_unit=c('mcg/kg/min','mcg/kg/min','mcg/min'),mar_action_category=c('given','stopped','given')),file.path(d,'clif_medication_admin_continuous.parquet'))
crosswalk<-data.table(hospitalization_id='h',hospital_block_id='b')
map_blocks<-function(x)merge(x,crosswalk,by='hospitalization_id')
g<-data.table(hospital_block_id='b',site='A',index_dttm=t0,admission_dttm=t0-3600,decision_dttm=t0+c(0,6,12)*3600,m=1:3,S=5,adherence_end_m=112)
c<-data.table(hospital_block_id='b')
x<-add_severity_confounders(g,c,d,map_blocks,d,24)$long
stopifnot(identical(x$severity_catecholamine_active,c(1,1,1)),is.na(x$severity_catecholamine_mcg_kg_min[3]),identical(x$severity_catecholamine_mcg_kg_min[1:2],c(.1,.1)))
g[3,decision_dttm:=t0+8*3600]
x<-add_severity_confounders(g,c,d,map_blocks,d,24)$long
stopifnot(x$severity_catecholamine_active[3]==0,x$severity_catecholamine_mcg_kg_min[3]==0)
cat('PASS: latest pressor stop overrides prior positive dose; unknown units remain missing; active status retained\n')

g <- data.table(hospital_block_id=c("a","a","b"),decision_dttm=t0+c(0,6,6)*3600)
x <- data.table(hospital_block_id=c("a","a","a","b"),t=t0+c(-1,0,7,5)*3600,v=c(10,20,999,40))
stopifnot(identical(prior_severity_value(g,x,"t","v",12,c(0,1000)),c(10,20,40)))
cat("PASS: future/simultaneous measurements excluded; patient histories isolated\n")
