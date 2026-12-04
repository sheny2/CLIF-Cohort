#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
p<-commandArgs(TRUE)[1]
drugs<-c('dexamethasone','hydrocortisone','prednisone','methylprednisolone','prednisolone')
out<-file.path(p,'aggregate','drug_subgroups');dir.create(out,recursive=TRUE,showWarnings=FALSE)
unlink(file.path(out,c('drug_five_method_results.csv','drug_six_method_results.csv')))
status<-list();five<-six<-list()
for(drug in drugs) {
 d<-file.path(p,'drug_subgroups',drug)
 st<-if(file.exists(file.path(d,'drug_status.csv')))fread(file.path(d,'drug_status.csv')) else data.table(target_drug=drug,status='failed before preflight')
 design_path<-file.path(d,'sensitive','analysis','analysis_design.rds')
 model_ok<-file.exists(design_path) && identical(readRDS(design_path)$confounder_specification,'Analysis_2026_12_2')
 done<-model_ok && file.exists(file.path(d,'aggregate','local_ccw_meta','COMPLETE.txt'))
 if(file.exists(design_path) && !model_ok)st[,status:='stale enhanced model; rerun with December 2 confounders']
 if(done)st[,status:='complete'] else if(st$status=='ready')st[,status:='failed; inspect logs']
 status[[drug]]<-st
 for(kind in c('five','six')) {
  f<-if(kind=='five')file.path(d,'aggregate','analysis','five_method_results.csv') else file.path(d,'aggregate','local_ccw_meta','six_method_results.csv')
  valid <- if(kind=="five")model_ok && file.exists(file.path(d,"aggregate","analysis","COMPLETE.txt")) else done
  if(valid && file.exists(f)) {
   x<-fread(f);x[,target_drug:=drug]
   if(kind=='five')five[[drug]]<-x else six[[drug]]<-x
  }
 }
}
fwrite(rbindlist(status,fill=TRUE),file.path(out,'drug_analysis_status.csv'))
if(length(five))fwrite(rbindlist(five,fill=TRUE),file.path(out,'drug_five_method_results.csv'))
if(length(six))fwrite(rbindlist(six,fill=TRUE),file.path(out,'drug_six_method_results.csv'))
