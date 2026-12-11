#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
f <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub('~+~',' ',f,fixed=TRUE))))
lines <- readLines(file.path(root,'analysis_preparation.R'))
a <- grep('^# User-supplied AHRQ',lines)
b <- grep('^comorbidities <- diagnosis',lines)
stopifnot(length(a)==1L,length(b)==1L,a<b)
codes <- c('I27.20','I28.9','J44.9','E11.9','E11.65','O24.410','O24.419','O24.418',
 'D72.810','Z79.6','D84.11','D47.Z9','D45','I11.0','I50.90','N19','Z99.2','I13.2',
 'C79.51','R57.0',NA,'496','25002','27903','1991','20899','4280','5853')
diagnosis <- data.table(hospital_block_id=seq_along(codes),
 code=toupper(gsub('[^A-Za-z0-9]','',codes)),format=c(rep('ICD10CM',21),rep('ICD9CM',7)))
eval(parse(text=lines[a:(b-1L)]))
flag <- function(raw,v) diagnosis[match(raw,codes),get(v)]
stopifnot(all(flag(c('I27.20','I28.9','J44.9'),'chronic_lung')==1L),
 all(flag(c('E11.9','O24.410','O24.419'),'uncontrolled_diabetes')==1L),
 all(flag(c('E11.65','O24.418'),'uncontrolled_diabetes')==0L),
 flag('D72.810','immunosuppressed')==1L,
 all(flag(c('Z79.6','D84.11'),'immunosuppressed')==0L),
 identical(diagnosis$immunosuppressed,diagnosis$immunosuppressed_dx),
 flag('D47.Z9','hematologic_malignancy')==1L,flag('D45','hematologic_malignancy')==0L,
 flag('I11.0','heart_failure')==1L,flag('I50.90','heart_failure')==0L,
 flag('R57.0','heart_failure')==1L,
 all(flag(c('N19','Z99.2','I13.2'),'chronic_kidney_disease')==1L),
 flag('I13.2','immunosuppressed')==1L,flag('I13.2','heart_failure')==1L,
 flag('C79.51','metastatic_solid_tumor')==1L)
vars <- c('chronic_lung','uncontrolled_diabetes','immunosuppressed','metastatic_solid_tumor','hematologic_malignancy','heart_failure','chronic_kidney_disease')
stopifnot(!anyNA(diagnosis[,..vars]),all(unlist(diagnosis[21,..vars])==0L))
for(i in seq_along(vars))stopifnot(diagnosis[21L+i,get(vars[i])]==1L)
# The actual block aggregation consumes the updated immunosuppressed alias.
end <- which(seq_along(lines)>b & grepl('^cohort <- merge',lines))[1L]
eval(parse(text=lines[b:(end-1L)]))
stopifnot(comorbidities[hospital_block_id==9,immunosuppressed]==1L)
cat('PASS: supplied ICD-10 definitions, exact-match boundaries, obstetric regex, ICD-9 fallbacks, missing codes and model aggregation.\n')
