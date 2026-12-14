#!/usr/bin/env Rscript
# Compatibility entry point: use the current multi-candidate NCO panel.
a <- commandArgs(TRUE)
f <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
p <- dirname(normalizePath(gsub("~+~"," ",f,fixed=TRUE)))
status <- system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(p,"09_historical_nco_panel.R")),vapply(a,shQuote,character(1))))
quit(status=status)
