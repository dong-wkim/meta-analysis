from rpy2 import robjects
robjects.r.source("./src/R/meta_analysis.R")
meta_analysis = robjects.globalenv["meta_analysis"]
