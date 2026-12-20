from rpy2 import robjects
robjects.r.source("./src/R/network_meta_analysis.R")
network_meta_analysis = robjects.globalenv["network_meta_analysis"]
