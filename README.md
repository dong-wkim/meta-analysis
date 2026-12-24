<a href="https://github.com/dong-wkim/systematic_review/blob/master/README.md"><img src="https://img.shields.io/badge/1-Systematic_Review-black?style=for-the-badge"/></a>
<a href="https://github.com/dong-wkim/data_collection/blob/master/README.md"><img src="https://img.shields.io/badge/2-Data_Collection-black?style=for-the-badge" /></a>
<a href="https://github.com/dong-wkim/meta-analysis/blob/master/README.md"><img src="https://img.shields.io/badge/3-Meta_Analysis-black?style=for-the-badge" /></a>
<a href="https://github.com/dong-wkim/manuscript/blob/master/README.md"><img src="https://img.shields.io/badge/4-Manuscript-black?style=for-the-badge" /></a>

```python
%%capture
#!git remote set-url origin git@github.com:dong-wkim/meta-analysis.git
!git add -A;git commit -m "Update";git push
```

# Meta-Analysis


R and Python scripts and functions used for meta-analysis in systematic review and meta-analysis projects.

- [Data preparation](../data_collection/README.md#data-preparation)
- [Meta-analysis](#meta-analysis)
    - [`meta`](#meta)
    - [`metafor`](#metafor)
- [Network meta-analysis](#network-meta-analysis)
    - [Frequentist network meta-analysis](#frequentist-network-meta-analysis)
    - [Bayesian network meta-analysis](#bayesian-network-meta-analysis)



```
./src
├── ./src/__init__.py
├── ./src/python
│   ├── ./src/python/__init__.py
│   ├── ./src/python/meta_analysis.py
│   ├── ./src/python/network_meta_analysis.py
│   └── ./src/python/forest.py
└── ./src/R
    ├── ./src/R/meta_analysis.R
    ├── ./src/R/network_meta_analysis.R
    └── ./src/R/forest.R

```

```python
%%writefile ~/.ipython/profile_default/startup/00.py

# import modules automatically
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from IPython import get_ipython

src = Path("Users/dongwkim/ipython/profile_default/startup/")
get_ipython().run_line_magic("load_ext", "rpy2.ipython")
```

```python
%%writefile ./src/__init__.py
get_ipython().run_line_magic("load_ext", "rpy2.ipython")
```

```python
%%writefile ./src/python/__init__.py
from .network_meta_analysis import network_meta_analysis
from .networkmeta_analysis import networkmeta_analysis
```

## Meta-Analysis


#### `meta`

<!-- #region -->
```R
metagen(TE, seTE, studlab, data = NULL,                 
        subset = NULL,
        sm = "",
        exclude = NULL,
        cluster = NULL,
        rho = 0,
        cycles = NULL,
        weights = NULL,
        weights.common = weights,
        weights.random = weights,
        method.ci = if (missing(df)) "z" else "t",
        level = gs("level"),
        common = gs("common"),
        random = gs("random") | !is.null(tau.preset),
        overall = common | random,
        overall.hetstat = if (is.null(gs("overall.hetstat"))) common | random else
          gs("overall.hetstat"),
        prediction = gs("prediction") | !missing(method.predict),
        method.tau = gs("method.tau"),
        method.tau.ci = gs("method.tau.ci"),
        level.hetstat = gs("level.hetstat"),
        tau.preset = NULL,
        TE.tau = NULL,
        tau.common = gs("tau.common"),
        detail.tau = NULL,
        method.I2 = gs("method.I2"),
        level.ma = gs("level.ma"),
        method.common.ci = gs("method.common.ci"),
        method.random.ci = gs("method.random.ci"),
        adhoc.hakn.ci = gs("adhoc.hakn.ci"),
        level.predict = gs("level.predict"),
        method.predict = gs("method.predict"),
        adhoc.hakn.pi = gs("adhoc.hakn.pi"),
        seed.predict = NULL,
        null.effect,
        method.bias = gs("method.bias"),
        n.e = NULL,
        n.c = NULL,
        pval,
        df,
        lower,
        upper,
        level.ci = 0.95,
        median,
        q1,
        q3,
        min,
        max,
        method.mean = "Luo",
        method.sd = "Shi",
        approx.TE,
        approx.seTE,
        transf = gs("transf") & missing(func.transf),
        backtransf = gs("backtransf") | !missing(func.backtransf),
        func.transf,
        func.backtransf,
        args.transf,
        args.backtransf,
        pscale = 1,
        irscale = 1,
        irunit = "person-years",
        text.common = gs("text.common"),
        text.random = gs("text.random"),
        text.predict = gs("text.predict"),
        text.w.common = gs("text.w.common"),
        text.w.random = gs("text.w.random"),
        title = gs("title"),
        complab = gs("complab"),
        outclab = "",
        label.e = gs("label.e"),
        label.c = gs("label.c"),
        label.left = gs("label.left"),
        label.right = gs("label.right"),
        col.label.left = gs("col.label.left"),
        col.label.right = gs("col.label.right"),
        subgroup,
        subgroup.name = NULL,
        print.subgroup.name = gs("print.subgroup.name"),
        sep.subgroup = gs("sep.subgroup"),
        test.subgroup = gs("test.subgroup"),
        prediction.subgroup = gs("prediction.subgroup"),
        seed.predict.subgroup = NULL,
        byvar = NULL,
        id,
        adhoc.hakn,
        keepdata = gs("keepdata"),
        keeprma = gs("keeprma"),
        warn = gs("warn"),
        warn.deprecated = gs("warn.deprecated"),
        control = NULL
        )
```
<!-- #endregion -->

#### `meta_analysis`

Custom R function for performing random-effects meta-analysis and saving the results as a data frame.

```python
%%writefile ./src/R/meta_analysis.R
library(meta)
meta_analysis <- function(df, sm = "") {
    data_path <- paste0("./data/outcomes/", df, ".csv")
    data <- read.csv(data_path)

    m.gen <- metagen(
        data = data,
        studlab = study,
        TE = yi,
        seTE = sei,
        sm = paste0(sm),
        random = TRUE,
        common = FALSE,
        subgroup = subgroup
    )

    assign(paste0(df, "_pw"), m.gen, envir = .GlobalEnv)

    # Create data frame
    dat <- data.frame(
        "k" = round(m.gen$k.w, 4),
        sm = round(m.gen$TE.random.w, 4),
        "ci.lb" = round(m.gen$lower.random.w, 4),
        "ci.ub" = round(m.gen$upper.random.w, 4),
        "pval" = round(m.gen$pval.random.w, 4),
        "I^2" = round(m.gen$I2.w, 4)
    )

    #write.csv(dat, paste0("./output/tables/pairwise/", df, ".csv"))
    assign(paste0(df, "_dat"), dat, envir = .GlobalEnv)
    print(dat)
}
```

```python
%%writefile ./src/python/meta_analysis.py
from rpy2 import robjects
robjects.r.source("./src/R/meta_analysis.R")
meta_analysis = robjects.globalenv["meta_analysis"]
```

```python
from src.python.meta_analysis import meta_analysis
```

#### `metafor`


## Network Meta-Analysis


### Frequentist Network Meta-Analysis

- [`netmeta()`](#netmeta())
- [`rma.mv()`](#rma.mv())

```python
network_meta_analysis <- function(df, sm, reference = "", backtransf = FALSE) {
    
    data_path <- paste0(root, "../data_collection/data/sheets_for_analysis/oucomes/", df, ".csv")
    data <- read.csv(data_path)
    
    m.netmeta <- netmeta(
        data = data,
        studlab = study,
        TE = TE,
        treat1 = treat1,
        treat2 = treat2,
        seTE = seTE,
        sm = paste0(sm),
        reference.group = paste0(reference),
        random = TRUE,
        common = FALSE,
        sep.trts = " vs. ",
        prediction = TRUE
        )
    
    # results (netmeta, decomp.design, netsplit, netleague, netrank)
    sink(file = paste0("./output/results/netmeta/", df, ".txt"))
    print(m.netmeta)
    sink()

    sink(file = paste0("./output/results/decomp/", df, ".txt"))
    decomp <- decomp.design(m.netmeta)
    print(decomp)
    sink()

    sink(file = paste0("./output/results/netsplit/", df, ".txt"))
    netsplit <- netsplit(m.netmeta)
    print(netsplit)
    sink()

    sink(file = paste0("./output/results/netrank/", df, ".txt"))
    netrank <- netrank(m.netmeta,
                        method = "P-Score",
                        nsim = 10000,
                        small.values = "bad"
                       )
    print(netrank)
    sink()

    order =  c("BPTB", "HT", "QT", "PLT", "AT", "TA")
    seq = order[order %in% m.netmeta$trts]
        
    netleague <- netleague(m.netmeta,
                           bracket = "[",
                           digits = 3,
                           details = TRUE,
                           seq = seq
                           )
    write.csv(netleague$random, paste0("./output/results/netleague/", df, ".csv"))
    
    # plots
    file <- paste0("./output/plots/forest/svg/", df, ".svg")
    svg(file = file, width = 1200, height = 800)
    forest(m.netmeta)
    dev.off()
 
    file <- paste0("./output/plots/forest/png/", df, ".png")
    png(file = file, width = 1200, height = 800)
    forest(m.netmeta)
    dev.off()

    assign(paste0(df), summary(m.netmeta), envir = .GlobalEnv)

    dat <- data.frame(
        "k" = round(m.netmeta$k, 4),
        "TE" = round(m.netmeta$TE.random, 4),
        "seTE" = round(m.netmeta$seTE.random, 4),
        "ci.lb" = round(m.netmeta$lower.random, 4),
        "ci.ub" = round(m.netmeta$upper.random, 4),
        "pval" = round(m.netmeta$pval.random, 4)
    )
    
    write.csv(dat, paste0("./output/tables/network/", df, ".csv"))
    assign(paste0(df, "_dat"), dat, envir = .GlobalEnv)
    assign(paste0(df, "_league"), netleague, envir = .GlobalEnv)
    assign(paste0(df, "_rank"), netrank, envir = .GlobalEnv)
#    print(summary(m.netmeta))
#    print(netleague)
}
```

<!-- #region -->
```R

netmeta(TE,         
        seTE,
        treat1,
        treat2,
        studlab,
        data = NULL,
        subset = NULL,
        correlated,
        sm,
        level = gs("level"),
        level.ma = gs("level.ma"),
        common = gs("common"),
        random = gs("random") | !is.null(tau.preset),
        prediction = gs("prediction"),
        level.predict = gs("level.predict"),
        reference.group,
        baseline.reference = gs("baseline.reference"),
        small.values = gs("small.values"),
        all.treatments = gs("all.treatments"),
        seq = gs("seq"),
        method.tau = gs("method.tau.netmeta"),
        tau.preset = NULL,
        method.random.ci = "classic",
        tol.multiarm = gs("tol.multiarm"),
        tol.multiarm.se = gs("tol.multiarm.se"),
        details.chkmultiarm = gs("details.chkmultiarm"),
        sep.trts = gs("sep.trts"),
        nchar.trts = gs("nchar.trts"),
        nchar.studlab = gs("nchar.studlab"),
        n1 = NULL,
        n2 = NULL,
        event1 = NULL,
        event2 = NULL,
        incr = NULL,
        mean1 = NULL,
        mean2 = NULL,
        sd1 = NULL,
        sd2 = NULL,
        time1 = NULL,
        time2 = NULL,
        overall.hetstat = gs("overall.hetstat"),
        backtransf = gs("backtransf"),
        title = gs("title"),
        keepdata = gs("keepdata"),
        keeprma = gs("keeprma"),
        control = NULL,
        warn = gs("warn"),
        warn.deprecated = gs("warn.deprecated"),
        nchar = nchar.trts
        )

```
<!-- #endregion -->

```python
%load_ext rpy2.ipython
```

```R
library(netmeta)
#?netmeta()
```

<!-- #region -->
```R

rma.mv(yi, V, W, mods, data, slab, subset,
       random, 
       struct="CS", 
       intercept=TRUE, 
       method="REML",
       test="z", 
       dfs="residual", 
       level=95, btt,
       R, 
       Rscale="cor", 
       sigma2, 
       tau2, 
       rho, 
       gamma2, 
       phi,
       cvvc=FALSE, sparse=FALSE, verbose=FALSE, digits, control
      )

```
<!-- #endregion -->

```python
dataset = pd.read_csv("./data/sheets_for_analysis.csv", encoding = "utf-8", index_col = False)
dataframes = {}
for outcome in outcomes:
    data = dataset[dataset["outcome"] == outcome]
    data.to_excel(f"./data/{outcome}.xlsx")
    globals()[outcome] = data

    for subgroup in subgroups:
        df = data[data["subgroup"] == subgroup]
        import os
        os.makedirs(f"./data/{subgroup}/", exist_ok = True)
        df.to_excel(f"./data/{subgroup}/{outcome}.xlsx")
        globals()[f"{outcome}_{subgroup.lower()}"] = df
```

```R

continuous <- c("ikdc_subjective", "lysholm", "tegner", "instrumented_laxity")
dichotomous <- c("pivot_shift_1",
                 "pivot_shift_2", 
                 "lachman_1", 
                 "lachman_2", 
                 "graft_failure")

lapply(continuous, sm = "SMD", dmeta)
lapply(dichotomous, sm = "OR", dmeta)
```

```python
%%writefile ./src/R/network_meta_analysis.R
library(netmeta)
network_meta_analysis <- function(df, sm, reference = "", backtransf = FALSE) {
    
    data_path <- paste0("../data_collection/data/sheets_for_analysis/outcomes/", df, ".csv")
    data <- read.csv(data_path)
      
    m.netmeta <- netmeta(
        data = data,
        studlab = study,
        TE = yi,
        treat1 = treat1,
        treat2 = treat2,
        seTE = sei,
        sm = paste0(sm),
        reference.group = paste0(reference),
        random = TRUE,
        common = FALSE,
        sep.trts = " vs. ",
        prediction = TRUE
        )

    subgroups <-  c("BPTB", "HT", "QT", "PLT", "AT", "TA")
    #TE <-  c("TE.BPTB", "TE.HT", "TE.QT", "TE.PLT", "TE.AT", "TE.TA")
    #seTE <-  c("seTE.BPTB", "seTE.HT", "seTE.QT", "seTE.PLT", "seTE.AT", "seTE.TA")
        
    subgroups <- subgroups[
        subgroups %in% rownames(data)]

    data <- data.frame(
        "k" = round(m.netmeta$k, 4),
        "TE" = round(m.netmeta$TE.random, 4),
        "seTE" = round(m.netmeta$seTE.random, 4)
    )
    print(data)
    write.csv(data, paste0("./output/", df, ".csv")) 
}
```

```python
%%writefile ./src/python/network_meta_analysis.py
from rpy2 import robjects
robjects.r.source("./src/R/network_meta_analysis.R")
network_meta_analysis = robjects.globalenv["network_meta_analysis"]
```

```R

source("./src/R/network_meta_analysis.R")

continuous <- c("ikdc_subjective", "lysholm", "tegner", "instrumented_laxity")
dichotomous <- c("pivot_shift_1",
                 "pivot_shift_2", 
                 "lachman_1", 
                 "lachman_2", 
                 "graft_failure")

lapply(continuous, sm = "SMD", network_meta_analysis)
lapply(dichotomous, sm = "OR", network_meta_analysis)
```

```python
# lattice forest plot 

data = pd.read_csv("./data.csv", index_col = False)
data["subgroup"] = data["control"] + " vs. " + data["experimental"]
#data = data.drop(columns = ["control", "experimental"])
data.to_csv("./data.csv", index = False)
```

```python
%%writefile ./src/R/netmeta.R
%%R
library(netmeta)

dnetmeta <- function(df, sm, reference = "", backtransf = FALSE) {
    
    data_path <- paste0("./data/outcomes/", df, ".csv")
    data <- read.csv(data_path)
    
    m.netmeta <- netmeta(
        data = data,
        studlab = study,
        TE = yi,
        treat1 = treat1,
        treat2 = treat2,
        seTE = sei,
        sm = paste0(sm),
        reference.group = paste0(reference),
        random = TRUE,
        common = FALSE,
        sep.trts = " vs. ",
        prediction = TRUE
        )

    
    # results (netmeta, decomp.design, netsplit, netleague, netrank)
    dir.create("./output/results/netmeta/", recursive = TRUE)
    sink(file = paste0("./output/results/netmeta/", df, ".txt"))
    print(m.netmeta)
    sink()

    dir.create("./output/results/decomp/", recursive = TRUE)
    sink(file = paste0("./output/results/decomp/", df, ".txt"))
    decomp <- decomp.design(m.netmeta)
    print(decomp)
    sink()

    dir.create("./output/results/netsplit/", recursive = TRUE)
    sink(file = paste0("./output/results/netsplit/", df, ".txt"))
    netsplit <- netsplit(m.netmeta)
    print(netsplit)
    sink()
    
    dir.create("./output/results/netrank/", recursive = TRUE)
    sink(file = paste0("./output/results/netrank/", df, ".txt"))
    netrank <- netrank(m.netmeta,
                        method = "P-Score",
                        nsim = 10000,
                        small.values = "bad"
                       )
    print(netrank)
    sink()
    
    order =  c("BPTB", "HT", "QT", "PLT", "AT", "TA")
    seq = order[order %in% m.netmeta$trts]
        
    netleague <- netleague(m.netmeta,
                           bracket = "[",
                           digits = 3,
                           details = TRUE,
                           seq = seq
                           )
    #write.csv(netleague$random, paste0("./results/netleague/", df, ".csv"))
    
    # plots
    file <- paste0("./plots/netmeta", df, ".svg")
    svg(file = file, width = 1200, height = 800)
    forest(m.netmeta)
    dev.off()
    
    file <- paste0("./plots/netmeta", df, ".png")
    png(file = file, width = 1200, height = 800)
    forest(m.netmeta)
    dev.off()
    
    assign(paste0(df), summary(m.netmeta), envir = .GlobalEnv)
    
    dat <- data.frame(
        "k" = round(m.netmeta$k, 4),
        "TE" = round(m.netmeta$TE.random, 4),
        "seTE" = round(m.netmeta$seTE.random, 4),
        "ci.lb" = round(m.netmeta$lower.random, 4),
        "ci.ub" = round(m.netmeta$upper.random, 4),
        "pval" = round(m.netmeta$pval.random, 4)
    )
    
    write.csv(dat, paste0("./output/results/", df, ".csv"))
    #assign(paste0(df, "_dat"), dat, envir = .GlobalEnv)
    #assign(paste0(df, "_league"), netleague, envir = .GlobalEnv)
    #assign(paste0(df, "_rank"), netrank, envir = .GlobalEnv)
    #    print(summary(m.netmeta))
    #    print(netleague)
}
```

```python
lapply(
```

```python
from src import R
```

```python
%load_ext rpy2.ipython
```

```R

data <- function(directory, dataset, method) {
    data <- read.csv(paste0(directory, dataset, ".csv"))
    dir.create(paste0(directory, "input"), showWarnings = FALSE)
    write.csv(data, paste0(directory, "input/", dataset, ".csv"))
    data <- escalc(measure = paste0(method), data = data, 
                   n1i = n1i, n2i = n2i, 
                   #m1i = y1i, sd1i = sd1i, m2i = y2i, sd2i = sd2i,
                   yi = yi, sei = sei,
                   #ai = ai, bi = bi, ci = ci, di = di
                  )
    print(summary(data))
    dir.create(paste0(directory, "output"), showWarnings = FALSE)
    write.csv(data, paste0(directory, "output/", dataset, ".csv"))
}
```

```R

data("./data/outcomes/", "ikdc_subjective", "SMD")
```

### Lattice forest plots

Custom R function for creating summary forest plots, where all results of meta-analysis or network meta-analysis are combined into one or two figures instead of individual forest plots for each outcome. Useful if there are more figures than the journal allows in the manuscript.


#### Single-arm lattice forest plot

```R
data <- read.csv("./data/arms/single-arm/single_arm.csv")
# continuous data type
data <- escalc(measure = paste0(method), data = data, 
               n1i = n1i, n2i = n2i, 
               m1i = y1i, sd1i = sd1i, m2i = y2i, sd2i = sd2i,
               #ai = ai, bi = bi, ci = ci, di = di
               #yi = yi, sei = sei,
              )
#write.csv(data, "./data/arms/single-arm/single_arm.csv")
```

#### Two-arm lattice forest plot

```R

two_arm <- read.csv("../data_collection/data/reformatted/reformatted.csv")
write.csv(two_arm, "./data/arms/two-arm/two_arm.csv")
```

```R
library(metafor)
var <- "continuous"
method <- "SMD"
data <- read.csv(paste0("./data/data_type/", var, ".csv"))
data <- escalc(measure = paste0(method), data = data, 
               #n1i = n1i, n2i = n2i, 
               #m1i = y1i, sd1i = sd1i, m2i = y2i, sd2i = sd2i,
               yi = yi, sei = sei,
               #ai = ai, bi = bi, ci = ci, di = di
              )

#data <- summary(data)
study <- unique(data$study)

data$study <- factor(
    data$study,
    levels = c("BPTB vs. HT", "BPTB vs. QT", "BPTB vs. PLT", "BPTB vs. AT", "BPTB vs. TA",
               "HT vs. QT", "HT vs. PLT", "HT vs. AT", "HT vs. TA",
               "QT vs. PLT", "QT vs. AT", "QT vs. TA",
               "PLT vs. AT", "PLT vs. TA",
               "AT vs. TA"
              )
)

data$subgroup <- factor(
    data$subgroup,
    levels = c("ikdc_subjective", "lysholm", "tegner", "instrumented_laxity")
)

data <- data[order(data$subgroup, data$study), ]
data$ci.lb <- data$yi - qnorm(0.975) * data$sei
data$ci.ub <- data$yi + qnorm(0.975) * data$sei
print(data)

res <- rma(yi, vi, data = data, slab = as.character(study))
print(res)
```

```R
library(metafor)
dforest <- function(var, method) {
    data <- read.csv(paste0("./data/data_type/", var, ".csv"))
    data <- escalc(measure = paste0(method), data = data, 
                   n1i = n1i, n2i = n2i, 
                   #m1i = y1i, sd1i = sd1i, m2i = y2i, sd2i = sd2i,
                   yi = yi, sei = sei,
                   #ai = ai, bi = bi, ci = ci, di = di
                  )
    
    study <- unique(data$study)
    
    data$study <- factor(
        data$study,
        levels = c("BPTB vs. HT", "BPTB vs. QT", "BPTB vs. PLT", "BPTB vs. AT", "BPTB vs. TA",
                   "HT vs. QT", "HT vs. PLT", "HT vs. AT", "HT vs. TA",
                   "QT vs. PLT", "QT vs. AT", "QT vs. TA",
                   "PLT vs. AT", "PLT vs. TA",
                   "AT vs. TA"
                  )
    )
    
    data$subgroup <- factor(
        data$subgroup,
        levels = c("ikdc_subjective", "lysholm", "tegner", "instrumented_laxity")
    )
    
    data <- data[order(data$subgroup, data$study), ]
    subgroups <- c("ikdc_subjective", "lysholm", "tegner", "instrumented_laxity")
    k <- numeric(length(subgroups))
    rows <- c()
    labels <- c()
    results <- c()
    
    for (i in seq_along(subgroups)) {
        k[i] <- sum(data$subgroup == subgroups[i])
        start <- 3 + (sum(k[1:i]) - k[i]) + (4 * (i - 1))
        end <- 2 + sum(k[1:i]) + (4 * (i - 1))
        rows <- c(rows, start:end)
        labels <- c(labels, end + 1.2)
        results <- c(results, start - 1.8)
        
    }
    
    res <- rma(yi, vi, data = data, slab = study)
    reg <- rma(data = data, yi, vi, mods = ~ subgroup)
    
    efac_value <- c(0.4, 0.4, 0.3)
    
    height = (res$k + 13)/4
    
    ylim <- c(-3, rows[length(rows)] + 4)
    alim <- c(min(data$ci.lb), max(data$ci.ub))
    xlim <- c(alim[1]-1.65*diff(alim),alim[1]+1.65*diff(alim))
    
    mlabfun <- function(text, x) {
        list(bquote(paste(.(text),
                          italic("\u03c4"^2), " = ", .(fmtx(x$tau2, digits=2)) , ", ",
                          italic(I)^2, " = ", .(fmtx(x$I2, digits=1)), "%, ", 
                          italic(p),.(fmtp(x$QEp, digits=3, add0=TRUE, sep=TRUE, equal=TRUE))
        )))
      }
      
    svg(file = paste0("./plots/", var, ".svg"), width = 9, height = height)
    op <- par(xpd=TRUE)
    forest(res,
           cex = 0.75,
           top = 2,
           alim = alim, 
           fonts = "Arial",
           header = "Outcomes and comparison groups",
           shade = "zebra",
           xlab = "",
           addpred = TRUE,
           rows = rows,
           ylim = ylim,
           xlim = xlim,
           efac = efac_value,      
           plim = c(0.8, 1.2, 0.85),
           ilab = cbind(res$ni,
                        formatC(res$yi, format = "f", digits = 3),
                        formatC(res$sdi, format = "f", digits = 3)
                       ),
           #ilab.xpos = ilab.xpos,
           #ilab.pos = 2,
           refline = 0,
           mlab = mlabfun("RE Model for All Studies: ", res),
    )
    
    #subgroups <- gsub("_", " ", subgroups)
    #subgroups <- tools::toTitleCase(subgroups)

    text(xlim[1], labels, pos=4, subgroups, cex = 0.8, font =2)
    
    for (i in seq_along(subgroups)) {
        addpoly(rma(data = data, yi, vi, subset = data$subgroup == subgroups[i]), 
        row = results[i], 
        mlab=mlabfun("RE Model for Subgroup: ", rma(data = data, yi, vi, subset = data$subgroup == subgroups[i])), cex=0.75, addpred=TRUE, efac=efac_value)
    }

    text(xlim[1], -2.2, pos=4, cex=0.75, bquote(paste("Test for Subgroup Differences: ",
                                                      italic(Q)[M], " = ", .(fmtx(reg$QM, digits=2)),
                                                      ", df = ", .(reg$p - 1), ", ",
                                                      italic(p),.(fmtp(reg$QMp, digits = 3, add0 = TRUE, sep=TRUE, equal = TRUE)))))

    par(op)
    dev.off()
}
```

```R
dforest("continuous", "SMD")
```

```R
# custom forest plots for network meta-analysis for continuous outcomes 

dforest("ikdc_subjective", "SMD")
dforest("lysholm", "SMD")
dforest("tegner", "SMD")
dforest("instrumented_laxity", "SMD")
```

```python

# custom forest plots for network meta-analysis for dichotomous outcomes 

dforest("pivot_shift_1", "OR")
dforest("pivot_shift_2", "OR")
dforest("lachman_1", "OR")
dforest("lachman_2", "OR")
dforest("graft_failure", "OR")
```

```python

```
