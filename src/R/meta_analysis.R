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
