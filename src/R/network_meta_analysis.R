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
