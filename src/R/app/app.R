# ---
# jupyter:
#   jupytext:
#     formats: R:percent
#     text_representation:
#       extension: .R
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.7
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% language="R"
#
# install.packages("shiny")
# install.packages("bslib")
#
# install.packages("rhandsontable")
# library(shiny)
# library(bslib)
# library(meta)
# library(metafor)
# library(rhandsontable)
#
# # Load application functions
# source("R/functions/meta_analysis.R")
#
# # Load application modules
# source("R/modules/mod_data.R")
#
# # UI
# ui <- navbarPage(
#     title = "RRshiny",
#
#     theme = bs_theme(
#         version = 5,
#         bootswatch = "flatly"
#     ),
#
#     tabPanel(
#         "Home",
#         h2("RRshiny"),
#         p("Systematic review and meta-analysis workspace")
#     ),
#
#     tabPanel(
#         "Data",
#         mod_data_ui("data")
#     ),
#
#     tabPanel(
#         "Analysis",
#         h3("Analysis settings")
#     ),
#
#     tabPanel(
#         "Subgroups",
#         h3("Subgroup analysis")
#     ),
#
#     tabPanel(
#         "Plots",
#         h3("Forest plots and visualizations")
#     ),
#
#     tabPanel(
#         "Results",
#         h3("Meta-analysis results")
#     ),
#
#     tabPanel(
#         "Export",
#         h3("Export analysis")
#     )
# )
#
# # Server
# server <- function(input, output, session) {
#
#     initial_data <- data.frame(
#         study = character(),
#         subgroup = character(),
#         n1i = numeric(),
#         m1i = numeric(),
#         sd1i = numeric(),
#         n2i = numeric(),
#         m2i = numeric(),
#         sd2i = numeric()
#     )
#
#     data_reactive <- mod_data_server(
#         "data",
#         initial_data
#     )
#
# }
#
# shinyApp(ui, server)
#

# %%
