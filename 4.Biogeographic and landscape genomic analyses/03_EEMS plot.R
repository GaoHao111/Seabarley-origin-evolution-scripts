# Visualize EEMS results using rEEMSplots v0.0.2.
# Install rEEMSplots from https://github.com/dipetkov/eems/tree/master/plotting
library(rEEMSplots)

setwd("EEMS")
eems_results <- "Results/75SeaBarley_Geno0.05QualityControl_ChrRenamed"

eems.plots(
    mcmcpath = eems_results,
    plotpath = "75SB-output-PDFs",
    longlat = TRUE,
    out.png = FALSE,
    add.demes = TRUE,
    col.demes = "red",
    pch.demes = 5,
    min.cex.demes = 0.5,
    max.cex.demes = 1.5
)
