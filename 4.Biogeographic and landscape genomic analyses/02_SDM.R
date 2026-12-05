# Evaluate SDM predictions from ten bootstrap replicates.
# Dependencies: terra and ecospat.
# Run from the section directory: Rscript 02_SDM.R
# Use the original single-layer suitability rasters (0-1) and test predictions.

library(terra)
library(ecospat)

setwd("SDM")
terraOptions(memfrac = 0.6, tempdir = tempdir())

results <- data.frame(
    Replicate = 0:9,
    CBI = NA_real_,
    MAE_presence = NA_real_,
    MAE_mixed = NA_real_
)

for (i in 0:9) {
    prefix <- paste0("Seabarley_", i)
    r_map <- rast(paste0(prefix, ".asc"))
    pts_data <- read.csv(paste0(prefix, "_samplePredictions.csv"),
                         check.names = FALSE)

    # Retain test presence records only; X and Y must match the raster CRS.
    stopifnot(nlyr(r_map) == 1,
              all(c("Test or train", "X", "Y") %in% names(pts_data)))
    test_data <- pts_data[which(pts_data[["Test or train"]] == "test"), ]
    test_coords <- as.matrix(test_data[, c("X", "Y")])
    stopifnot(nrow(test_coords) > 0, all(is.finite(test_coords)))

    # Extract suitability values, excluding missing raster cells.
    pred_pres <- terra::extract(r_map, test_coords)[, 1]
    pred_pres <- pred_pres[!is.na(pred_pres)]
    stopifnot(length(pred_pres) > 0,
              all(is.finite(pred_pres) & pred_pres >= 0 & pred_pres <= 1))

    # Continuous Boyce Index using the full suitability raster.
    boyce_eval <- ecospat.boyce(fit = r_map, obs = pred_pres,
                               nclass = 0, PEplot = FALSE)
    results$CBI[i + 1] <- boyce_eval$cor

    # Mean absolute error for test presences (target = 1).
    results$MAE_presence[i + 1] <- mean(1 - pred_pres)

    # Mixed presence-background MAE (background target = 0).
    set.seed(42 + i)
    pred_bg <- spatSample(r_map, size = 10000, method = "random",
                          na.rm = TRUE, xy = FALSE)[, 1]
    stopifnot(length(pred_bg) > 0,
              all(is.finite(pred_bg) & pred_bg >= 0 & pred_bg <= 1))
    pred_all <- c(pred_pres, pred_bg)
    actual_all <- c(rep(1, length(pred_pres)), rep(0, length(pred_bg)))
    results$MAE_mixed[i + 1] <- mean(abs(actual_all - pred_all))

    # Release memory and temporary files before the next replicate.
    rm(r_map, pts_data, test_data, test_coords, pred_pres, pred_bg,
       pred_all, actual_all, boyce_eval)
    gc(verbose = FALSE)
    terra::tmpFiles(remove = TRUE)
}

# Save replicate-level results and mean/SD across the ten runs.
write.csv(results, "SDM_evaluation_results.csv", row.names = FALSE)
metrics <- results[, c("CBI", "MAE_presence", "MAE_mixed")]
summary_results <- data.frame(
    Metric = names(metrics),
    Mean = vapply(metrics, mean, numeric(1)),
    SD = vapply(metrics, sd, numeric(1))
)
write.csv(summary_results, "SDM_evaluation_summary.csv", row.names = FALSE)
print(summary_results, row.names = FALSE)
