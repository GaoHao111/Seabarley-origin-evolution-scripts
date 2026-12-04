library(admixtools)

# Input PLINK dataset with population IDs in the FAM file.
prefix <- "93SB_MasterCore_ChrandFidRenamed"
f2_dir <- "93SB_f2_dir"

# 1. Calculate and store blocked f2 statistics.
extract_f2(
    prefix,
    f2_dir,
    fst = FALSE,
    afprod = FALSE,
    verbose = TRUE
)

# 2. Load precomputed f2 statistics.
f2_data <- f2_from_precomp(f2_dir)

# 3. Calculate admixture f3 statistics.
# Column order: target population, source 1, source 2.
trios <- read.table(
    "qp3pop_trios.txt",
    header = FALSE,
    stringsAsFactors = FALSE
)

results <- qp3pop(f2_data, as.matrix(trios))

# 4. Save f3 estimates, standard errors, Z-scores and P-values.
write.table(
    results,
    file = "qp3pop_results.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
