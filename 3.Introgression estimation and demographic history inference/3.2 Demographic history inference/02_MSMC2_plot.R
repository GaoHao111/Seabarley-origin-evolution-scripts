# Scale MSMC2 estimates using the mutation rate and generation time.
mu <- 6.5e-9
gen <- 0.5
outdir <- "msmc2_results"

years <- function(x) x$left_time_boundary / mu * gen
Ne <- function(x) 1 / (2 * mu * x$lambda)
RCCR <- function(x) 2 * x$lambda_01 / (x$lambda_00 + x$lambda_11)


# 1. Historical effective population size.

M2subgr1Dat <- read.table(
    file.path(outdir, "within_pop1_M2subgr1.final.txt"),
    header = TRUE
)

M2subgr2Dat <- read.table(
    file.path(outdir, "within_pop2_M2subgr2.final.txt"),
    header = TRUE
)

G2Dat <- read.table(
    file.path(outdir, "within_pop3_G2.final.txt"),
    header = TRUE
)

pdf(file.path(outdir, "MSMC2_Ne.pdf"), width = 7, height = 5)

plot(years(G2Dat), Ne(G2Dat),
     log = "x", ylim = c(0, 100000),
     type = "n",
     xlab = "Years ago",
     ylab = "Effective population size")

lines(years(M2subgr1Dat), Ne(M2subgr1Dat),
      type = "s", col = "red")

lines(years(M2subgr2Dat), Ne(M2subgr2Dat),
      type = "s", col = "blue")

lines(years(G2Dat), Ne(G2Dat),
      type = "s", col = "yellow")

legend("topright",
       legend = c("M2.1", "M2.2", "G2"),
       col = c("red", "blue", "yellow"),
       lty = 1, bty = "n")

dev.off()


# 2. Relative cross-coalescence rate (RCCR).

crossPop12Dat <- read.table(
    file.path(outdir, "combined_pop1_pop2.final.txt"),
    header = TRUE
)

crossPop13Dat <- read.table(
    file.path(outdir, "combined_pop1_pop3.final.txt"),
    header = TRUE
)

crossPop23Dat <- read.table(
    file.path(outdir, "combined_pop2_pop3.final.txt"),
    header = TRUE
)

pdf(file.path(outdir, "MSMC2_RCCR.pdf"), width = 7, height = 5)

plot(years(crossPop13Dat), RCCR(crossPop13Dat),
     xlim = c(1000, 500000), ylim = c(0, 1),
     type = "n",
     xlab = "Years ago",
     ylab = "Relative cross-coalescence rate")

lines(years(crossPop12Dat), RCCR(crossPop12Dat),
      type = "s", lty = 1)

lines(years(crossPop13Dat), RCCR(crossPop13Dat),
      type = "s", lty = 2)

lines(years(crossPop23Dat), RCCR(crossPop23Dat),
      type = "s", lty = 3)

legend("bottomright",
       legend = c("M2.1 vs M2.2",
                  "M2.1 vs G2",
                  "M2.2 vs G2"),
       lty = 1:3, bty = "n")

dev.off()
