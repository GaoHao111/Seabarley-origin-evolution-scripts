# Genotype-environment association using redundancy analysis (RDA).
# Run from the section 4 directory. Use the original PLINK RAW and Excel files.
library(data.table)
library(readxl)
library(vegan)
library(ggplot2)
library(ggrepel)

setwd("GEA")

# 1. Match genotype and climate data by sample ID.
snp_raw <- fread("genotype_matrix.raw")
env_data <- read_excel("G2andM2.2SelectedDistribution_ClimateDataAll.xlsx")
snp_ids <- as.character(snp_raw$IID)
env_ids <- as.character(env_data$Output)
stopifnot(!anyNA(snp_ids), !anyNA(env_ids),
          !anyDuplicated(snp_ids), !anyDuplicated(env_ids))
common_ids <- intersect(snp_ids, env_ids)
stopifnot(length(common_ids) == 28)

snp_matrix <- as.matrix(snp_raw[, 7:ncol(snp_raw), with = FALSE])
rownames(snp_matrix) <- snp_ids
env_matrix <- as.matrix(env_data[, paste0("Bio", 1:19)])
rownames(env_matrix) <- env_ids
snp_matrix <- snp_matrix[common_ids, , drop = FALSE]
env_matrix <- env_matrix[common_ids, , drop = FALSE]
stopifnot(is.numeric(snp_matrix), is.numeric(env_matrix),
          all(is.finite(env_matrix)))

# 2. Standardize climate variables and retain four environmental PCs.
env_scaled <- scale(env_matrix)
stopifnot(all(is.finite(env_scaled)))
pca_result <- prcomp(env_scaled, center = FALSE, scale. = FALSE)
n_pc <- 4
summary_pca <- summary(pca_result)
print(summary_pca$importance)
env_pca_scores <- pca_result$x[, 1:n_pc, drop = FALSE]
colnames(env_pca_scores) <- paste0("EnvPC", 1:n_pc)
write.csv(pca_result$rotation[, 1:n_pc], "Environmental_PCA_loadings.csv")

pdf("Environmental_PCA_screeplot.pdf")
screeplot(pca_result, type = "lines", main = "Environmental PCA")
abline(h = 1, col = "red", lty = 2)
dev.off()

# 3. Impute missing genotypes by SNP means and standardize each SNP.
snp_matrix_imputed <- apply(snp_matrix, 2, function(x) {
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    x
})
rownames(snp_matrix_imputed) <- rownames(snp_matrix)
snp_scaled <- scale(snp_matrix_imputed)
# Stop rather than silently remove monomorphic or entirely missing SNPs.
stopifnot(all(is.finite(snp_scaled)))

rda_result <- rda(snp_scaled ~ ., data = as.data.frame(env_pca_scores),
                  scale = FALSE)

# 4. Sequential term tests and the overall model permutation test.
# Keep the original seed for the term tests.
set.seed(123)
rda_anova_terms <- anova(rda_result, permutations = 999, by = "terms")
set.seed(123)
rda_anova_global <- anova(rda_result, permutations = 999)
print(rda_anova_terms)
print(rda_anova_global)

r2 <- RsquareAdj(rda_result)
global_p <- rda_anova_global$`Pr(>F)`[1]
pc1_p <- rda_anova_terms["EnvPC1", "Pr(>F)"]
write.csv(as.data.frame(rda_anova_terms), "RDA_term_tests.csv")
write.csv(as.data.frame(rda_anova_global), "RDA_global_test.csv")
write.csv(data.frame(R2 = r2$r.squared, Adjusted_R2 = r2$adj.r.squared,
                     Global_P = global_p, EnvPC1_P = pc1_p),
          "RDA_model_summary.csv", row.names = FALSE)

# 5. Prepare site scores and environmental arrows.
site_scores <- scores(rda_result, display = "sites", choices = 1:2)
env_arrows <- scores(rda_result, display = "bp", choices = 1:2)
# Original sample order: first 21 M2.2, then 7 G2.
# Verify these assignments against the original sample metadata.
stopifnot(identical(rownames(site_scores), common_ids))
plot_sites <- data.frame(RDA1 = site_scores[, 1], RDA2 = site_scores[, 2],
                         Sample = rownames(site_scores),
                         Group = rep(c("M2.2 (n=21)", "G2 (n=7)"), c(21, 7)))
write.csv(plot_sites, "RDA_site_scores.csv", row.names = FALSE)
plot_env <- data.frame(RDA1 = env_arrows[, 1], RDA2 = env_arrows[, 2],
                       Variable = rownames(env_arrows))
multiplier <- 0.75 * max(abs(plot_sites[, 1:2])) / max(abs(plot_env[, 1:2]))
plot_env[, 1:2] <- plot_env[, 1:2] * multiplier

# Axis percentages relative to total genetic variance.
axis_pct <- 100 * eigenvals(rda_result, model = "constrained")[1:2] /
    sum(eigenvals(rda_result))
group_colors <- c("M2.2 (n=21)" = "#e87070", "G2 (n=7)" = "#299d8f")
group_shapes <- c("M2.2 (n=21)" = 19, "G2 (n=7)" = 17)

# 6. Plot the RDA biplot using the original visual settings.
rda_plot <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey88", linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey88", linewidth = 0.25) +
    geom_point(data = plot_sites,
               aes(RDA1, RDA2, color = Group, shape = Group, fill = Group),
               size = 4.5, stroke = 0.8, alpha = 0.85) +
    geom_segment(data = plot_env, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = grid::arrow(length = grid::unit(0.2, "cm"), type = "closed"),
                 color = "#555555", linewidth = 0.6, alpha = 0.8) +
    geom_text_repel(data = plot_env, aes(RDA1 * 1.08, RDA2 * 1.08, label = Variable),
                    color = "#333333", size = 3.8, fontface = "bold",
                    segment.size = 0.2, segment.color = "grey70",
                    box.padding = 0.35, point.padding = 0.3) +
    labs(x = sprintf("RDA1 (%.1f%%)", axis_pct[1]),
         y = sprintf("RDA2 (%.1f%%)", axis_pct[2]),
         title = "RDA: Genetic Variation vs Environmental Gradients",
         subtitle = sprintf("EnvPC1 (P=%.3f) | Adj-R²=%.3f", pc1_p, r2$adj.r.squared),
         color = "Population", shape = "Population", fill = "Population") +
    scale_color_manual(values = group_colors) +
    scale_shape_manual(values = group_shapes) +
    scale_fill_manual(values = group_colors) +
    theme_bw(base_size = 12) +
    theme(panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(color = "grey30", linewidth = 0.6),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 14,
                                    margin = margin(b = 8)),
          plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40",
                                       margin = margin(b = 12)),
          axis.title = element_text(face = "bold", size = 11),
          axis.text = element_text(size = 10, color = "grey30"),
          legend.position = "right",
          legend.title = element_text(face = "bold", size = 10),
          legend.text = element_text(size = 9),
          legend.key = element_rect(fill = "white", color = NA),
          legend.key.size = grid::unit(0.5, "cm"),
          legend.box.spacing = grid::unit(0.3, "cm"),
          aspect.ratio = 1, plot.margin = margin(12, 12, 12, 12)) +
    coord_fixed(ratio = 1, clip = "off")

ggsave("RDA_Biplot_Final.pdf", rda_plot, width = 8.5, height = 7,
       device = cairo_pdf)
