library(admixtools)
library(tidyverse)
library(igraph)
library(future)

# Load the blocked f2 statistics from the qp3pop analysis.
set.seed(20260707)
f2_data <- f2_from_precomp("93SB_f2_dir")

# 1. Define the eight candidate graphs (parent, child).

# Mod1: G4SubA sister to M2subgr1; no admixture.
mod1 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',         'G_anc', 'G4SubB',
    'M_anc', 'M2subgr2',   'M_anc', 'M2subgr1_anc',
    'M2subgr1_anc', 'M2subgr1',
    'M2subgr1_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod2: G4SubA sister to M2subgr2; no admixture.
mod2 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',         'G_anc', 'G4SubB',
    'M_anc', 'M2subgr1',   'M_anc', 'M2subgr2_anc',
    'M2subgr2_anc', 'M2subgr2',
    'M2subgr2_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod3: G4SubA branches before the M2 subgroup split.
mod3 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',         'G_anc', 'G4SubB',
    'M_anc', 'G4SubA',     'M_anc', 'M2_core',
    'M2_core', 'M2subgr1',
    'M2_core', 'M2subgr2'
), ncol = 2, byrow = TRUE)

# Mod4: G4SubA receives ancestry from both M2 subgroups.
mod4 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',         'G_anc', 'G4SubB',
    'M_anc', 'M2subgr2_anc', 'M_anc', 'M2subgr1_anc',
    'M2subgr1_anc', 'M2subgr1',
    'M2subgr2_anc', 'M2subgr2',
    'M2subgr1_anc', 'G4SubA_anc',
    'M2subgr2_anc', 'G4SubA_anc',
    'G4SubA_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod5: G4SubA receives ancestry from M2subgr1 and G2 lineages.
mod5 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2_anc',
    'G2_anc', 'G2',        'G_anc', 'G4SubB',
    'M_anc', 'M2subgr2',   'M_anc', 'M2subgr1_anc',
    'M2subgr1_anc', 'M2subgr1',
    'M2subgr1_anc', 'G4SubA_anc',
    'G2_anc', 'G4SubA_anc',
    'G4SubA_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod6: G4SubA receives ancestry from M2subgr1 and G4SubB lineages.
mod6 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',
    'G_anc', 'G4SubB_anc', 'G4SubB_anc', 'G4SubB',
    'M_anc', 'M2subgr2',   'M_anc', 'M2subgr1_anc',
    'M2subgr1_anc', 'M2subgr1',
    'M2subgr1_anc', 'G4SubA_anc',
    'G4SubB_anc', 'G4SubA_anc',
    'G4SubA_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod7: G4SubA receives ancestry from M2subgr2 and G2 lineages.
mod7 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2_anc',
    'G2_anc', 'G2',        'G_anc', 'G4SubB',
    'M_anc', 'M2subgr1',   'M_anc', 'M2subgr2_anc',
    'M2subgr2_anc', 'M2subgr2',
    'M2subgr2_anc', 'G4SubA_anc',
    'G2_anc', 'G4SubA_anc',
    'G4SubA_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

# Mod8: M2subgr1, M2subgr2 and G4SubA share a multifurcation.
mod8 <- matrix(c(
    'R', 'G_anc',          'R', 'M_anc',
    'G_anc', 'G2',         'G_anc', 'G4SubB',
    'M_anc', 'M2subgr2_anc', 'M2subgr2_anc', 'M2subgr1',
    'M2subgr2_anc', 'M2subgr2',
    'M2subgr2_anc', 'G4SubA'
), ncol = 2, byrow = TRUE)

models_list <- list(
    Mod1_Target_SubA_from_M1 = mod1,
    Mod2_Alt_SubA_from_M2 = mod2,
    Mod3_Alt_SubA_from_BasalM = mod3,
    Mod4_Admix_M1_Intro_M2 = mod4,
    Mod5_Admix_M1_Intro_G2 = mod5,
    Mod6_Admix_Subgenome_Crosstalk = mod6,
    Mod7_Control_M2_Intro_G2 = mod7,
    Mod8_Alt_M2_Basal_M1 = mod8
)

# 2. Fit candidate graphs and summarize model fit.
fits <- lapply(models_list, function(edges) {
    qpgraph(f2_data, edges, return_fstats = TRUE)
})

results_df <- imap_dfr(fits, function(fit, model_name) {
    # Report the quartet with the largest absolute f4 residual Z-score.
    fstats <- fit$f4
    worst_quartet <- NA_character_
    if (!is.null(fstats) && all(c("z", paste0("pop", 1:4)) %in% names(fstats))) {
        valid <- which(is.finite(fstats$z))
        if (length(valid) > 0) {
            i <- valid[which.max(abs(fstats$z[valid]))]
            worst_quartet <- paste(unlist(fstats[i, paste0("pop", 1:4)]),
                                   collapse = ",")
        }
    }
    tibble(Model = model_name,
           Score = fit$score,
           Worst_Z = fit$worst_residual,
           Worst_f4_Pair = worst_quartet)
})

final_table <- results_df %>% arrange(Score) %>%
    mutate(Score = round(Score, 3), Worst_Z = round(Worst_Z, 3))
write_csv(final_table, "Table_S1_qpGraph_8Models_Evaluation.csv")
saveRDS(fits, "qpGraph_8Models_fits.rds")

# 3. Plot the original candidate topologies and their fit statistics.
pdf("Fig_S1_All_8_Models.pdf", width = 8, height = 8)
for (model_name in names(models_list)) {
    stats <- results_df %>% filter(Model == model_name)
    title_str <- sprintf("%s\nScore: %.1f | Worst Z: %.2f",
                         model_name, stats$Score, stats$Worst_Z)
    print(plot_graph(models_list[[model_name]], title = title_str))
}
dev.off()

# 4. Explore alternative graphs starting from Mod5.
# Retain the original search call for reproducibility.
# initgraph specifies a starting graph, not fixed topology constraints.
mod5_igraph <- edges_to_igraph(mod5)
plan(multisession, workers = 16)
search_res <- find_graphs(
    data = f2_data,
    outpop = NULL,
    initgraph = mod5_igraph,
    numadmix = 2,
    stop_gen = 2000,
    stop_gen2 = 30
)
plan(sequential)
saveRDS(search_res, "Data_Mod5_FullSearch.rds")

# 5. Refit the lowest-scoring returned graph and check its admixture count.
sorted_res <- search_res %>% arrange(score)
best_edges <- sorted_res$edges[[1]]
best_graph <- if (inherits(best_edges, "igraph")) {
    best_edges
} else {
    edges_to_igraph(best_edges)
}
n_admix <- numadmix(best_graph)
best_fit <- qpgraph(f2_data, best_edges, return_fstats = TRUE)

if (n_admix != 2) {
    warning("The best returned graph does not contain two admixture events.")
}

comparison <- tibble(
    Model = c("Mod5", "Best_Mod5_initialized_search"),
    Admixture_events = c(1, n_admix),
    Score = c(fits[["Mod5_Admix_M1_Intro_G2"]]$score, best_fit$score),
    Worst_Z = c(fits[["Mod5_Admix_M1_Intro_G2"]]$worst_residual,
                best_fit$worst_residual)
)
write_csv(comparison, "qpGraph_Mod5_search_comparison.csv")
write_tsv(best_fit$edges, "qpGraph_best_model_edges.tsv")
saveRDS(best_fit, "qpGraph_best_model_fit.rds")

# Plot the refitted graph, including estimated edge weights.
plot_title <- sprintf("Mod5-initialized search (%d admixture events)\nScore: %.2f | Worst Z: %.2f",
                      n_admix, best_fit$score, best_fit$worst_residual)
pdf("Fig_Mod5_Search_Best_Model.pdf", width = 8, height = 8)
print(plot_graph(best_fit$edges, title = plot_title))
dev.off()

# Record software versions for reproducibility.
writeLines(capture.output(sessionInfo()), "qpGraph_sessionInfo.txt")
