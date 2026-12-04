library(tidyverse)

# Load the processed k-mer pair frequencies from the 31-mer analysis.
data <- read.table("FastK/trial_run_masked_errors_smu.txt", header = TRUE)

# Calculate total coverage and normalized minor k-mer coverage.
plot_data <- data %>%
    mutate(
        total_coverage = covA + covB,
        minor_allele_freq = pmin(covA, covB) / total_coverage
    ) %>%
    filter(total_coverage > 0, total_coverage <= 400,
           minor_allele_freq <= 0.5)

# Common plot theme.
plot_theme <- theme_minimal(base_size = 12) +
    theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40"),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black"),
        plot.background = element_rect(fill = "white", color = NA)
    )

# 1. Distribution of total k-mer pair coverage (A + B).
p1 <- ggplot(plot_data, aes(x = total_coverage, weight = freq)) +
    geom_histogram(binwidth = 5, fill = "#2E86AB", alpha = 0.7, color = NA) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(xlim = c(0, 400)) +
    labs(x = "Total k-mer pair coverage (A + B)", y = "Frequency",
         title = "Distribution of Total k-mer Coverage",
         subtitle = "LOESS smoothing of weighted bin counts") +
    plot_theme

# Fit LOESS to the weighted histogram counts, not to individual rows.
bins1 <- ggplot_build(p1)$data[[1]]
p1 <- p1 + geom_smooth(
    data = bins1, aes(x = x, y = count), inherit.aes = FALSE,
    method = "loess", formula = y ~ x, span = 0.3, se = FALSE,
    color = "#0A2463", linewidth = 1.2
)

print(p1)
ggsave("FastK/total_coverage_distribution.png", p1,
       width = 8, height = 6, dpi = 300, bg = "white")

# 2. Distribution of normalized minor k-mer coverage, B / (A + B).
# Include observations at 0.5 in the final bin.
p2 <- ggplot(plot_data, aes(x = minor_allele_freq, weight = freq)) +
    geom_histogram(breaks = seq(0, 0.5, by = 0.01),
                   fill = "#F4A261", alpha = 0.7, color = NA) +
    scale_x_continuous(breaks = seq(0, 0.5, by = 0.1), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(xlim = c(0, 0.5)) +
    labs(x = "Normalized minor k-mer coverage: B / (A + B)", y = "Frequency",
         title = "Distribution of Normalized Minor k-mer Coverage",
         subtitle = "LOESS smoothing of weighted bin counts") +
    plot_theme

bins2 <- ggplot_build(p2)$data[[1]]
p2 <- p2 + geom_smooth(
    data = bins2, aes(x = x, y = count), inherit.aes = FALSE,
    method = "loess", formula = y ~ x, span = 0.3, se = FALSE,
    color = "#E76F51", linewidth = 1.2
)

print(p2)
ggsave("FastK/minor_allele_frequency_distribution.png", p2,
       width = 8, height = 6, dpi = 300, bg = "white")
