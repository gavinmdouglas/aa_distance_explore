rm(list = ls(all.names = TRUE))

library(ComplexHeatmap)
library(cowplot)
library(ggplot2)
library(ggrepel)
library(ggtext)

by_aa_scaled <- read.table('/Users/gavin/OneDrive/research/aa_distance/aa_distance_zenodo/aa_metrics/codon_exchangeabilities_prepped_scaled.tsv.gz',
                           sep = '\t', header = TRUE, stringsAsFactors = FALSE, row.names = 1, check.names = FALSE)

by_aa_scaled <- by_aa_scaled[-which(rownames(by_aa_scaled) == "DEX"), ]
   
clean_to_group <- read.table('~/OneDrive/research/aa_distance/aa_distance_zenodo/aa_metrics/metrics_raw_to_clean.tsv.gz',
                             sep = '\t', header = TRUE, stringsAsFactors = FALSE, row.names = 2)

row_labels <- rownames(by_aa_scaled)

row_group <- clean_to_group[rownames(by_aa_scaled), 'Grouping']

group_colours <- c("Physicochemical/structural" = "black",
                   "Experimental"              = "#0072B2",
                   #"Deep learning"             = "#CC79A7",
                   "Substitution-based"        = "#009E73",
                   "Radical vs. conservative"  = "#D55E00")
label_colours <- group_colours[row_group]

raw_heatmap <- ComplexHeatmap::Heatmap(matrix = as.matrix(by_aa_scaled),
                                       cluster_rows = TRUE,
                                       cluster_columns = TRUE,
                                       clustering_method_rows = 'complete',
                                       clustering_method_columns = 'complete',
                                       clustering_distance_rows = 'euclidean',
                                       clustering_distance_columns = 'euclidean',
                                       column_names_rot = 45,
                                       row_labels = row_labels,
                                       column_names_gp = gpar(fontsize = 11.5),
                                       row_names_gp = gpar(col = label_colours),
                                       name = 'Scaled mean\nexchangeabilities')

group_legend <- Legend(
  labels = names(group_colours),
  title = "Measure grouping",
  type = "points",
  pch = NA,
  background = "white",
  border = NA,
  grid_width = unit(0, "mm"),
  labels_gp = gpar(col = group_colours)
)

heatmap_row <- plot_grid(grid.grabExpr(draw(raw_heatmap,
                                            padding = unit(c(2, 20, 2, 2), "mm"),
                                            merge_legend = TRUE,
                                            annotation_legend_list = list(group_legend),
                                            heatmap_legend_side = "right",
                                            annotation_legend_side = "right")),
                         labels = 'a')

# Also plot the mean and SD in AA exchageability.

by_aa_scaled_ranks <- t(apply(by_aa_scaled, 1, rank))

aa_summary <- data.frame(aa = colnames(by_aa_scaled),
                         mean = colMeans(by_aa_scaled),
                         median = apply(by_aa_scaled, 2, median),
                         mad = apply(by_aa_scaled, 2, mad))

                        # sd = apply(by_aa_scaled, 2, sd),
                      #   sd_rank = apply(by_aa_scaled_ranks, 2, sd))
aa_summary$label <- gsub(".*\\((.*)\\)", "\\1", aa_summary$aa)

aa_median_vs_mad_plot <- ggplot(aa_summary, aes(x = median, y = mad, label = label)) +
  geom_point(size = 1, colour="cornflowerblue") +
  geom_text_repel(size = 4) +
  theme_bw() +
  labs(x = "Median scaled exchangeability",
       y = "Median absolute deviation\nin scaled exchangeability") +
  theme(panel.grid = element_blank()) +
  ylim(c(0.25, 1.25)) +
  xlim(c(-2, 1))


# Also compute PCA.
pca_workflow <- function(in_scaled_matrix) {
  
  PCA_metrics <- prcomp(in_scaled_matrix, center = TRUE, scale. = FALSE)
  eigenvalues <- PCA_metrics$sdev ** 2
  percent_explained <- sprintf('%.1f', eigenvalues / sum(eigenvalues) * 100)
  
  pca_df <- as.data.frame(PCA_metrics$x)
  pca_df$label <- rownames(PCA_metrics$x)
  pca_df$group <- clean_to_group[rownames(pca_df), 'Grouping']
  
  PC1_vs_PC2 <- ggplot(pca_df, aes(x = PC1, y = PC2, label = label, colour=group)) +
    geom_point(size = 1.0) +
    geom_text_repel(box.padding = 0.5,
                    point.padding = 0.3,
                    min.segment.length = 0,
                    force = 3,
                    force_pull = 0.1,
                    segment.color = "grey90",
                    segment.alpha = 0.8,
                    max.overlaps = Inf,
                    size = 3) +
    theme_bw() +
    scale_colour_manual(values = group_colours, guide = "none") +
    labs(x = paste0("PC1 (", percent_explained[1], '%)'),
         y = paste0("PC2 (", percent_explained[2], '%)')) +
    theme(plot.margin = margin(1, 1, 1, 1, "cm"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())
  
  loadings_df <- as.data.frame(PCA_metrics$rotation[, 1:2])
  loadings_df$aa <- gsub(".*\\((.*)\\)", "\\1", rownames(loadings_df))
  
  loadings_plot <- ggplot(loadings_df, aes(x = PC1, y = PC2, label = aa)) +
    geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2),
                 arrow = arrow(length = unit(0.2, "cm")), colour = "steelblue") +
    geom_text_repel(force = 3, size = 3, box.padding = 0.4, max.overlaps = Inf, segment.color = NA) +
    theme_bw() +
    labs(x = paste0("PC1 loadings (", percent_explained[1], "%)"),
         y = paste0("PC2 loadings (", percent_explained[2], "%)")) +
    theme(panel.grid = element_blank(),
          plot.margin = margin(1, 1, 1, 1, "cm"))
  
  percent_explained <- (eigenvalues / sum(eigenvalues)) * 100
  
  return(list(PCs=PC1_vs_PC2, loadings=loadings_plot, percent_explained=percent_explained))
}

# First, calculate full PCA with all measures tested.
PC1_vs_PC2_full_out <- pca_workflow(by_aa_scaled)


broken_stick <- numeric()
for (i in 1:19) {
  val <- 0
  for (j in i:19) {
    val <- val + (1 / j)
  }
  
  broken_stick <- c(broken_stick, val)
}
broken_stick <- broken_stick / sum(broken_stick)
broken_stick <- broken_stick * 100

scree_df <- data.frame(PC = 1:19,
                       observed = PC1_vs_PC2_full_out$percent_explained[1:19],
                       broken_stick = broken_stick)

# Get confidence intervals for broken stick approach.
bs_sims <- replicate(100000, sort(diff(c(0, sort(runif(18)), 1)), decreasing = TRUE)) * 100
scree_df$bs_lower <- apply(bs_sims, 1, quantile, 0.025)
scree_df$bs_upper <- apply(bs_sims, 1, quantile, 0.975)

scree_plot <- ggplot(scree_df, aes(x = PC)) +
  geom_col(aes(y = observed, fill = "Observed")) +
  geom_errorbar(aes(ymin = bs_lower, ymax = bs_upper, colour = "Broken-stick expectation\n(mean and 95% range)"), width = 0.3) +
  geom_point(aes(y = broken_stick, colour = "Broken-stick expectation\n(mean and 95% range)"), shape = 1, size = 1.5) +
  scale_fill_manual(values = "cornflowerblue", name = NULL) +
  scale_colour_manual(values = "black", name = NULL) +
  scale_x_continuous(breaks = 1:19) +
  theme_bw() +
  labs(x = "Principal component", y = "Variance explained (%)") +
  theme(panel.grid = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.65, 0.7),
        legend.background = element_blank(),
        legend.spacing.y = unit(0, "pt")) +
  expand_limits(y = 0)


bottom_row <- plot_grid(aa_median_vs_mad_plot, scree_plot,
                        nrow=1, labels=c('b', 'c'))

combined_plot <- plot_grid(heatmap_row,
                           bottom_row,
                           nrow=2, rel_heights = c(2, 1))

ggsave(plot = combined_plot,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Main_Figure1_measure_similarity.pdf',
       dpi = 600,
       width = 11.5,
       height = 13)


# Also write out supplementary PCA plots.
supp_pca_plot <- plot_grid(PC1_vs_PC2_full_out$PCs, PC1_vs_PC2_full_out$loadings,
                           labels = c('a', 'b'), nrow=2)
ggsave(plot = supp_pca_plot,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_measure_PCA.pdf',
       dpi = 600,
       width = 7,
       height = 14)
