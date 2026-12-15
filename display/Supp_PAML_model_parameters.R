rm(list = ls(all.names = TRUE))

# Code to make supplementary plots of parameter distributions from the PAML models.
# Focus only on replicates 11-20 to include DEX as well.
library(ggplot2)
library(ggbeeswarm)
library(cowplot)

# This package is needed to get italicized genera names as facet labels.
library(ggtext) 

clean_to_group <- read.table('~/OneDrive/research/aa_distance/aa_distance_zenodo/aa_metrics/metrics_raw_to_clean.tsv.gz',
                             sep = '\t', header = TRUE, stringsAsFactors = FALSE, row.names = 2)

clean_to_group["Standard M0", 'Grouping'] <- 'No amino acid distance'
group_colours <- c("Physicochemical/structural" = "black",
                   "Experimental"              = "#0072B2",
                   "Substitution-based"        = "#009E73",
                   "Radical vs. conservative"  = "#D55E00",
                   "No amino acid distance" = "grey50")

subset_11_20 <- read.table("/Users/gavin/OneDrive/research/aa_distance/aa_distance_zenodo/PAML_workflow/focal_out_subsamples11_20.tsv.gz",
                            header=TRUE, sep="\t", stringsAsFactors = FALSE)
subset_11_20[subset_11_20$distance_type == "Standard M0 (no AAdist)", 'distance_type'] <- "Standard M0"

subset_11_20$omega_manual <- subset_11_20$tree_length_dN / subset_11_20$tree_length_dS

# Sanity check that M0 omega values are near-identical.
# all.equal(subset_11_20$omega[subset_11_20$distance_type == "Standard M0"], subset_11_20$omega_manual[subset_11_20$distance_type == "Standard M0"])

# Set factors of distance metrics by mean rank, and set lineage factors.
factors_and_sort_by_mean_rank <- function(in_df) {
  dist_means <- aggregate(Model_rank ~ distance_type, data=in_df, FUN=mean)
  dist_means <- dist_means[order(dist_means$Model_rank, decreasing = TRUE), ]
  in_df$distance_type <- factor(in_df$distance_type, levels = dist_means$distance_type)
  
  # Italicize genera names.
  in_df$lineage <- gsub("Drosophila", "*Drosophila*", in_df$lineage)
  in_df$lineage <- gsub("Streptococcus", "*Streptococcus*", in_df$lineage)
  in_df$lineage <- factor(in_df$lineage, levels=c("*Streptococcus*", "*Drosophila*", "Mammal"))
  
  return(in_df)
}

subset_11_20 <- factors_and_sort_by_mean_rank(subset_11_20)

colour_y_labels <- function(in_df) {
  levels_order <- levels(in_df$distance_type)
  groups <- clean_to_group[levels_order, 'Grouping']
  in_df$group <- clean_to_group[as.character(in_df$distance_type), 'Grouping']
  in_df$group <- factor(in_df$group, levels = names(group_colours))
  return(in_df)
}

M0_param <- subset_11_20[subset_11_20$distance_type == "Standard M0 (no AAdist)", ]
subset_11_20_noM0 <- droplevels(subset_11_20[subset_11_20$distance_type != "Standard M0", ])
subset_11_20_noM0 <- colour_y_labels(subset_11_20_noM0)
y_colours_11_20_noM0 <- group_colours[clean_to_group[levels(subset_11_20_noM0$distance_type), 'Grouping']]

# Plot supplementary plot with subsamples 11-20 for focal categories.
subset_11_20_a_plot <- ggplot(data=subset_11_20_noM0, aes(x = a, y = distance_type)) +
  geom_quasirandom(aes(colour = group), size=0.8, orientation='y') +
  geom_boxplot(aes(colour = group), alpha=0.5, outlier.shape = NA) +
  facet_wrap(~lineage, nrow = 1) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.y = element_text(colour = y_colours_11_20_noM0)) +
  xlab('a parameter in aaDist model') +
  ylab('Amino acid distance basis for model')

subset_11_20_b_plot <- ggplot(data=subset_11_20_noM0, aes(x = b, y = distance_type)) +
  geom_quasirandom(aes(colour = group), size=0.8, orientation='y') +
  geom_boxplot(aes(colour = group), alpha=0.5, outlier.shape = NA) +
  facet_wrap(~lineage, nrow = 1) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.y = element_text(colour = y_colours_11_20_noM0)) +
  xlab('b parameter in aaDist model') +
  ylab('Amino acid distance basis for model')


subset_11_20 <- colour_y_labels(subset_11_20)
y_colours_11_20 <- group_colours[clean_to_group[levels(subset_11_20$distance_type), 'Grouping']]

subset_11_20_kappa_plot <- ggplot(data=subset_11_20, aes(x = kappa, y = distance_type)) +
  geom_quasirandom(aes(colour = group), size=0.8, orientation='y') +
  geom_boxplot(aes(colour = group), alpha=0.5, outlier.shape = NA) +
  facet_wrap(~lineage, nrow = 1) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.y = element_text(colour = y_colours_11_20)) +
  xlab('κ (transition/transversion rate ratio)') +
  ylab('Amino acid distance basis for model')

subset_11_20_omega_plot <- ggplot(data=subset_11_20, aes(x = omega_manual, y = distance_type)) +
  geom_quasirandom(aes(colour = group), size=0.8, orientation='y') +
  geom_boxplot(aes(colour = group), alpha=0.5, outlier.shape = NA) +
  facet_wrap(~lineage, nrow = 1) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.y = element_text(colour = y_colours_11_20)) +
  xlab('ω (non-synonymous/synonymous substitution rate)') +
  ylab('Amino acid distance basis for model')




subset_11_20_a_b_plot <- plot_grid(subset_11_20_a_plot,
                                   subset_11_20_b_plot,
                                   labels=c('a', 'b'),
                                   nrow=2)

subset_11_20_kappa_omega_plot <- plot_grid(subset_11_20_kappa_plot,
                                           subset_11_20_omega_plot,
                                           labels=c('a', 'b'),
                                           nrow=2)

ggsave(plot = subset_11_20_a_b_plot,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_a_and_b_distributions.pdf',
       device=cairo_pdf,
       width = 8, height = 10)

ggsave(plot = subset_11_20_kappa_omega_plot,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_kappa_and_omega_distributions.pdf',
       device=cairo_pdf,
       width = 8, height = 10)
