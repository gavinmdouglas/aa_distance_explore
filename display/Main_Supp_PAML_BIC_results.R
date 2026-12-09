rm(list = ls(all.names = TRUE))

library(ggplot2)
library(ggbeeswarm)
library(cowplot)

# This package is needed to get italicized genera names as facet labels:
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

sem_stats <- function(x) c(n = length(x), mean = mean(x), sem = sd(x) / sqrt(length(x)))

subset_11_20$dBIC <- NA

for (lineage in unique(subset_11_20$lineage)) {
  for (subsample in unique(subset_11_20$subsample_num)) {
    subset_indices <- which(subset_11_20$lineage == lineage & subset_11_20$subsample_num == subsample)
    min_bic <- min(subset_11_20$BIC[subset_indices], na.rm = TRUE)
    subset_11_20$dBIC[subset_indices] <- subset_11_20$BIC[subset_indices] - min_bic
  }
}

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

colour_y_labels <- function(in_df) {
  levels_order <- levels(in_df$distance_type)
  groups <- clean_to_group[levels_order, 'Grouping']
  in_df$group <- clean_to_group[as.character(in_df$distance_type), 'Grouping']
  in_df$group <- factor(in_df$group, levels = names(group_colours))
  return(in_df)
}

subset_11_20 <- factors_and_sort_by_mean_rank(subset_11_20)
subset_11_20 <- colour_y_labels(subset_11_20)

y_colours_11_20 <- group_colours[clean_to_group[levels(subset_11_20$distance_type), 'Grouping']]

# Plot supplementary plot with subsamples 1-10 for focal categories.
subset_subset_11_20_dBIC_plot <- ggplot(data=subset_11_20, aes(x = dBIC, y = distance_type)) +
  geom_quasirandom(aes(colour = group), size=0.8, orientation='y') +
  geom_boxplot(aes(colour = group), alpha=0.5, outlier.shape = NA) +
  facet_wrap(~lineage, nrow = 1, scales = "free_x") +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.y = element_text(colour = y_colours_11_20)) +
  xlab('ΔBIC to best fitting model') +
  ylab('Amino acid distance basis for model')


strep <- subset_11_20[subset_11_20$lineage == "*Streptococcus*", ]
strep$subsample_num_str <- paste("*Streptococcus*", "alignment", as.character(strep$subsample_num))

strep_bic_breakdown <- ggplot(strep, aes(x = BIC, y = distance_type)) +
  geom_point(aes(colour = group), size = 2) +
  facet_wrap(~ subsample_num_str, scales = "free_x", nrow=2) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.x = element_text(size=6, angle = 45, hjust = 1),
        axis.text.y = element_text(colour = y_colours_11_20),
        legend.position = "bottom") +
  xlab('Bayesian Information Criterion') +
  ylab('Amino acid distance basis for model') +
  guides(colour = guide_legend(nrow = 2))


dros <- subset_11_20[subset_11_20$lineage == "*Drosophila*", ]
dros$subsample_num_str <- paste("*Drosophila*", "alignment", as.character(dros$subsample_num))

dros_bic_breakdown <- ggplot(dros, aes(x = BIC, y = distance_type)) +
                            geom_point(aes(colour = group), size = 2) +
                            facet_wrap(~ subsample_num_str, scales = "free_x", nrow=2) +
                              theme_bw() +
                              scale_colour_manual(values = group_colours, name = "Measure grouping") +
                              theme(strip.background = element_blank(),
                                    strip.text = element_markdown(),
                                    axis.text.x = element_text(size=6, angle = 45, hjust = 1),
                                    axis.text.y = element_text(colour = y_colours_11_20),
                                    legend.position = "bottom") +
                              xlab('Bayesian Information Criterion') +
                              ylab('Amino acid distance basis for model') +
  guides(colour = guide_legend(nrow = 2))

mammal <- subset_11_20[subset_11_20$lineage == "Mammal", ]
mammal$subsample_num_str <- paste("Mammal", "alignment", as.character(mammal$subsample_num))

mammal_bic_breakdown <- ggplot(mammal, aes(x = BIC, y = distance_type)) +
  geom_point(aes(colour = group), size = 2) +
  facet_wrap(~ subsample_num_str, scales = "free_x", nrow=2) +
  theme_bw() +
  scale_colour_manual(values = group_colours, name = "Measure grouping") +
  theme(strip.background = element_blank(),
        strip.text = element_markdown(),
        axis.text.x = element_text(size=6, angle = 45, hjust = 1),
        axis.text.y = element_text(colour = y_colours_11_20),
        legend.position = "bottom") +
  xlab('Bayesian Information Criterion') +
  ylab('Amino acid distance basis for model') +
  guides(colour = guide_legend(nrow = 2))


# Write out plots.
ggsave(plot = subset_subset_11_20_dBIC_plot,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_dBIC_subsample11-20.pdf',
       width = 8, height = 6, device = cairo_pdf)

ggsave(plot = strep_bic_breakdown,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_Strep_BIC_subsample11-20.pdf',
       width = 10, height = 10, useDingbats = FALSE)

ggsave(plot = dros_bic_breakdown,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_Dros_BIC_subsample11-20.pdf',
       width = 10, height = 10, useDingbats = FALSE)

ggsave(plot = mammal_bic_breakdown,
       filename = '~/OneDrive/research/aa_distance/aa_distance_ms/display/Supp_Mammal_BIC_subsample11-20.pdf',
       width = 10, height = 10, useDingbats = FALSE)
