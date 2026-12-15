rm(list = ls(all.names = TRUE))

subset_11_20 <- read.table("/Users/gavin/OneDrive/research/aa_distance/aa_distance_zenodo/PAML_workflow/focal_out_subsamples11_20.tsv.gz",
                           header=TRUE, sep="\t", stringsAsFactors = FALSE)

subsamples <- unique(subset_11_20$subsample_num)
lineages <- unique(subset_11_20$lineage)

LRT_raw <- list()

for (subsample_i in subsamples) {
  for (lineage in lineages) {
    sub_df <- subset_11_20[subset_11_20$subsample_num == subsample_i & subset_11_20$lineage == lineage, ]
    M0_row <- sub_df[sub_df$distance_type == "Standard M0 (no AAdist)", ]
    if (nrow(M0_row) != 1) { stop("ERROR") }
    sub_df <- sub_df[-grep("M0", sub_df$distance_type), ]
    sub_df$LRT_statistic <- -2 * (M0_row$lnL - sub_df$lnL)
    sub_df$LRT_p <-  pchisq(sub_df$LRT_statistic, df = 1, lower.tail = FALSE)
    LRT_raw[[paste(lineage, subsample_i)]] <- sub_df
  }
}

LRT_all_combined <- do.call(rbind, LRT_raw)
LRT_all_combined$BH <- p.adjust(LRT_all_combined$LRT_p, "BH")
table(LRT_all_combined$distance_type[LRT_all_combined$BH >= 0.05])
tab <- table(LRT_all_combined$distance_type, LRT_all_combined$BH < 0.05)
prop.table(tab, 1)

which(prop.table(tab, 1)[, 1] > 0)
