#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})

abundance_file <- "viral_relative_abundance_corrected.tsv"
out_dir        <- "viral_unclassified_summary"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

abundance <- read.delim(abundance_file, header=TRUE, row.names=1,
                         check.names=FALSE, sep="\t")
message(paste("Loaded:", nrow(abundance), "samples x", ncol(abundance), "features"))

rank_codes  <- c("cl","ki","p","c","o","f","sf","g","s")
rank_labels <- c("Realm","Kingdom","Phylum","Class","Order",
                  "Family","Subfamily","Genus","Species")
feature_names <- colnames(abundance)

results        <- data.frame()
per_sample_list <- list()

for (i in seq_along(rank_codes)) {
  rc    <- rank_codes[i]
  label <- rank_labels[i]
  pattern <- paste0("\\b", rc, "__unclassified\\b")
  is_uncl <- grepl(pattern, feature_names)
  per_sample <- if (sum(is_uncl) == 0) rep(0, nrow(abundance)) else
    rowSums(abundance[, is_uncl, drop=FALSE], na.rm=TRUE)
  per_sample_list[[label]] <- per_sample
  results <- rbind(results, data.frame(
    Rank=rc, RankLabel=label,
    Mean=mean(per_sample), SE=sd(per_sample)/sqrt(length(per_sample)),
    N_features_unclassified=sum(is_uncl)
  ))
}

results$RankLabel <- factor(results$RankLabel, levels=rank_labels)
per_sample_df <- as.data.frame(per_sample_list, check.names=FALSE)
per_sample_df$SampleID <- rownames(abundance)

write.table(results, file.path(out_dir, "mean_unclassified_by_rank.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
write.table(per_sample_df[, c("SampleID", rank_labels)],
            file.path(out_dir, "per_sample_unclassified_by_rank.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

BAR_COL <- "#3A7DC9"

# --- Bar plot: mean ± SE -------------------------------------
p_bar <- ggplot(results, aes(x=RankLabel, y=Mean)) +
  geom_col(fill=BAR_COL, width=0.62, alpha=0.85) +
  geom_errorbar(aes(ymin=Mean-SE, ymax=Mean+SE), width=0.22, linewidth=0.4) +
  scale_y_continuous(expand=expansion(mult=c(0, 0.1)),
                      labels=function(x) paste0(x, "%")) +
  theme_paper() +
  theme(axis.text.x=element_text(angle=35, hjust=1)) +
  labs(title="Mean unclassified relative abundance by taxonomy rank",
       x=NULL, y="Mean relative abundance (%)")

save_plot(p_bar, file.path(out_dir, "mean_unclassified_by_rank"), 6.5, 4.2)

# --- Box plot: per-sample ------------------------------------
per_long <- per_sample_df %>%
  pivot_longer(cols=all_of(rank_labels), names_to="RankLabel",
               values_to="UnclassifiedPct") %>%
  mutate(RankLabel=factor(RankLabel, levels=rank_labels))

p_box <- ggplot(per_long, aes(x=RankLabel, y=UnclassifiedPct)) +
  geom_boxplot(fill=BAR_COL, alpha=0.55, outlier.size=0.6,
               outlier.alpha=0.4, linewidth=0.35) +
  scale_y_continuous(labels=function(x) paste0(x, "%")) +
  theme_paper() +
  theme(axis.text.x=element_text(angle=35, hjust=1)) +
  labs(title="Per-sample unclassified relative abundance by taxonomy rank",
       x=NULL, y="Unclassified relative abundance (%)")

save_plot(p_box, file.path(out_dir, "per_sample_unclassified_boxplot"), 6.5, 4.2)
message("Done → ", out_dir)