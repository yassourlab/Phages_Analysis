#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(vegan); library(ggplot2); library(Rtsne); library(uwot)
})

viral_abundance_file <- "viral_relative_abundance_corrected.tsv"
out_dir  <- "viral_dimred_corrected_plots"
seed_val <- 42
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

message("Loading corrected viral abundance...")
abundance <- read.delim(viral_abundance_file, header=TRUE, row.names=1,
                         check.names=FALSE, sep="\t")
message(paste("Loaded:", nrow(abundance), "samples x", ncol(abundance), "features"))

prevalence  <- colMeans(abundance > 0, na.rm=TRUE)
abundance_f <- abundance[, prevalence >= 0.05, drop=FALSE]
abundance_f <- abundance_f[rowSums(abundance_f, na.rm=TRUE) > 0, , drop=FALSE]
message(paste("After 5% prevalence filter:", ncol(abundance_f), "features,",
              nrow(abundance_f), "samples"))

dist_mat <- vegdist(abundance_f + 1e-8, method="bray")

set.seed(seed_val)
perp     <- min(30, floor(nrow(abundance_f) / 3) - 1)
tsne_res <- Rtsne(as.matrix(dist_mat), is_distance=TRUE,
                   perplexity=perp, dims=2, max_iter=1000)
set.seed(seed_val)
umap_res <- umap(dist_mat, n_neighbors=15, min_dist=0.1, n_components=2)

embed_df <- data.frame(
  SampleID = rownames(abundance_f),
  tSNE_1   = tsne_res$Y[,1], tSNE_2 = tsne_res$Y[,2],
  UMAP_1   = umap_res[,1],   UMAP_2 = umap_res[,2]
)
write.table(embed_df, file.path(out_dir, "embedding_coordinates.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

PT <- geom_point(color = "#3A7DC9", alpha = 0.72, size = 1.8)

p_tsne <- ggplot(embed_df, aes(tSNE_1, tSNE_2)) + PT +
  theme_paper() +
  labs(title = "t-SNE — viral relative abundance (Bray-Curtis)",
       x = "t-SNE 1", y = "t-SNE 2")

p_umap <- ggplot(embed_df, aes(UMAP_1, UMAP_2)) + PT +
  theme_paper() +
  labs(title = "UMAP — viral relative abundance (Bray-Curtis)",
       x = "UMAP 1", y = "UMAP 2")

save_plot(p_tsne, file.path(out_dir, "tsne_corrected"), 5, 4.2)
save_plot(p_umap, file.path(out_dir, "umap_corrected"), 5, 4.2)
message("Done → ", out_dir)