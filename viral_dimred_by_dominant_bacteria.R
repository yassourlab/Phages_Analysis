#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(vegan); library(ggplot2); library(Rtsne); library(uwot)
  library(ggExtra); library(ggrepel)
})

viral_abundance_file     <- "viral_relative_abundance_corrected.tsv"
bacterial_abundance_file <- "merged_mpa4_MOBILE.tsv"
out_dir  <- "viral_dimred_by_dominant_bacteria_plots"
seed_val <- 42
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

extract_mob_id <- function(name) {
  m <- regmatches(name, regexpr("MOB\\.\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(m)
  m <- regmatches(name, regexpr("MOB-\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(sub("-",".",m))
  name
}

# --- Viral embedding ------------------------------------------
message("Loading viral abundance...")
viral <- read.delim(viral_abundance_file, header=TRUE, row.names=1,
                     check.names=FALSE, sep="\t")
rownames(viral) <- sapply(rownames(viral), extract_mob_id)
prev  <- colMeans(viral > 0, na.rm=TRUE)
vf    <- viral[, prev >= 0.05, drop=FALSE]
vf    <- vf[rowSums(vf, na.rm=TRUE) > 0, , drop=FALSE]
dist_mat <- vegdist(vf + 1e-8, method="bray")

set.seed(seed_val)
tsne_res <- Rtsne(as.matrix(dist_mat), is_distance=TRUE,
                   perplexity=min(30,floor(nrow(vf)/3)-1), dims=2, max_iter=1000)
set.seed(seed_val)
umap_res <- umap(dist_mat, n_neighbors=15, min_dist=0.1, n_components=2)
pcoa_res <- cmdscale(dist_mat, k=2, eig=TRUE)
pos_eig  <- pcoa_res$eig[pcoa_res$eig > 0]
pcoa_var <- round(100 * pcoa_res$eig[1:2] / sum(pos_eig), 1)

embed_df <- data.frame(
  SampleID=rownames(vf),
  tSNE_1=tsne_res$Y[,1], tSNE_2=tsne_res$Y[,2],
  UMAP_1=umap_res[,1],   UMAP_2=umap_res[,2],
  PCoA_1=pcoa_res$points[,1], PCoA_2=pcoa_res$points[,2]
)

# --- Dominant bacterial species --------------------------------
message("Loading bacterial abundance...")
bact <- read.delim(bacterial_abundance_file, header=TRUE, row.names=1,
                    check.names=FALSE, sep="\t")
bact <- bact[grep("\\.Vag$",rownames(bact)), , drop=FALSE]
rownames(bact) <- sapply(rownames(bact), extract_mob_id)
fnames   <- colnames(bact)
last_seg <- sapply(strsplit(fnames,"\\|"), function(x) tail(x,1))
bact_sp  <- bact[, startsWith(fnames,"k__Bacteria") & startsWith(last_seg,"s__"), drop=FALSE]

target_sp <- list("G. vaginalis"="s__Gardnerella_vaginalis",
                   "L. iners"="s__Lactobacillus_iners",
                   "L. crispatus"="s__Lactobacillus_crispatus")
dom_col <- colnames(bact_sp)[apply(bact_sp,1, function(r) {
  if (all(r==0)) return(NA); which.max(r) })]
dom_sp  <- sapply(dom_col, function(col) {
  if (is.na(col)) return("Other")
  last <- tail(strsplit(col,"\\|")[[1]],1)
  for (l in names(target_sp)) if (last==target_sp[[l]]) return(l)
  "Other"
})
cat_levels <- c("L. crispatus","L. iners","G. vaginalis","Other")
dom_df <- data.frame(SampleID=rownames(bact_sp),
                      DominantSpecies=factor(dom_sp, levels=cat_levels))
message("Dominant species:"); print(table(dom_df$DominantSpecies))

embed_df <- merge(embed_df, dom_df, by="SampleID", all.x=TRUE)
n_miss   <- sum(is.na(embed_df$DominantSpecies))
if (n_miss > 0) {
  embed_df$DominantSpecies[is.na(embed_df$DominantSpecies)] <- "Other"
  embed_df$DominantSpecies <- factor(embed_df$DominantSpecies, levels=cat_levels)
}
message("Group sizes after merge:"); print(table(embed_df$DominantSpecies))

centroids <- aggregate(cbind(PCoA_1,PCoA_2) ~ DominantSpecies,
                        data=embed_df, FUN=mean)

write.table(embed_df,
  file.path(out_dir,"viral_embedding_with_dominant_bacteria.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

# --- Plot helpers ----------------------------------------------
mk_embed <- function(df, xv, yv, xt, yt, ttl) {
  ggplot(df, aes_string(x=xv, y=yv,
                         color="DominantSpecies", fill="DominantSpecies")) +
    geom_point(alpha=0.75, size=1.8) +
    scale_color_manual(values=SPECIES_PALETTE, drop=FALSE) +
    scale_fill_manual(values=SPECIES_PALETTE, drop=FALSE) +
    guides(color=guide_legend(nrow=2,byrow=TRUE,override.aes=list(size=2.5)),
           fill=guide_none()) +
    theme_paper() +
    theme(legend.position="bottom") +
    labs(title=ttl, x=xt, y=yt,
         color="Dominant bacterial species", fill=NULL)
}

p_tsne <- mk_embed(embed_df,"tSNE_1","tSNE_2","t-SNE 1","t-SNE 2",
                    "t-SNE \u2014 viral relative abundance")
p_umap <- mk_embed(embed_df,"UMAP_1","UMAP_2","UMAP 1","UMAP 2",
                    "UMAP \u2014 viral relative abundance")
p_pcoa <- mk_embed(embed_df,"PCoA_1","PCoA_2",
                    paste0("PCoA 1 (",pcoa_var[1],"%)"),
                    paste0("PCoA 2 (",pcoa_var[2],"%)"),
                    "PCoA \u2014 viral relative abundance") +
  geom_segment(data=centroids,
    aes(x=0,y=0,xend=PCoA_1,yend=PCoA_2,color=DominantSpecies),
    arrow=arrow(length=unit(0.18,"cm"),type="closed"),
    linewidth=0.9, inherit.aes=FALSE, show.legend=FALSE) +
  # Centroid marker: diamond at each arrow tip, appears in legend
  geom_point(data=centroids,
    aes(x=PCoA_1, y=PCoA_2, color=DominantSpecies),
    shape=18, size=3.2, inherit.aes=FALSE, show.legend=TRUE)

save_plot(p_tsne, file.path(out_dir,"tsne_viral_by_dominant_bacteria"), 5.5, 5)
save_plot(p_umap, file.path(out_dir,"umap_viral_by_dominant_bacteria"), 5.5, 5)
save_plot(p_pcoa, file.path(out_dir,"pcoa_viral_by_dominant_bacteria"), 5.5, 5)

mk_marg <- function(p) ggMarginal(p,type="density",
  groupColour=TRUE,groupFill=TRUE,alpha=0.35,size=4)

save_marginal(mk_marg(p_tsne),file.path(out_dir,"tsne_marginal_viral_dominant_bacteria"),6.5,5.8)
save_marginal(mk_marg(p_umap),file.path(out_dir,"umap_marginal_viral_dominant_bacteria"),6.5,5.8)
save_marginal(mk_marg(p_pcoa),file.path(out_dir,"pcoa_marginal_viral_dominant_bacteria"),6.5,5.8)

message("Done → ", out_dir)