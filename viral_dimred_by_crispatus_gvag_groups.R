#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(vegan); library(ggplot2); library(Rtsne); library(uwot)
  library(ggExtra); library(ggrepel)
})

viral_abundance_file     <- "viral_relative_abundance_corrected.tsv"
bacterial_abundance_file <- "merged_mpa4_MOBILE.tsv"
out_dir      <- "viral_dimred_by_crispatus_gvag_groups_plots"
seed_val     <- 42
ra_threshold <- 10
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
prev <- colMeans(viral > 0, na.rm=TRUE)
vf   <- viral[, prev >= 0.05, drop=FALSE]
vf   <- vf[rowSums(vf, na.rm=TRUE) > 0, , drop=FALSE]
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

# --- Co-occurrence groups -------------------------------------
message("Loading bacterial abundance...")
bact <- read.delim(bacterial_abundance_file, header=TRUE, row.names=1,
                    check.names=FALSE, sep="\t")
bact <- bact[grep("\\.Vag$",rownames(bact)), , drop=FALSE]
rownames(bact) <- sapply(rownames(bact), extract_mob_id)

crisp_col <- "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Lactobacillaceae|g__Lactobacillus|s__Lactobacillus_crispatus"
gvag_col  <- "k__Bacteria|p__Actinobacteria|c__Actinomycetia|o__Bifidobacteriales|f__Bifidobacteriaceae|g__Gardnerella|s__Gardnerella_vaginalis"

assign_group <- function(c, g, t=ra_threshold) {
  ch <- c>=t; gh <- g>=t
  ifelse(ch&gh, COOCCUR_LEVELS[4],
  ifelse(!ch&!gh, COOCCUR_LEVELS[1],
  ifelse(ch, COOCCUR_LEVELS[2], COOCCUR_LEVELS[3])))
}

species_df <- data.frame(
  SampleID=rownames(bact),
  Crispatus_RA=bact[, crisp_col],
  Gvaginalis_RA=bact[, gvag_col]
)
species_df$Group <- factor(
  assign_group(species_df$Crispatus_RA, species_df$Gvaginalis_RA),
  levels=COOCCUR_LEVELS)
message("Co-occurrence groups:"); print(table(species_df$Group))

embed_df <- merge(embed_df, species_df[,c("SampleID","Crispatus_RA","Gvaginalis_RA","Group")],
                   by="SampleID", all.x=TRUE)
embed_df$Group[is.na(embed_df$Group)] <- COOCCUR_LEVELS[1]
embed_df$Group <- factor(embed_df$Group, levels=COOCCUR_LEVELS)

centroids <- aggregate(cbind(PCoA_1,PCoA_2) ~ Group, data=embed_df, FUN=mean)

write.table(embed_df,
  file.path(out_dir,"viral_embedding_with_crispatus_gvag_groups.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
write.table(species_df,
  file.path(out_dir,"crispatus_gvag_groups.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

# --- Plot helpers ----------------------------------------------
leg_title <- paste0(ra_threshold, "% RA group")
mk_embed <- function(df, xv, yv, xt, yt, ttl) {
  ggplot(df, aes_string(x=xv, y=yv, color="Group", fill="Group")) +
    geom_point(alpha=0.75, size=1.8) +
    scale_color_manual(values=COOCCUR_PALETTE, drop=FALSE) +
    scale_fill_manual(values=COOCCUR_PALETTE, drop=FALSE) +
    guides(color=guide_legend(nrow=2,byrow=TRUE,override.aes=list(size=2.5)),
           fill=guide_none()) +
    theme_paper() +
    theme(legend.position="bottom") +
    labs(title=ttl, x=xt, y=yt, color=leg_title, fill=NULL)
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
    aes(x=0,y=0,xend=PCoA_1,yend=PCoA_2,color=Group),
    arrow=arrow(length=unit(0.18,"cm"),type="closed"),
    linewidth=0.9, inherit.aes=FALSE, show.legend=FALSE) +
  # Centroid marker: diamond at each arrow tip, appears in legend
  geom_point(data=centroids,
    aes(x=PCoA_1, y=PCoA_2, color=Group),
    shape=18, size=3.2, inherit.aes=FALSE, show.legend=TRUE)

save_plot(p_tsne, file.path(out_dir,"tsne_viral_crispatus_gvag_groups"), 6, 5.2)
save_plot(p_umap, file.path(out_dir,"umap_viral_crispatus_gvag_groups"), 6, 5.2)
save_plot(p_pcoa, file.path(out_dir,"pcoa_viral_crispatus_gvag_groups"), 6, 5.2)

mk_marg <- function(p) ggMarginal(p,type="density",
  groupColour=TRUE,groupFill=TRUE,alpha=0.35,size=4)

save_marginal(mk_marg(p_tsne),file.path(out_dir,"tsne_marginal_crispatus_gvag_groups"),7,6)
save_marginal(mk_marg(p_umap),file.path(out_dir,"umap_marginal_crispatus_gvag_groups"),7,6)
save_marginal(mk_marg(p_pcoa),file.path(out_dir,"pcoa_marginal_crispatus_gvag_groups"),7,6)

message("Done → ", out_dir)