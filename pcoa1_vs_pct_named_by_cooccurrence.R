#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(vegan); library(ggplot2)
})

viral_abundance_file     <- "viral_relative_abundance_corrected.tsv"
bacterial_abundance_file <- "merged_mpa4_MOBILE.tsv"
out_dir      <- "pcoa1_vs_pct_named_by_cooccurrence_plots"
ra_threshold <- 10
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

extract_mob_id <- function(name) {
  m <- regmatches(name, regexpr("MOB\\.\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(m)
  m <- regmatches(name, regexpr("MOB-\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(sub("-",".",m))
  name
}

viral <- read.delim(viral_abundance_file, header=TRUE, row.names=1,
                     check.names=FALSE, sep="\t")
rownames(viral) <- sapply(rownames(viral), extract_mob_id)
last_seg  <- sapply(strsplit(colnames(viral),"\\|"), function(x) tail(x,1))
named_cols <- colnames(viral)[last_seg != "s__unclassified"]
pct_named  <- rowSums(viral[,named_cols,drop=FALSE])

prev <- colMeans(viral > 0, na.rm=TRUE)
vf   <- viral[, prev >= 0.05, drop=FALSE]
vf   <- vf[rowSums(vf, na.rm=TRUE) > 0, , drop=FALSE]
dist_mat <- vegdist(vf + 1e-8, method="bray")
pcoa_res <- cmdscale(dist_mat, k=2, eig=TRUE)
pos_eig  <- pcoa_res$eig[pcoa_res$eig > 0]
pcoa_var <- round(100 * pcoa_res$eig[1:2] / sum(pos_eig), 1)
viral_df <- data.frame(
  SampleID=rownames(vf), PCoA_1=pcoa_res$points[,1],
  pct_named_species=pct_named[rownames(vf)])

bact <- read.delim(bacterial_abundance_file, header=TRUE, row.names=1,
                    check.names=FALSE, sep="\t")
bact <- bact[grep("\\.Vag$",rownames(bact)), , drop=FALSE]
rownames(bact) <- sapply(rownames(bact), extract_mob_id)
crisp_col <- "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Lactobacillaceae|g__Lactobacillus|s__Lactobacillus_crispatus"
gvag_col  <- "k__Bacteria|p__Actinobacteria|c__Actinomycetia|o__Bifidobacteriales|f__Bifidobacteriaceae|g__Gardnerella|s__Gardnerella_vaginalis"
assign_group <- function(c,g,t=ra_threshold) {
  ch <- c>=t; gh <- g>=t
  ifelse(ch&gh, COOCCUR_LEVELS[4], ifelse(!ch&!gh, COOCCUR_LEVELS[1],
  ifelse(ch, COOCCUR_LEVELS[2], COOCCUR_LEVELS[3])))
}
bact_df <- data.frame(
  SampleID=rownames(bact),
  Group=factor(assign_group(bact[,crisp_col],bact[,gvag_col]),
               levels=COOCCUR_LEVELS))

merged <- merge(viral_df, bact_df, by="SampleID", all.x=TRUE)
merged <- merged[!is.na(merged$Group),]
write.table(merged,
  file.path(out_dir,"pcoa1_vs_pct_named_by_cooccurrence.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

sp     <- cor.test(merged$PCoA_1, merged$pct_named_species,
                    method="spearman", exact=FALSE)
sp_lab <- sprintf("Spearman \u03c1 = %.2f,  p < 0.001", sp$estimate)

p_scatter <- ggplot(merged, aes(x=PCoA_1, y=pct_named_species, color=Group)) +
  geom_smooth(data=merged, aes(x=PCoA_1, y=pct_named_species),
              method="loess", inherit.aes=FALSE, color="#555555", fill="#DDDDDD",
              linewidth=0.55, linetype="dashed", se=TRUE, alpha=0.3) +
  geom_point(alpha=0.75, size=1.8) +
  annotate("text", x=min(merged$PCoA_1)+0.005,
           y=max(merged$pct_named_species)*0.97,
           label=sp_lab, hjust=0, vjust=1, size=2.7,
           color="#2C2C2C", fontface="italic") +
  scale_color_manual(values=COOCCUR_PALETTE, drop=FALSE,
                      labels=sub(">=","\u2265",COOCCUR_LEVELS)) +
  scale_y_continuous(labels=function(x) paste0(x,"%")) +
  guides(color=guide_legend(nrow=2, byrow=TRUE,
                              override.aes=list(size=2.5))) +
  theme_paper() +
  theme(legend.position="bottom") +
  labs(title=paste0("Viral PCoA 1 vs. virome classification completeness"),
       x=paste0("PCoA 1 (",pcoa_var[1],"% variance)"),
       y="Virome assigned to named species (%)",
       color=paste0(ra_threshold,"% RA group"))

save_plot(p_scatter, file.path(out_dir,"pcoa1_vs_pct_named_by_cooccurrence"), 6.5, 5.2)
message("Done → ", out_dir)