#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(vegan); library(ggplot2); library(ggpubr)
})

viral_abundance_file     <- "viral_relative_abundance_corrected.tsv"
bacterial_abundance_file <- "merged_mpa4_MOBILE.tsv"
out_dir  <- "viral_classification_completeness_plots"
seed_val <- 42
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

extract_mob_id <- function(name) {
  m <- regmatches(name, regexpr("MOB\\.\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(m)
  m <- regmatches(name, regexpr("MOB-\\d+", name))
  if (length(m)>0 && nchar(m)>0) return(sub("-",".",m))
  name
}

message("Loading viral abundance...")
viral <- read.delim(viral_abundance_file, header=TRUE, row.names=1,
                     check.names=FALSE, sep="\t")
rownames(viral) <- sapply(rownames(viral), extract_mob_id)
last_seg           <- sapply(strsplit(colnames(viral),"\\|"), function(x) tail(x,1))
named_sp_cols      <- colnames(viral)[last_seg != "s__unclassified"]
pct_named_species  <- rowSums(viral[, named_sp_cols, drop=FALSE])
richness_named     <- rowSums(viral[, named_sp_cols, drop=FALSE] > 0)
completeness_df <- data.frame(
  SampleID=rownames(viral), pct_named_species=pct_named_species,
  richness_named_species=richness_named)

prev <- colMeans(viral > 0, na.rm=TRUE)
vf   <- viral[, prev >= 0.05, drop=FALSE]
vf   <- vf[rowSums(vf, na.rm=TRUE) > 0, , drop=FALSE]
dist_mat <- vegdist(vf + 1e-8, method="bray")
pcoa_res <- cmdscale(dist_mat, k=2, eig=TRUE)
pos_eig  <- pcoa_res$eig[pcoa_res$eig > 0]
pcoa_var <- round(100 * pcoa_res$eig[1:2] / sum(pos_eig), 1)
pcoa_df  <- data.frame(SampleID=rownames(vf),
                        PCoA_1=pcoa_res$points[,1], PCoA_2=pcoa_res$points[,2])

message("Loading bacterial abundance...")
bact <- read.delim(bacterial_abundance_file, header=TRUE, row.names=1,
                    check.names=FALSE, sep="\t")
bact <- bact[grep("\\.Vag$",rownames(bact)), , drop=FALSE]
rownames(bact) <- sapply(rownames(bact), extract_mob_id)
fnames   <- colnames(bact)
last_bs  <- sapply(strsplit(fnames,"\\|"), function(x) tail(x,1))
bact_sp  <- bact[, startsWith(fnames,"k__Bacteria") & startsWith(last_bs,"s__"), drop=FALSE]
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
                      DominantSpecies=factor(dom_sp,levels=cat_levels))

merged <- Reduce(function(a,b) merge(a,b,by="SampleID",all.x=TRUE),
                  list(completeness_df, dom_df, pcoa_df))
merged <- merged[!is.na(merged$DominantSpecies) & !is.na(merged$PCoA_1), ]
message("Merged dataset: ",nrow(merged)," samples")
write.table(merged,
  file.path(out_dir,"classification_completeness_with_groups.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

for (m in c("pct_named_species","richness_named_species")) {
  kw <- kruskal.test(merged[[m]] ~ merged$DominantSpecies)
  message(sprintf("KW %s: H=%.2f, p=%.4g", m, kw$statistic, kw$p.value))
}

comps <- list(c("L. crispatus","G. vaginalis"),
               c("L. crispatus","L. iners"),
               c("L. crispatus","Other"))

box_style <- list(
  geom_violin(alpha=0.45, trim=FALSE, linewidth=0.3),
  geom_boxplot(width=0.14, outlier.shape=NA, fill="white", linewidth=0.35),
  scale_fill_manual(values=SPECIES_PALETTE),
  scale_color_manual(values=SPECIES_PALETTE),
  theme_paper(),
  theme(legend.position="none")
)

p_pct <- ggplot(merged, aes(x=DominantSpecies, y=pct_named_species,
                              fill=DominantSpecies, color=DominantSpecies)) +
  box_style +
  stat_compare_means(method="kruskal.test", size=2.8,
                      label.y=max(merged$pct_named_species)*1.18) +
  stat_compare_means(comparisons=comps, method="wilcox.test",
                      label="p.signif", step.increase=0.1, size=3.2) +
  scale_y_continuous(labels=function(x) paste0(x,"%"),
                      expand=expansion(mult=c(0.02,0.25))) +
  labs(title="Virome assigned to a named species by dominant bacterial species",
       x=NULL, y="Named species relative abundance (%)")

p_rich <- ggplot(merged, aes(x=DominantSpecies, y=richness_named_species,
                               fill=DominantSpecies, color=DominantSpecies)) +
  box_style +
  stat_compare_means(method="kruskal.test", size=2.8) +
  stat_compare_means(comparisons=comps, method="wilcox.test",
                      label="p.signif", step.increase=0.1, size=3.2) +
  scale_y_continuous(expand=expansion(mult=c(0.02,0.2))) +
  labs(title="Named viral species richness by dominant bacterial species",
       x=NULL, y="Number of named viral species")

# Pre-compute Spearman for clean annotation
sp <- cor.test(merged$PCoA_1, merged$pct_named_species,
               method="spearman", exact=FALSE)
sp_label <- sprintf("Spearman \u03c1 = %.2f,  p < 0.001", sp$estimate)

p_scatter <- ggplot(merged, aes(x=PCoA_1, y=pct_named_species)) +
  geom_point(aes(color=DominantSpecies), alpha=0.75, size=1.8) +
  geom_smooth(method="loess", color="#2C2C2C", fill="#CCCCCC",
              linewidth=0.6, linetype="dashed", se=TRUE, alpha=0.25) +
  annotate("text", x=min(merged$PCoA_1)+0.005,
           y=max(merged$pct_named_species)*0.96,
           label=sp_label, hjust=0, vjust=1, size=2.8,
           color="#2C2C2C", fontface="italic") +
  scale_color_manual(values=SPECIES_PALETTE, drop=FALSE) +
  scale_y_continuous(labels=function(x) paste0(x,"%")) +
  guides(color=guide_legend(nrow=2, byrow=TRUE,
                              override.aes=list(size=2.5))) +
  theme_paper() +
  theme(legend.position="bottom") +
  labs(title="Viral PCoA 1 vs. virome classification completeness",
       x=paste0("PCoA 1 (",pcoa_var[1],"% variance)"),
       y="Named species relative abundance (%)",
       color="Dominant bacterial species")

save_plot(p_pct,     file.path(out_dir,"pct_named_species_by_dominant_bacteria"), 5.5, 5.5)
save_plot(p_rich,    file.path(out_dir,"richness_named_species_by_dominant_bacteria"), 5.5, 5.5)
save_plot(p_scatter, file.path(out_dir,"pcoa1_vs_pct_named_species"), 6, 5)

message("Done → ", out_dir)