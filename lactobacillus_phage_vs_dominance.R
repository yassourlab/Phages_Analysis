#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(ggplot2); library(ggpubr)
})

viral_abundance_file     <- "viral_relative_abundance_corrected.tsv"
bacterial_abundance_file <- "merged_mpa4_MOBILE.tsv"
contig_level_file        <- "combined_phabox_results_virus_only_high_confidence.tsv"
out_dir <- "lactobacillus_phage_vs_dominance_plots"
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
last_seg  <- sapply(strsplit(colnames(viral),"\\|"), function(x) tail(x,1))
is_named  <- last_seg != "s__unclassified"
is_lacto  <- is_named & grepl("lactobacillus", tolower(last_seg))
lacto_cols <- colnames(viral)[is_lacto]
message(length(lacto_cols)," Lactobacillus-named phage species:")
for (c in lacto_cols) message("  ",tail(strsplit(c,"\\|")[[1]],1))

pct_lacto    <- rowSums(viral[,lacto_cols,drop=FALSE])
richness_lac <- rowSums(viral[,lacto_cols,drop=FALSE] > 0)
viral_metrics <- data.frame(
  SampleID=rownames(viral), pct_lacto_named=pct_lacto, richness_lacto=richness_lac)

message("Loading contig data...")
contigs <- read.delim(contig_level_file, header=TRUE, sep="\t", check.names=FALSE)
contigs$SampleID <- sapply(contigs$sample, extract_mob_id)
get_sp <- function(lin) {
  parts <- strsplit(lin,";")[[1]]
  sp <- parts[startsWith(parts,"species:")]
  if (length(sp)==0) return(NA)
  sub("^species:","",sp[1])
}
contigs$LineageSp <- sapply(contigs$Lineage, get_sp)
contigs$IsLacto   <- !is.na(contigs$LineageSp) &
                      grepl("lactobacillus",tolower(contigs$LineageSp))
n_lacto <- aggregate(IsLacto ~ SampleID, data=contigs, FUN=sum)
colnames(n_lacto) <- c("SampleID","n_lacto_contigs")
message(sum(contigs$IsLacto)," Lactobacillus-named contigs across ",
        sum(n_lacto$n_lacto_contigs > 0)," samples")

message("Loading bacterial abundance...")
bact <- read.delim(bacterial_abundance_file, header=TRUE, row.names=1,
                    check.names=FALSE, sep="\t")
bact <- bact[grep("\\.Vag$",rownames(bact)), , drop=FALSE]
rownames(bact) <- sapply(rownames(bact), extract_mob_id)
crisp_col <- "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Lactobacillaceae|g__Lactobacillus|s__Lactobacillus_crispatus"
fnames  <- colnames(bact)
last_bs <- sapply(strsplit(fnames,"\\|"), function(x) tail(x,1))
bact_sp <- bact[, startsWith(fnames,"k__Bacteria") & startsWith(last_bs,"s__"), drop=FALSE]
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
bact_df <- data.frame(
  SampleID=rownames(bact),
  Crispatus_RA=bact[,crisp_col],
  DominantSpecies=factor(dom_sp, levels=cat_levels))

merged <- Reduce(function(a,b) merge(a,b,by="SampleID",all.x=TRUE),
                  list(viral_metrics, bact_df, n_lacto))
merged$n_lacto_contigs[is.na(merged$n_lacto_contigs)] <- 0
merged <- merged[!is.na(merged$DominantSpecies),]

for (m in c("pct_lacto_named","richness_lacto","n_lacto_contigs")) {
  kw <- kruskal.test(merged[[m]] ~ merged$DominantSpecies)
  message(sprintf("KW %s: H=%.2f, p=%.4g", m, kw$statistic, kw$p.value))
}
sp <- cor.test(merged$Crispatus_RA, merged$pct_lacto_named,
               method="spearman", exact=FALSE)
sp_lab <- sprintf("Spearman \u03c1 = %.2f,  p < 0.001", sp$estimate)

write.table(merged, file.path(out_dir,"lactobacillus_phage_summary.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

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

p_pct <- ggplot(merged, aes(x=DominantSpecies, y=pct_lacto_named,
                              fill=DominantSpecies, color=DominantSpecies)) +
  box_style +
  stat_compare_means(method="kruskal.test", size=2.8,
                      label.y=max(merged$pct_lacto_named)*1.2) +
  stat_compare_means(comparisons=comps, method="wilcox.test",
                      label="p.signif", step.increase=0.1, size=3.2) +
  scale_y_continuous(labels=function(x) paste0(x,"%"),
                      expand=expansion(mult=c(0.02,0.28))) +
  labs(title="Lactobacillus-named phage abundance by dominant bacterial species",
       x=NULL, y="Relative abundance (%)")

p_rich <- ggplot(merged, aes(x=DominantSpecies, y=richness_lacto,
                               fill=DominantSpecies, color=DominantSpecies)) +
  box_style +
  stat_compare_means(method="kruskal.test", size=2.8) +
  stat_compare_means(comparisons=comps, method="wilcox.test",
                      label="p.signif", step.increase=0.1, size=3.2) +
  scale_y_continuous(expand=expansion(mult=c(0.02,0.22))) +
  labs(title="Lactobacillus-named phage richness by dominant bacterial species",
       x=NULL, y="Number of named Lactobacillus phage species")

p_dose <- ggplot(merged, aes(x=Crispatus_RA, y=pct_lacto_named)) +
  geom_point(aes(color=DominantSpecies), alpha=0.72, size=1.8) +
  geom_smooth(method="loess", color="#2C2C2C", fill="#CCCCCC",
              linewidth=0.6, linetype="dashed", se=TRUE, alpha=0.25) +
  annotate("text", x=min(merged$Crispatus_RA)+1,
           y=max(merged$pct_lacto_named)*0.96,
           label=sp_lab, hjust=0, size=2.8,
           color="#2C2C2C", fontface="italic") +
  scale_color_manual(values=SPECIES_PALETTE, drop=FALSE) +
  scale_x_continuous(labels=function(x) paste0(x,"%")) +
  scale_y_continuous(labels=function(x) paste0(x,"%")) +
  guides(color=guide_legend(nrow=2, byrow=TRUE,
                              override.aes=list(size=2.5))) +
  theme_paper() +
  theme(legend.position="bottom") +
  labs(title="L. crispatus abundance vs. Lactobacillus-named phage abundance",
       x="Bacterial L. crispatus relative abundance (%)",
       y="Lactobacillus-named phage relative abundance (%)",
       color="Dominant bacterial species")

p_contigs <- ggplot(merged, aes(x=DominantSpecies, y=n_lacto_contigs,
                                  fill=DominantSpecies, color=DominantSpecies)) +
  geom_boxplot(outlier.shape=NA, width=0.45, linewidth=0.35, alpha=0.75) +
  geom_jitter(width=0.12, alpha=0.35, size=1.2, color="#2C2C2C") +
  scale_fill_manual(values=SPECIES_PALETTE) +
  scale_color_manual(values=SPECIES_PALETTE) +
  stat_compare_means(method="kruskal.test", size=2.8) +
  theme_paper() +
  theme(legend.position="none") +
  labs(title="Lactobacillus-named phage contigs by dominant bacterial species",
       x=NULL, y="Contigs per sample")

save_plot(p_pct,     file.path(out_dir,"1_pct_lacto_phage_by_dominance"),    5.5, 5.5)
save_plot(p_rich,    file.path(out_dir,"2_richness_lacto_phage_by_dominance"),5.5, 5.5)
save_plot(p_dose,    file.path(out_dir,"3_crispatus_vs_lacto_phage_dose"),    6,   5)
save_plot(p_contigs, file.path(out_dir,"4_n_lacto_contigs_by_dominance"),     5.5, 5)
message("Done → ", out_dir)