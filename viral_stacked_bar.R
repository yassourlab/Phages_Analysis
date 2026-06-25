#!/usr/bin/env Rscript
source("paper_theme.R")
.libPaths("~/lab/Tools/R4libs/")
suppressPackageStartupMessages({
  library(ggplot2); library(tidyr); library(dplyr)
})

# --- Config -------------------------------------------------------------------
viral_abundance_file <- "viral_relative_abundance_corrected.tsv"
out_dir  <- "viral_stacked_bar_plots"
n_top    <- 10          # top N species by prevalence get their own colour
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

sp_name <- function(x) sub("^s__", "", sub(".*\\|", "", x))

# ==============================================================================
# 1. Load data
# ==============================================================================
message("Loading viral abundance...")
viral <- read.delim(viral_abundance_file, header=TRUE, row.names=1,
                     check.names=FALSE, sep="\t")

last_seg   <- vapply(strsplit(colnames(viral), "\\|"), tail, character(1), 1)
named_cols <- colnames(viral)[last_seg != "s__unclassified"]
uncl_cols  <- colnames(viral)[last_seg == "s__unclassified"]

# Top N by PREVALENCE (number of samples where taxon is present)
prev_named <- colSums(viral[, named_cols] > 0)
top_full   <- names(sort(prev_named, decreasing=TRUE))[seq_len(n_top)]
top_names  <- sp_name(top_full)                 # plain unnamed character vector
other_cols <- setdiff(named_cols, top_full)

message("Top ", n_top, " named taxa by prevalence:")
for (i in seq_along(top_names))
  message(sprintf("  %2d. %s  (%d samples)", i, top_names[i],
                   prev_named[top_full[i]]))

# ==============================================================================
# 2. Build per-sample stacked data frame
# ==============================================================================
top_mat          <- viral[, top_full, drop=FALSE]
colnames(top_mat) <- top_names

df <- data.frame(
  SampleID      = rownames(viral),
  top_mat,
  `Other named`  = rowSums(viral[, other_cols, drop=FALSE]),
  `Unclassified` = rowSums(viral[, uncl_cols,  drop=FALSE]),
  check.names    = FALSE,
  stringsAsFactors = FALSE
)

# ==============================================================================
# 3. Order samples: by dominant TOP-N taxon, then by its abundance
#    Samples where no top-N taxon is detected go at the right
# ==============================================================================
top_mat_only    <- df[, top_names, drop=FALSE]
dom_idx         <- apply(top_mat_only, 1, which.max)
dom_val         <- apply(top_mat_only, 1, max)
has_top         <- dom_val > 0
dom_taxon       <- ifelse(has_top, top_names[dom_idx], "zz_none")

order_df <- data.frame(
  SampleID  = df$SampleID,
  DomTaxon  = dom_taxon,
  DomVal    = dom_val,
  stringsAsFactors = FALSE
) |>
  arrange(DomTaxon, desc(DomVal))

df$SampleID <- factor(df$SampleID, levels=order_df$SampleID)

# ==============================================================================
# 4. Pivot to long format
# ==============================================================================
stack_cats <- c("Unclassified", "Other named", rev(top_names))

long_df <- pivot_longer(
  df,
  cols      = all_of(c(top_names, "Other named", "Unclassified")),
  names_to  = "Taxon",
  values_to = "RelAbundance"
)
long_df$Taxon <- factor(long_df$Taxon, levels = stack_cats)

# ==============================================================================
# 5. Colour palette
# ==============================================================================
qual_cols <- c(
  "#4A7EBB","#C9A227","#2A9D8F","#B03A2E","#6C3082",
  "#E07B39","#3B7A57","#8B6914","#4682B4","#D4698A"
)[seq_len(n_top)]

taxa_pal <- c(
  setNames(rev(qual_cols), rev(top_names)),   # rev so top taxon gets first colour
  "Other named"  = "#C0C0C0",
  "Unclassified" = "#E8E8E8"
)

# ==============================================================================
# 6. Plot
# ==============================================================================
p <- ggplot(long_df, aes(x = SampleID, y = RelAbundance, fill = Taxon)) +
  geom_col(width = 1, linewidth = 0) +
  scale_fill_manual(
    values = taxa_pal,
    breaks = rev(stack_cats),   # legend order: top taxa first
    labels = rev(stack_cats),
    guide  = guide_legend(ncol = 1, reverse = FALSE)
  ) +
  scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  theme_paper() +
  theme(
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    axis.line.x      = element_blank(),
    legend.text      = element_text(size = 7.5, face = "italic"),
    legend.key.size  = unit(0.38, "cm"),
    legend.position  = "right",
    legend.title     = element_text(size = 8, face = "bold"),
    panel.grid.major = element_blank()
  ) +
  labs(
    title = paste0("Viral relative abundance — top ", n_top,
                   " species by prevalence  (n = ", nrow(df), " samples)"),
    x     = paste0("Samples ordered by dominant taxon  (n = ", nrow(df), ")"),
    y     = "Relative abundance (%)",
    fill  = "Viral taxon"
  )

save_plot(p, file.path(out_dir, "stacked_bar_all_samples"), w = 10, h = 4.5)

# --- Named-fraction-only version (unclassified dropped, rest rescaled) --------
long_named <- long_df[long_df$Taxon != "Unclassified", ] |>
  group_by(SampleID) |>
  mutate(Total = sum(RelAbundance),
         RelAbundance = ifelse(Total > 0, RelAbundance / Total * 100, 0)) |>
  ungroup()

p_named <- p %+% long_named +
  labs(
    title = paste0("Named viral fraction — top ", n_top,
                   " species by prevalence  (n = ", nrow(df), " samples)"),
    y     = "% of named virome"
  )

save_plot(p_named, file.path(out_dir, "stacked_bar_named_fraction_only"), w = 10, h = 4.5)

message("Done → ", out_dir)