# ============================================================
# SHARED DESIGN SYSTEM — source at the top of every plotting
# script: source("paper_theme.R")
# ============================================================

# --- Font sizes -----------------------------------------------
FONT_BASE  <- 9
FONT_TITLE <- 10
FONT_AXIS  <- 8.5
FONT_TICK  <- 8

# --- Colour palette -------------------------------------------
COL_CRISPATUS  <- "#C9A227"   # amber gold
COL_INERS      <- "#2A9D8F"   # teal
COL_GVAGINALIS <- "#B03A2E"   # deep crimson
COL_OTHER      <- "#7C8D9E"   # slate grey

SPECIES_PALETTE <- c(
  "L. crispatus" = COL_CRISPATUS,
  "L. iners"     = COL_INERS,
  "G. vaginalis" = COL_GVAGINALIS,
  "Other"        = COL_OTHER
)

RA_THRESH <- 10
COOCCUR_LEVELS <- c(
  paste0("Both <",  RA_THRESH, "%"),
  paste0("L. crispatus \u2265", RA_THRESH, "% only"),
  paste0("G. vaginalis \u2265", RA_THRESH, "% only"),
  paste0("Both \u2265", RA_THRESH, "%")
)
COOCCUR_PALETTE <- setNames(
  c("#7C8D9E", "#C9A227", "#B03A2E", "#6C3082"),
  COOCCUR_LEVELS
)

COL_CRISP_BIN <- "#C9A227"   # binary: crispatus-dominated
COL_OTHER_BIN <- "#3A7DC9"   # binary: others
BINARY_PALETTE <- c("L. crispatus dominated" = COL_CRISP_BIN,
                    "Other"                  = COL_OTHER_BIN)

COL_WEIRD <- "#B03A2E"
COL_MAIN  <- "#7C8D9E"
WEIRD_PALETTE <- c("Weird" = COL_WEIRD, "Main" = COL_MAIN)

# --- Base ggplot2 theme ---------------------------------------
theme_paper <- function() {
  theme_classic(base_size = FONT_BASE) +
  theme(
    plot.title       = element_text(size = FONT_TITLE, face = "bold",
                                    hjust = 0, margin = margin(b = 5)),
    axis.title       = element_text(size = FONT_AXIS),
    axis.text        = element_text(size = FONT_TICK, color = "#2C2C2C"),
    axis.line        = element_line(linewidth = 0.4, color = "#2C2C2C"),
    axis.ticks       = element_line(linewidth = 0.3, color = "#2C2C2C"),
    legend.title     = element_text(size = FONT_TICK, face = "bold"),
    legend.text      = element_text(size = FONT_TICK),
    legend.key.size  = unit(0.38, "cm"),
    legend.background    = element_blank(),
    legend.box.background = element_blank(),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.28),
    panel.grid.minor = element_blank(),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    strip.background = element_blank(),
    plot.margin      = margin(8, 10, 6, 8)
  )
}

# --- Helpers --------------------------------------------------
save_plot <- function(p, path_base, w, h, dpi = 300) {
  ggsave(paste0(path_base, ".pdf"), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(path_base, ".png"), p, width = w, height = h, dpi = dpi, bg = "white")
}
save_marginal <- function(p, path_base, w, h, dpi = 300) {
  ggsave(paste0(path_base, ".pdf"), p, width = w, height = h,
         device = cairo_pdf, bg = "white")
  ggsave(paste0(path_base, ".png"), p, width = w, height = h,
         dpi = dpi, bg = "white")
}
