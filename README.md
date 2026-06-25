# Phage Analysis Pipeline

Analysis pipeline for characterizing the vaginal virome in cohorts using [PhaBOX2](https://github.com/KennthShang/PhaBOX). Scripts cover the full workflow from HPC job submission through viral classification, relative abundance estimation, and figure generation.

---

## Repository overview

```
.
├── Pipeline
│   ├── run_phabox.sh                                         # 1. Run PhaBOX2 on each sample (SLURM array)
│   ├── create_full_phabox_results.py                         # 2. Merge per-sample outputs into one TSV
│   ├── create_full_phabox_results_no_low.py                  # 3. Drop low-confidence calls
│   └── phabox_to_corrected_rl_table.py                       # 4. Convert to relative-abundance table
│
├── Visualisation — Python
│   ├── lcrispatus_to_gvag_phabox.py                          # Scatter: L. crispatus vs G. vaginalis × phage count
│   └── crispatus_to_gvag_clusters_heatmap.py                 # Heatmap: phage genera × samples by LC/GV groups
│
└── Visualisation — R
    ├── paper_theme.R                                         # Shared ggplot2 theme, palettes, helpers  ← source first
    ├── viral_dimred_corrected.R                              # t-SNE + UMAP on viral abundances (unlabelled)
    ├── viral_dimred_by_dominant_bacteria.R                   # Same, coloured by dominant bacterial species
    ├── viral_dimred_by_crispatus_gvag_groups.R               # Same, coloured by LC / GV co-occurrence group
    ├── viral_classification_completeness_vs_bacterial_dominance.R   # % named virome vs. bacterial dominance
    ├── pcoa1_vs_pct_named_by_cooccurrence.R                  # PCoA 1 vs. % named virome, coloured by LC/GV group
    ├── viral_unclassified_summary.R                          # Unclassified abundance per taxonomy rank
    └── lactobacillus_phage_vs_dominance.R                    # Lactobacillus-named phage abundance vs. bacterial dominance
```

---

## Pipeline scripts

### 1. `run_phabox.sh` — Run PhaBOX2 (SLURM array job)

Submits a SLURM array job that runs `phabox2 --task end_to_end` on each sample assembly independently. Each array element maps to one sample directory, reads `scaffolds.fasta`, and writes results under `phabox_results/<sample_name>/`.

**Requirements:** SLURM, CUDA GPU (RTX 2080 or equivalent), PhaBOX2 installed in a conda/mamba environment, PhaBOX v2.1 database.

**Configuration** — edit the variables at the top of the file before submitting:

| Variable | Default | Description |
|---|---|---|
| `INPUT_DIR` | `/sci/.../Assembly/assembly_output` | Directory containing one sub-folder per sample, each with `scaffolds.fasta` |
| `CONDA_ENV_NAME` | `phabox_env` | Name of the conda environment that provides `phabox2` |
| `#SBATCH --array` | `0-9%2` | Adjust upper bound to `N_samples - 1`; `%2` = max 2 jobs running in parallel |

**Usage:**
```bash
mkdir -p phabox_logs
sbatch run_phabox.sh
```

**Output:** `phabox_results/<sample_name>/final_prediction/final_prediction_summary.tsv` for each sample.

---

### 2. `create_full_phabox_results.py` — Merge per-sample results

Reads all per-sample `final_prediction_summary.tsv` files produced by PhaBOX2, removes rows where `Pred == 'filtered'`, and concatenates everything into a single TSV. It also enriches each row with:

- `sample` — the sample name (from the directory name).
- `MAG_mapping` — GTDB-tk taxonomic classification if the contig was binned by MetaBAT2; empty otherwise.

Two output files are written: one containing all predictions and a second (`combined_phabox_results_virus_only.tsv`) restricted to `Pred == 'virus'`.

**Hard-coded paths** (edit at the top of `main()`):

| Path variable | Points to |
|---|---|
| `phabox_results_path` | Root directory of PhaBOX2 results (`phabox_results/`) |
| `metabat2_base_path` | MetaBAT2 bin files, one sub-directory per sample |
| `gtdbtk_path` | GTDB-tk `gtdbtk.bac120.summary.tsv` |
| `output_path` | Destination for the merged TSV |

**Usage:**
```bash
python create_full_phabox_results.py
```

**Output:** `combined_virus_phabox_results.tsv` and `combined_phabox_results_virus_only.tsv`.

---

### 3. `create_full_phabox_results_no_low.py` — Remove low-confidence calls

Reads `combined_phabox_results_virus_only.tsv` and drops every row where `PhaMerConfidence` is `'low-confidence; please run contamination detection task'`, keeping only high- and medium-confidence virus calls.

**Hard-coded paths** (edit at the top of `main()`):

| Path variable | Points to |
|---|---|
| `phabox_results_path` | `combined_phabox_results_virus_only.tsv` |
| `output_path` | Destination (`combined_phabox_results_virus_only_high_confidence.tsv`) |

**Usage:**
```bash
python create_full_phabox_results_no_low.py
```

**Output:** `combined_phabox_results_virus_only_high_confidence.tsv`

---

### 4. `phabox_to_corrected_rl_table.py` — Build relative abundance table

Converts per-contig PhaBOX2 calls into a wide-format relative abundance table (samples × full taxonomy strings) that matches the format used elsewhere in the project. Key design decisions are documented extensively in the script's docstring, but in brief:

- **Taxonomy:** PhaBOX2's `Lineage` column often skips ranks mid-string (~44% of contigs). Every missing rank is filled in as `unclassified` to produce clean 10-level strings (`k__|cl__|ki__|p__|c__|o__|f__|sf__|g__|s__`).
- **Abundance weight:** Relative abundance is calculated as each taxon's share of total assembled viral contig *length* in that sample (validated against the project's existing table: r = 1.0000). Coverage × length and raw contig count are available as alternatives via `WEIGHT_BY` at the top of the script but will not reproduce existing table values.

**Usage:**
```bash
# Default input/output paths
python phabox_to_corrected_rl_table.py

# Custom paths
python phabox_to_corrected_rl_table.py path/to/input.tsv -o path/to/output.tsv
```

**Output:** Wide-format TSV where each row is a sample, each column is a full taxonomy string, and each cell is relative abundance (%). All rows sum to 100%.

---

## Visualisation — Python

Both Python visualisation scripts share common helper functions (`normalize_sample_name`, `extract_level`, `find_species_column`) and expect the same upstream files. Edit the `INPUT_PATH`, `PHAGE_RESULTS_PATH`, and `OUTPUT_DIR` path constants near the top of each file before running.

**Common input files:**

| File | Description |
|---|---|
| `merged_mpa4_MOBILE.tsv` | MetaPhlAn4 bacterial species profiles (samples × species) |
| `combined_phabox_results_virus_only_high_confidence.tsv` | High-confidence virus calls from step 3 |

---

### `lcrispatus_to_gvag_phabox.py` — *L. crispatus* vs *G. vaginalis* scatter plots

Produces scatter plots with *L. crispatus* relative abundance on the x-axis and *G. vaginalis* on the y-axis, one point per sample. Three plot variants are generated:

- **Phage count coloured** — points scaled and coloured by the number of high-confidence phage contigs in that sample.
- **No colour** — plain grey scatter.
- **Cluster coloured** — points coloured by sample cluster assignments loaded from `cluster_assignments.tsv`.

A facet version comparing the MOBILE cohort against the OriGiN cohort side-by-side is produced if `merged_mpa4_OriGiN.tsv` is present.

**Additional input:** `cluster_assignments.tsv` (columns: `SampleID`, `Cluster`) — optional; if absent, the cluster plot falls back to grey.

**Usage:**
```bash
python lcrispatus_to_gvag_phabox.py
```

**Output directory:** `~/lab/Projects/MOBILE/Phages/crispatus_focus/`

---

### `crispatus_to_gvag_clusters_heatmap.py` — Phage genus × sample heatmap

Builds a heatmap with phage genera (rows, hierarchically clustered) against samples (columns, grouped by *L. crispatus* / *G. vaginalis* co-occurrence and sub-clustered within each group). Genera are filtered to those present in ≥ 5% of samples using a pre-computed viral relative abundance table.

Samples are assigned to one of four co-occurrence groups (threshold: 10% relative abundance):

| Colour | Group |
|---|---|
| Red | Both < 10% |
| Green | *L. crispatus* ≥ 10%, *G. vaginalis* < 10% |
| Blue | *G. vaginalis* ≥ 10%, *L. crispatus* < 10% |
| Purple | Both ≥ 10% |

**Additional inputs:**

| File | Description |
|---|---|
| `viral_relative_abundance.tsv` | Viral relative abundance table used for prevalence filtering |

**Usage:**
```bash
python crispatus_to_gvag_clusters_heatmap.py
```

**Output:** `crispatus_focus/phage_genus_by_sample_heatmap.png` and `crispatus_focus/phage_genus_by_sample_counts.tsv`

---

## Visualisation — R

All R scripts must be run from the directory containing the input TSV files (or with paths adjusted at the top of each script). Every script sources `paper_theme.R` on its first line — make sure this file is in the same working directory.

### `paper_theme.R` — Shared design system

Not run directly; sourced by every other R script. Defines:

- `theme_paper()` — a `ggplot2` theme based on `theme_classic` with publication-ready font sizes and colours.
- `SPECIES_PALETTE` — named colour vector for *L. crispatus* (amber gold), *L. iners* (teal), *G. vaginalis* (deep crimson), and Other (slate grey).
- `COOCCUR_PALETTE` — four-level co-occurrence group colours.
- `BINARY_PALETTE` — two-level crispatus-dominated vs. other.
- `save_plot()` / `save_marginal()` — helpers that save both `.pdf` (cairo) and `.png` (300 dpi) versions of every plot.

---

### Common input files (R scripts)

| File | Description |
|---|---|
| `viral_relative_abundance_corrected.tsv` | Viral relative abundance table (output of script 4) |
| `merged_mpa4_MOBILE.tsv` | MetaPhlAn4 bacterial species profiles |

---

### `viral_dimred_corrected.R` — Baseline viral dimensionality reduction

Applies a 5% prevalence filter, computes Bray-Curtis dissimilarity, and runs t-SNE and UMAP. Points are coloured uniformly (no metadata overlay).

**R packages:** `vegan`, `ggplot2`, `Rtsne`, `uwot`

**Output directory:** `viral_dimred_corrected_plots/`  
**Output files:** `tsne_corrected.{pdf,png}`, `umap_corrected.{pdf,png}`, `embedding_coordinates.tsv`

---

### `viral_dimred_by_dominant_bacteria.R` — Dim-reduction coloured by dominant species

Same Bray-Curtis / t-SNE / UMAP / PCoA workflow as above, but each sample is coloured by its dominant bacterial species (*L. crispatus*, *L. iners*, *G. vaginalis*, or Other). The PCoA plot additionally shows centroid arrows.

**R packages:** `vegan`, `ggplot2`, `Rtsne`, `uwot`, `ggExtra`, `ggrepel`

**Output directory:** `viral_dimred_by_dominant_bacteria_plots/`  
**Output files:** `{tsne,umap,pcoa}_viral_by_dominant_bacteria.{pdf,png}`, marginal density versions, `viral_embedding_with_dominant_bacteria.tsv`

---

### `viral_dimred_by_crispatus_gvag_groups.R` — Dim-reduction coloured by LC/GV co-occurrence

Identical to the above, but samples are grouped by the four *L. crispatus* / *G. vaginalis* co-occurrence categories (threshold: 10% relative abundance) defined in `paper_theme.R`.

**R packages:** `vegan`, `ggplot2`, `Rtsne`, `uwot`, `ggExtra`, `ggrepel`

**Output directory:** `viral_dimred_by_crispatus_gvag_groups_plots/`  
**Output files:** `{tsne,umap,pcoa}_viral_crispatus_gvag_groups.{pdf,png}`, marginal density versions, `viral_embedding_with_crispatus_gvag_groups.tsv`, `crispatus_gvag_groups.tsv`

---

### `viral_classification_completeness_vs_bacterial_dominance.R` — Named-species virome fraction

For each sample, computes the fraction of the virome assigned to a named species (i.e. the species-level taxonomy column does not end in `s__unclassified`) as well as named-species richness. Produces:

1. Violin + box plots of % named virome by dominant bacterial species, with Kruskal–Wallis and pairwise Wilcoxon tests.
2. Violin + box plots of named-species richness by dominant bacterial species.
3. Scatter plot of PCoA 1 vs. % named virome with a LOESS trend and Spearman ρ annotation.

**R packages:** `vegan`, `ggplot2`, `ggpubr`

**Output directory:** `viral_classification_completeness_plots/`

---

### `pcoa1_vs_pct_named_by_cooccurrence.R` — PCoA 1 vs. % named virome by co-occurrence group

Scatter plot of the first PCoA axis (Bray-Curtis on viral abundances, 5% prevalence filter) against the percentage of each sample's virome assigned to a named species, with points coloured by *L. crispatus* / *G. vaginalis* co-occurrence group.

**R packages:** `vegan`, `ggplot2`

**Output directory:** `pcoa1_vs_pct_named_by_cooccurrence_plots/`  
**Output files:** `pcoa1_vs_pct_named_by_cooccurrence.{pdf,png}`, `pcoa1_vs_pct_named_by_cooccurrence.tsv`

---

### `viral_unclassified_summary.R` — Unclassified abundance by taxonomy rank

For each rank from Realm (`cl__`) through Species (`s__`), tallies the fraction of each sample's virome landing on an `unclassified` node at that rank. Produces:

1. Bar plot of mean ± SE unclassified abundance per rank.
2. Box plot of per-sample distributions per rank.

**R packages:** `ggplot2`, `dplyr`, `tidyr`

**Output directory:** `viral_unclassified_summary/`  
**Output files:** `mean_unclassified_by_rank.{pdf,png,tsv}`, `per_sample_unclassified_boxplot.{pdf,png}`, `per_sample_unclassified_by_rank.tsv`

---

### `lactobacillus_phage_vs_dominance.R` — Lactobacillus-named phage abundance

Identifies phage species with "Lactobacillus" in the species name and quantifies their abundance and richness per sample. Also counts per-sample Lactobacillus-named phage contigs from the raw PhaBOX2 contig table. Produces:

1. Violin + box of % Lactobacillus-named phage abundance by dominant bacterial species.
2. Violin + box of Lactobacillus-named phage species richness by dominant bacterial species.
3. Scatter of *L. crispatus* relative abundance vs. Lactobacillus-named phage abundance with a LOESS trend and Spearman ρ.
4. Box + jitter of Lactobacillus-named phage contig count by dominant bacterial species.

**Additional input:** `combined_phabox_results_virus_only_high_confidence.tsv` (contig-level, for plot 4)

**R packages:** `ggplot2`, `ggpubr`

**Output directory:** `lactobacillus_phage_vs_dominance_plots/`

---

## Recommended execution order

```
# 1. HPC — submit PhaBOX2 jobs
sbatch run_phabox.sh

# 2–4. Python preprocessing (run on the same server or locally after copying results)
python create_full_phabox_results.py
python create_full_phabox_results_no_low.py
python phabox_to_corrected_rl_table.py

# 5–6. Python visualisations
python lcrispatus_to_gvag_phabox.py
python crispatus_to_gvag_clusters_heatmap.py

# 7–13. R visualisations (from the directory containing the input TSVs)
Rscript viral_dimred_corrected.R
Rscript viral_dimred_by_dominant_bacteria.R
Rscript viral_dimred_by_crispatus_gvag_groups.R
Rscript viral_classification_completeness_vs_bacterial_dominance.R
Rscript pcoa1_vs_pct_named_by_cooccurrence.R
Rscript viral_unclassified_summary.R
Rscript lactobacillus_phage_vs_dominance.R
```

---

## Dependencies

**Python (≥ 3.9):** `pandas`, `numpy`, `matplotlib`, `scipy`

**R (≥ 4.2):** `ggplot2`, `vegan`, `Rtsne`, `uwot`, `ggExtra`, `ggrepel`, `ggpubr`, `dplyr`, `tidyr`

**External tools:** [PhaBOX2](https://github.com/KennthShang/PhaBOX) (GPU recommended), [MetaBAT2](https://bitbucket.org/berkeleylab/metabat), [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk), [MetaPhlAn4](https://github.com/biobakery/MetaPhlAn)