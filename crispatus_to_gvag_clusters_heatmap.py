from pathlib import Path
import re

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.colors import ListedColormap, LogNorm, Normalize
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram

# Larger default text sizes for all plots
plt.rcParams.update({
    "font.size": 14,
    "axes.titlesize": 18,
    "axes.labelsize": 16,
    "xtick.labelsize": 10,
    "ytick.labelsize": 12,
    "legend.fontsize": 11,
    "figure.titlesize": 18,
})

INPUT_PATH = Path("~/lab/Projects/MOBILE/Analysis/Other_cohorts/mpa4/merged_outputs/merged_mpa4_MOBILE.tsv").expanduser()
PHAGE_RESULTS_PATH = Path("~/lab/Projects/MOBILE/Phages/combined_phabox_results_virus_only_high_confidence.tsv").expanduser()
VIRAL_REL_ABUND_PATH = Path("~/lab/Projects/MOBILE/Phages/viral_relative_abundance.tsv").expanduser()
OUTPUT_DIR = Path("~/lab/Projects/MOBILE/Phages/crispatus_focus").expanduser()


def extract_level(tax_str):
    parts = str(tax_str).strip().split('|')
    if not parts:
        return None

    last = parts[-1]
    if last.startswith("s__") and len(last) > 3:
        return last[3:]

    if str(tax_str).startswith("s__") and len(str(tax_str)) > 3:
        return str(tax_str)[3:]

    return None


def normalize_sample_name(sample_name: str) -> str:
    """Normalizes sample name by removing batch prefixes and vaginal suffixes."""
    base_name = str(sample_name)
    if "YASLAB-001-" in base_name:
        base_name = base_name.replace("YASLAB-001-", "")
    base_name = base_name.replace("-", ".")
    base_name = re.sub(r"[._-]vag.*$", "", base_name, flags=re.IGNORECASE)
    return base_name


def normalize_name(name: str) -> str:
    if name is None:
        return ""
    return name.lower().replace("_", " ").strip()


def log_sample_count(label: str, values) -> None:
    count = pd.Index(values).nunique()
    print(f"{label}: {count} samples")


def extract_taxonomy_level(tax_str, level: str):
    parts = str(tax_str).strip().split(';')
    if not parts:
        return None

    prefix = f"{level}:"
    for part in reversed(parts):
        if part.startswith(prefix) and len(part) > len(prefix):
            return part[len(prefix):]

    return None


def extract_genus_from_lineage(tax_str):
    genus = extract_taxonomy_level(tax_str, "genus")
    if genus:
        return genus
    species = extract_taxonomy_level(tax_str, "species")
    if species:
        species = species.replace("_", " ").strip()
        parts = species.split()
        return " ".join(parts[:2]) if parts else None
    return None


def extract_genus_from_mpa_column(tax_str):
    parts = str(tax_str).strip().split('|')
    if not parts:
        return None
    for part in reversed(parts):
        if part.startswith("g__") and len(part) > 3:
            return part[3:]
        if part.startswith("genus:") and len(part) > 6:
            return part[6:]
    return None


def find_species_column(df: pd.DataFrame, target: str) -> str:
    target_norm = normalize_name(target)
    matches = [col for col in df.columns if normalize_name(extract_level(col)) == target_norm]
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        raise ValueError(f"Multiple matches found for {target}: {matches}")
    raise ValueError(f"Could not find species column for '{target}'")


def find_lineage_column(columns) -> str:
    cols = list(columns)
    candidates = [c for c in cols if "lineage" in c.lower()]
    if not candidates:
        return ""

    preferred_keys = ["lineage", "genus"]
    for key in preferred_keys:
        for col in cols:
            if key in col.lower():
                return col
    return candidates[0]


def cluster_samples_within_group(counts: pd.DataFrame, samples: list):
    if len(samples) <= 1:
        return samples, None
    data = counts[samples].T
    link = linkage(data, method="average", metric="euclidean")
    order = leaves_list(link)
    ordered = [samples[i] for i in order]
    ddata = dendrogram(link, no_plot=True)
    return ordered, ddata


# Load raw table
raw_df = pd.read_csv(INPUT_PATH, sep="\t", index_col=0)

# Make orientation robust: convert to rows=samples, cols=species.
if raw_df.index.astype(str).str.endswith(".Vag").any():
    mpa4_df = raw_df.copy()
elif raw_df.columns.astype(str).str.endswith(".Vag").any():
    mpa4_df = raw_df.T
else:
    mpa4_df = raw_df.T

log_sample_count("MPA4 samples (before vaginal filter)", mpa4_df.index)

# Keep vaginal samples only
mpa4_df = mpa4_df[mpa4_df.index.astype(str).str.contains(".Vag")].copy()
mpa4_df.index = mpa4_df.index.map(normalize_sample_name)
mpa4_df.index.name = "sample"

log_sample_count("MPA4 samples (after vaginal filter)", mpa4_df.index)

# # Keep only species-level columns where taxonomy ends with s__...
# species_cols = [col for col in mpa4_df.columns if extract_level(col) is not None]
# mpa4_df = mpa4_df[species_cols].copy()

# Ensure numeric abundances
mpa4_df = mpa4_df.apply(pd.to_numeric, errors="coerce").fillna(0)

# Resolve species columns for clustering
crispatus_col = find_species_column(mpa4_df, "Lactobacillus crispatus")
gardnerella_col = find_species_column(mpa4_df, "Gardnerella vaginalis")

# Determine threshold scale (percent vs fraction)
try:
    max_val = mpa4_df[[crispatus_col, gardnerella_col]].max().max()
except Exception:
    max_val = 100
threshold = 0.1 if max_val <= 1 else 10

lc_high = mpa4_df[crispatus_col] >= threshold
gv_high = mpa4_df[gardnerella_col] >= threshold

cluster_by_sample = pd.Series(1, index=mpa4_df.index)
cluster_by_sample[(lc_high) & (~gv_high)] = 2
cluster_by_sample[(~lc_high) & (gv_high)] = 3
cluster_by_sample[(lc_high) & (gv_high)] = 4

# Load phage data
if not PHAGE_RESULTS_PATH.exists():
    raise SystemExit(f"Phage results not found at {PHAGE_RESULTS_PATH}")

phage_df = pd.read_csv(PHAGE_RESULTS_PATH, sep='\t')

print(f"Loaded {len(phage_df)} phage records from {PHAGE_RESULTS_PATH}")

if 'PhaMerConfidence' in phage_df.columns:
    phage_df = phage_df[phage_df['PhaMerConfidence'] == 'high-confidence'].copy()

print(f"Loaded {len(phage_df)} phage records (after confidence filter)")

prok_col = 'Prokaryotic virus (Bacteriophages and Archaeal virus)'
if prok_col in phage_df.columns:
    phage_df = phage_df[
        phage_df[prok_col].astype(str).str.strip().str.upper() == 'Y'
    ].copy()
else:
    print(f"Warning: Column '{prok_col}' not found; no prokaryotic virus filter applied.")

print(f"Loaded {len(phage_df)} phage records (after prokaryotic virus filter)")

if 'sample' not in phage_df.columns:
    raise SystemExit("Phage results are missing the 'sample' column")

phage_df['sample'] = phage_df['sample'].apply(normalize_sample_name)
lineage_col = find_lineage_column(phage_df.columns)
if not lineage_col:
    raise SystemExit("No lineage column found in phage results")

print(f"Loaded {len(phage_df)} phage records (after lineage column filter)")

log_sample_count("Phage samples (before MPA4 match)", phage_df['sample'])

phage_df['lineage_label'] = phage_df[lineage_col].apply(extract_genus_from_lineage)
print(f"Extracted lineage labels for {phage_df['lineage_label'].nunique()} unique genera")
phage_df = phage_df.dropna(subset=['lineage_label']).copy()
print(f"Loaded {len(phage_df)} phage records (after lineage label extraction)")
phage_df = phage_df[phage_df['sample'].isin(mpa4_df.index)].copy()

log_sample_count("Phage samples (after MPA4 match)", phage_df['sample'])

print(f"Loaded {len(phage_df)} phage records (after MPA4 match)")

print(f"Loaded {len(phage_df)} phage records (after prevalence filter)")

if phage_df.empty:
    raise SystemExit("No phage records remain after filtering")

# Filter phage genera by prevalence from viral relative abundance (>= 5% samples)
if not VIRAL_REL_ABUND_PATH.exists():
    raise SystemExit(f"Viral relative abundance not found at {VIRAL_REL_ABUND_PATH}")

viral_rel_df = pd.read_csv(VIRAL_REL_ABUND_PATH, sep='\t', index_col=0)
if viral_rel_df.empty:
    raise SystemExit("Viral relative abundance table is empty")

viral_rel_df.index = viral_rel_df.index.map(normalize_sample_name)
log_sample_count("Viral rel abundance samples (before MPA4 match)", viral_rel_df.index)
viral_rel_df = viral_rel_df[viral_rel_df.index.isin(mpa4_df.index)].copy()
if viral_rel_df.empty:
    raise SystemExit("No viral relative abundance samples match the vaginal sample set")

log_sample_count("Viral rel abundance samples (after MPA4 match)", viral_rel_df.index)

genus_cols = []
genus_labels = []
for col in viral_rel_df.columns:
    genus = extract_genus_from_mpa_column(col)
    if not genus:
        continue
    if "unclassified" in genus.lower():
        continue
    genus_cols.append(col)
    genus_labels.append(genus)

viral_rel_df = viral_rel_df[genus_cols]
if viral_rel_df.empty:
    raise SystemExit("No genus-level columns found in viral relative abundance table")

viral_rel_df = viral_rel_df.apply(pd.to_numeric, errors="coerce").fillna(0)
genus_abund = viral_rel_df.T.groupby(genus_labels).sum().T
prevalence = (genus_abund > 0).sum(axis=0) / len(genus_abund) * 100.0
prevalence_map = {normalize_name(k): v for k, v in prevalence.items()}

prevalence_threshold = 5.0
log_sample_count("Phage samples (before prevalence filter)", phage_df['sample'])
phage_df = phage_df[
    phage_df['lineage_label'].apply(
        lambda g: prevalence_map.get(normalize_name(g), 0.0) >= prevalence_threshold
    )
].copy()

log_sample_count("Phage samples (after prevalence filter)", phage_df['sample'])

if phage_df.empty:
    raise SystemExit("No phage records remain after prevalence filtering")

# Build genus-by-sample matrix
counts = pd.crosstab(phage_df['lineage_label'], phage_df['sample'])
log_sample_count("Counts samples (from crosstab)", counts.columns)
counts = counts.reindex(columns=mpa4_df.index, fill_value=0)
log_sample_count("Counts samples (after reindex to MPA4)", counts.columns)
counts = counts[counts.sum(axis=1) > 0]
counts = counts.loc[:, counts.sum(axis=0) > 0]
log_sample_count("Counts samples (after drop zero columns)", counts.columns)

if counts.empty:
    raise SystemExit("No genus counts remain after filtering")

# Sort columns: group by cluster in legend order, then cluster within each group
col_cluster = cluster_by_sample.reindex(counts.columns)
if col_cluster.isna().any():
    col_cluster = col_cluster.fillna(1)

cluster_order = [1, 2, 3, 4]
ordered_samples = []
dendro_infos = []
offset = 0
for cluster_id in cluster_order:
    cluster_samples = [s for s in counts.columns if col_cluster.get(s) == cluster_id]
    if not cluster_samples:
        continue
    ordered, ddata = cluster_samples_within_group(counts, cluster_samples)
    dendro_infos.append({"offset": offset, "ddata": ddata, "size": len(ordered)})
    ordered_samples.extend(ordered)
    offset += len(ordered)

if not ordered_samples:
    raise SystemExit("No samples remain after clustering")

counts = counts.loc[:, ordered_samples]

row_ddata = None
if len(counts.index) > 1:
    row_link = linkage(counts.values, method="average", metric="euclidean")
    row_order = leaves_list(row_link)
    counts = counts.iloc[row_order, :]
    row_ddata = dendrogram(row_link, no_plot=True, orientation="left")

samples = counts.columns.tolist()
cluster_values = cluster_by_sample.reindex(samples).fillna(1).astype(int).values
sample_count = len(samples)
row_count = len(counts.index)

# Plot heatmap with cluster annotation bar
fig_w = max(10, 0.2 * len(samples))
fig_h = max(7, 0.3 * len(counts) + 1.5)
fig = plt.figure(figsize=(fig_w, fig_h))
gs = fig.add_gridspec(
    nrows=3,
    ncols=2,
    height_ratios=[1, 4, 0.25],
    width_ratios=[1, 0.04],
    hspace=0.05,
    wspace=0.08,
)
ax_dendro = fig.add_subplot(gs[0, 0])
ax = fig.add_subplot(gs[1, 0])
ax_bar = fig.add_subplot(gs[2, 0])
cax = fig.add_subplot(gs[1, 1])
fig.suptitle("Phage genus by sample", y=0.98)

cluster_colors = ["#e74c3c", "#6cc36c", "#4b78c2", "#8e5bb7"]
cluster_cmap = ListedColormap(cluster_colors)
ax_bar.imshow([cluster_values], aspect='auto', cmap=cluster_cmap, vmin=1, vmax=4)
ax_bar.set_yticks([])
ax_bar.set_xticks([])
ax_bar.set_ylabel("Cluster", rotation=0, labelpad=30, va="center")

max_d = 0
for info in dendro_infos:
    ddata = info["ddata"]
    if not ddata:
        continue
    offset = info["offset"]
    for xs, ys in zip(ddata["icoord"], ddata["dcoord"]):
        xs_mapped = [(x - 5) / 10 + offset for x in xs]
        ax_dendro.plot(xs_mapped, ys, color="#333333", linewidth=0.6)
        max_d = max(max_d, max(ys))
ax_dendro.set_xlim(-0.5, sample_count - 0.5)
ax_dendro.set_ylim(0, max_d * 1.05 if max_d > 0 else 1)
ax_dendro.axis("off")


heat_data = counts.values.astype(float)
heat_data = np.where(heat_data == 0, np.nan, heat_data)

cmap = plt.get_cmap('Oranges')
cmap.set_bad('white')
max_heat = np.nanmax(heat_data) if np.isfinite(np.nanmax(heat_data)) else 1

if max_heat >= 10:
    norm = LogNorm(vmin=1, vmax=max_heat)
else:
    norm = Normalize(vmin=0, vmax=max(1, max_heat))

im = ax.imshow(heat_data, aspect='auto', cmap=cmap, norm=norm)
fig.colorbar(im, cax=cax, label='Phage count')

ax.set_xticks([])

row_step = max(1, row_count // 60)
yticks = list(range(0, row_count, row_step))
ax.set_yticks(yticks)
ax.set_yticklabels([counts.index[i] for i in yticks])

ax.set_xticks(np.arange(-0.5, sample_count, 1), minor=True)
ax.set_yticks(np.arange(-0.5, row_count, 1), minor=True)
ax.grid(which="minor", color="#d0d0d0", linestyle="-", linewidth=0.3)
ax.tick_params(which="minor", bottom=False, left=False)
ax_bar.set_xlim(-0.5, sample_count - 0.5)

ax.set_xlabel("")
ax.set_ylabel("Phage genus")

if threshold < 1:
    threshold_label = f"{int(threshold * 100)}%"
else:
    threshold_label = f"{int(threshold)}%"

legend_labels = {
    1: f"Both < {threshold_label}",
    2: f"L. crispatus >= {threshold_label}, G. vaginalis < {threshold_label}",
    3: f"G. vaginalis >= {threshold_label}, L. crispatus < {threshold_label}",
    4: f"Both >= {threshold_label}",
}
legend_order = [1, 2, 3, 4]
legend_patches = [
    Patch(facecolor=cluster_colors[i - 1], edgecolor="none", label=legend_labels[i])
    for i in legend_order
]
ax_bar.legend(
    handles=legend_patches,
    title="Relative abundance group",
    loc="upper left",
    bbox_to_anchor=(1.01, 1.0),
    frameon=False,
)
ax_bar.set_xlabel("Samples", labelpad=10)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
out_path = OUTPUT_DIR / "phage_genus_by_sample_heatmap.png"
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(out_path, dpi=300, bbox_inches="tight")
counts.to_csv(OUTPUT_DIR / "phage_genus_by_sample_counts.tsv", sep='\t')
print(f"Saved heatmap to: {out_path}")
