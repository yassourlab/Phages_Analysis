from pathlib import Path
import re

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D


# Larger default text sizes for all plots
plt.rcParams.update({
    "font.size": 15,
    "axes.titlesize": 18,
    "axes.labelsize": 16,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 14,
    "figure.titlesize": 18,
})

INPUT_PATH = Path("~/lab/Projects/MOBILE/Analysis/Other_cohorts/mpa4/merged_outputs/merged_mpa4_MOBILE.tsv").expanduser()
ORIGIN_INPUT_PATH = Path("~/lab/Projects/MOBILE/Analysis/Other_cohorts/mpa4/merged_outputs/merged_mpa4_OriGiN.tsv").expanduser()
PHAGE_RESULTS_PATH = Path("~/lab/Projects/MOBILE/Phages/combined_phabox_results_virus_only_high_confidence.tsv").expanduser()
CLUSTER_ASSIGNMENTS_PATH = Path("~/lab/Projects/MOBILE/Phages/Analysis/cluster_analysis/cluster_assignments.tsv").expanduser()
OUTPUT_DIR = Path("~/lab/Projects/MOBILE/Phages/crispatus_focus").expanduser()

colors = {"gvag": "#e0262c", "lcrispatus": "#eeb235"}
grid_color = "#1f77b4"
cluster_colors = {
    1: "#e0262c",
    2: "#1f77b4",
}
cluster_alpha = 0.7
no_cluster_alpha = 0.5

# Extract species level from taxonomic strings that end with s__...
def extract_level(tax_str):
    parts = str(tax_str).strip().split('|')
    if not parts:
        return None

    last = parts[-1]
    if last.startswith("s__") and len(last) > 3:
        return last[3:]

    # Also handle values that are just s__species without taxonomy prefixes.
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


def find_species_column(df: pd.DataFrame, target: str, allow_partial: bool = False) -> str:
    target_norm = normalize_name(target)
    matches = []
    for col in df.columns:
        level = extract_level(col)
        label = level if level is not None else str(col)
        label_norm = normalize_name(label)
        if allow_partial:
            if target_norm in label_norm:
                matches.append(col)
        else:
            if label_norm == target_norm:
                matches.append(col)
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        raise ValueError(f"Multiple matches found for {target}: {matches}")
    raise ValueError(f"Could not find species column for '{target}'")


def find_species_column_optional(df: pd.DataFrame, target: str, allow_partial: bool = False):
    try:
        return find_species_column(df, target, allow_partial=allow_partial)
    except ValueError as exc:
        print(f"Warning: {exc}")
        return None


def species_label(col_name: str) -> str:
    level = extract_level(col_name)
    return level if level is not None else str(col_name)


def create_axes_with_optional_cbar(
    axes_size_in: tuple = (5.5, 4.0),
    margins_in: dict = None,
    with_cbar: bool = False,
):
    """Create figure/axes with fixed axes size in inches and optional colorbar area."""
    if margins_in is None:
        margins_in = {
            "left": 1.0,
            "right": 0.4,
            "top": 0.6,
            "bottom": 0.8,
            "cbar_pad": 0.5,
            "cbar_w": 0.3,
        }

    ax_w, ax_h = axes_size_in
    left = margins_in["left"]
    right = margins_in["right"]
    top = margins_in["top"]
    bottom = margins_in["bottom"]
    cbar_pad = margins_in["cbar_pad"]
    cbar_w = margins_in["cbar_w"]

    extra_w = (2 * cbar_pad + cbar_w) if with_cbar else 0.0
    fig_w = left + ax_w + extra_w + right
    fig_h = bottom + ax_h + top

    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([
        left / fig_w,
        bottom / fig_h,
        ax_w / fig_w,
        ax_h / fig_h,
    ])

    cax = None
    if with_cbar:
        cax = fig.add_axes([
            (left + ax_w + cbar_pad) / fig_w,
            bottom / fig_h,
            (cbar_w) / fig_w,
            ax_h / fig_h,
        ])

    return fig, ax, cax


def add_percent_gridlines(ax):
    ax.set_axisbelow(True)
    x_min, x_max = ax.get_xlim()
    y_min, y_max = ax.get_ylim()

    def _step(max_val: float) -> float:
        return 0.1 if max_val <= 1.5 else 10.0

    def _positions(max_val: float) -> np.ndarray:
        step = _step(max_val)
        if max_val < step:
            return np.array([])
        end = step * np.floor(max_val / step)
        return np.arange(step, end + 1e-9, step)

    for x_pos in _positions(x_max):
        ax.axvline(x_pos, color=grid_color, alpha=0.25, linewidth=0.8, zorder=0)
    for y_pos in _positions(y_max):
        ax.axhline(y_pos, color=grid_color, alpha=0.25, linewidth=0.8, zorder=0)


def load_mpa4_table(input_path: Path) -> pd.DataFrame:
    bad_lines = []

    def _bad_line_handler(bad_line):
        bad_lines.append(bad_line)
        return None

    try:
        raw_df = pd.read_csv(input_path, sep="\t", comment="#")
    except Exception as exc:
        print(f"Warning: read_csv failed with C engine ({exc}); retrying with Python engine.")
        raw_df = pd.read_csv(
            input_path,
            sep="\t",
            comment="#",
            engine="python",
            on_bad_lines=_bad_line_handler,
        )
        if bad_lines:
            OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
            log_path = OUTPUT_DIR / f"{input_path.stem}.bad_lines.tsv"
            with log_path.open("w", encoding="utf-8") as handle:
                for fields in bad_lines:
                    handle.write("\t".join(fields))
                    handle.write("\n")
            sample_line = "\t".join(bad_lines[0])
            if len(sample_line) > 200:
                sample_line = f"{sample_line[:200]}..."
            print(f"Warning: skipped {len(bad_lines)} malformed lines; wrote {log_path}")
            print(f"Example bad line: {sample_line}")

    if "clade_name" in raw_df.columns:
        raw_df = raw_df.set_index("clade_name")
    else:
        raw_df = raw_df.set_index(raw_df.columns[0])

    column_taxa_hits = sum(extract_level(col) is not None for col in raw_df.columns)
    index_taxa_hits = sum(extract_level(idx) is not None for idx in raw_df.index)
    if column_taxa_hits >= index_taxa_hits:
        mpa4_df = raw_df.copy()
    else:
        mpa4_df = raw_df.T.copy()

    if mpa4_df.index.astype(str).str.contains(".Vag").any():
        mpa4_df = mpa4_df[mpa4_df.index.astype(str).str.contains(".Vag")].copy()

    mpa4_df.index = mpa4_df.index.map(normalize_sample_name)
    mpa4_df.index.name = "sample"
    mpa4_df.columns = [str(col).strip() for col in mpa4_df.columns]

    species_cols = [col for col in mpa4_df.columns if extract_level(col) is not None]
    if species_cols:
        mpa4_df = mpa4_df[species_cols].copy()

    mpa4_df = mpa4_df.apply(pd.to_numeric, errors="coerce").fillna(0)
    if mpa4_df.columns.duplicated().any():
        mpa4_df = mpa4_df.T.groupby(level=0).sum().T

    max_val = mpa4_df.max().max()
    if max_val <= 1.2:
        mpa4_df = mpa4_df * 100.0

    return mpa4_df


def plot_scatter_by_phage_count(
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    output_path: Path,
    color_by_phage: bool = True,
    xy_limits: tuple = None,
):
    fig, ax, cax = create_axes_with_optional_cbar(with_cbar=color_by_phage)

    if not color_by_phage:
        ax.scatter(
            df[x_col],
            df[y_col],
            s=100,
            alpha=0.6,
            c='grey',
            marker='o',
            edgecolors='none',
        )
    else:
        # Separate data into no-phage and with-phage groups
        no_phage_df = df[df['phage_count'] == 0]
        with_phage_df = df[df['phage_count'] > 0]
        ax.scatter(
            no_phage_df[x_col],
            no_phage_df[y_col],
            s=100,
            alpha=0.6,
            c='grey',
            marker='o',
            label=f"No phages",
            edgecolors="none",
        )
        print(f"Samples with no phages: {len(no_phage_df)}")
        print(f"Samples with phages: {len(with_phage_df)}")

        # Plot with-phage samples with a red gradient
        if not with_phage_df.empty:
            max_phages = with_phage_df['phage_count'].max()
            norm = Normalize(vmin=1, vmax=max_phages if max_phages > 1 else 2)
            cmap = plt.get_cmap("Reds")
            scatter_for_cbar = ax.scatter(
                with_phage_df[x_col],
                with_phage_df[y_col],
                s=110,
                alpha=0.8,
                c=with_phage_df['phage_count'],
                cmap=cmap,
                norm=norm,
                marker='o',
                edgecolors="black",
                linewidth=0.5,
            )
            
            # Add a color bar
            cbar = fig.colorbar(scatter_for_cbar, cax=cax, label='Number of Phages')
            if max_phages > 0:
                cbar.set_ticks(np.linspace(1, max_phages, num=min(int(max_phages), 10), dtype=int))
            
            # Add legend to indicate grey means no-phage
            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles, labels, loc='upper right', framealpha=0.9)
            
    
    if color_by_phage:
        ax.set_title(
            f"Co-occurrence of G. vaginalis vs L. crispatus\n"
            f"Colored by Phage Count"
        )
    else:
        ax.set_title(
            f"Co-occurrence of G. vaginalis vs L. crispatus"
        )
    ax.set_xlabel("L. crispatus", color=colors["lcrispatus"], fontweight="bold")
    ax.set_ylabel("G. vaginalis", color=colors["gvag"], fontweight="bold")

    # Apply consistent axis limits if provided
    if xy_limits is not None:
        xmin, xmax, ymin, ymax = xy_limits
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)

    add_percent_gridlines(ax)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)


def plot_scatter_by_cluster(
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    cluster_col: str,
    output_path: Path,
    xy_limits: tuple = None,
):
    fig, ax, _ = create_axes_with_optional_cbar(with_cbar=False)

    cluster_series = pd.to_numeric(df[cluster_col], errors="coerce")
    unique_clusters = sorted(cluster_series.dropna().unique())
    cmap = plt.get_cmap("tab10")

    for idx, cluster_id in enumerate(unique_clusters):
        try:
            cluster_key = int(cluster_id)
        except (TypeError, ValueError):
            cluster_key = None
        swap_key = {1: 2, 2: 1}.get(cluster_key, cluster_key)
        cluster_color = cluster_colors.get(swap_key, cmap(idx % cmap.N))
        subset = df[cluster_series == cluster_id]
        ax.scatter(
            subset[x_col],
            subset[y_col],
            s=110,
            alpha=cluster_alpha,
            c=[cluster_color],
            marker="o",
            edgecolors="black",
            linewidth=0.4,
            label=f"Cluster {int(cluster_id)}",
        )

    no_cluster_df = df[cluster_series.isna()]
    if not no_cluster_df.empty:
        ax.scatter(
            no_cluster_df[x_col],
            no_cluster_df[y_col],
            s=100,
            alpha=no_cluster_alpha,
            c="grey",
            marker="o",
            edgecolors="none",
            label="No cluster",
        )

    ax.set_title(
        "Co-occurrence of G. vaginalis vs L. crispatus\n"
        "Colored by Cluster"
    )
    ax.set_xlabel("L. crispatus", color=colors["lcrispatus"], fontweight="bold")
    ax.set_ylabel("G. vaginalis", color=colors["gvag"], fontweight="bold")

    if xy_limits is not None:
        xmin, xmax, ymin, ymax = xy_limits
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)

    if unique_clusters or not no_cluster_df.empty:
        legend_handles = []
        for cluster_id in unique_clusters:
            try:
                cluster_key = int(cluster_id)
            except (TypeError, ValueError):
                cluster_key = None
            legend_color = cluster_colors.get(cluster_key, cmap(0))
            legend_handles.append(
                Line2D(
                    [],
                    [],
                    marker="o",
                    linestyle="None",
                    markersize=9,
                    markerfacecolor=legend_color,
                    markeredgecolor="black",
                    label=f"Cluster {int(cluster_id)}",
                )
            )
        if not no_cluster_df.empty:
            legend_handles.append(
                Line2D(
                    [],
                    [],
                    marker="o",
                    linestyle="None",
                    markersize=9,
                    markerfacecolor="grey",
                    markeredgecolor="none",
                    label="No cluster",
                )
            )
        ax.legend(handles=legend_handles, loc="upper right", framealpha=0.9)

    add_percent_gridlines(ax)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)


def plot_no_color_facet(
    left_df: pd.DataFrame,
    left_x_col: str,
    left_y_col: str,
    right_df: pd.DataFrame,
    right_x_col: str,
    right_y_col: str,
    output_path: Path,
    left_title: str = "Bedouin",
    right_title: str = "USA",
):
    margins_in = {
        "left": 1.0,
        "right": 0.4,
        "top": 0.6,
        "bottom": 0.8,
        "gap": 0.6,
    }
    ax_w, ax_h = (5.5, 4.0)
    fig_w = margins_in["left"] + ax_w + margins_in["gap"] + ax_w + margins_in["right"]
    fig_h = margins_in["bottom"] + ax_h + margins_in["top"]

    fig = plt.figure(figsize=(fig_w, fig_h))
    axes = []
    for idx in range(2):
        left = margins_in["left"] + idx * (ax_w + margins_in["gap"])
        ax = fig.add_axes([
            left / fig_w,
            margins_in["bottom"] / fig_h,
            ax_w / fig_w,
            ax_h / fig_h,
        ])
        axes.append(ax)

    x_max = max(left_df[left_x_col].max(), right_df[right_x_col].max())
    y_max = max(left_df[left_y_col].max(), right_df[right_y_col].max())
    x_max = x_max if x_max > 0 else 1.0
    y_max = y_max if y_max > 0 else 1.0

    x_pad = x_max * 0.05 if x_max > 0 else 0.05
    y_pad = y_max * 0.05 if y_max > 0 else 0.05
    x_lim = (-x_pad, x_max * 1.05)
    y_lim = (-y_pad, y_max * 1.05)

    for ax, df, x_col, y_col, title in (
        (axes[0], left_df, left_x_col, left_y_col, left_title),
        (axes[1], right_df, right_x_col, right_y_col, right_title),
    ):
        ax.scatter(
            df[x_col],
            df[y_col],
            s=100,
            alpha=0.6,
            c="grey",
            marker="o",
            edgecolors="none",
        )
        ax.set_title(title)
        ax.set_xlabel("")
        ax.set_xlim(*x_lim)
        ax.set_ylim(*y_lim)
        add_percent_gridlines(ax)

    fig.supxlabel("L. crispatus", color=colors["lcrispatus"], fontweight="bold")
    axes[0].set_ylabel("G. vaginalis", color=colors["gvag"], fontweight="bold")
    axes[1].set_ylabel("")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)


# Load raw table
raw_df = pd.read_csv(INPUT_PATH, sep="\t", index_col=0)

# Make orientation robust: convert to rows=samples, cols=species.
if raw_df.index.astype(str).str.endswith(".Vag").any():
    mpa4_df = raw_df.copy()
elif raw_df.columns.astype(str).str.endswith(".Vag").any():
    mpa4_df = raw_df.T
else:
    mpa4_df = raw_df.T

# Keep vaginal samples only
mpa4_df = mpa4_df[mpa4_df.index.astype(str).str.contains(".Vag")].copy()
mpa4_df.index = mpa4_df.index.map(normalize_sample_name)
mpa4_df.index.name = "sample"


# Keep only species-level columns where taxonomy ends with s__...
species_cols = [col for col in mpa4_df.columns if extract_level(col) is not None]
mpa4_df = mpa4_df[species_cols].copy()

# Ensure numeric abundances
mpa4_df = mpa4_df.apply(pd.to_numeric, errors="coerce").fillna(0)

# Load phage data and count phages per sample
if PHAGE_RESULTS_PATH.exists():
    phage_df = pd.read_csv(PHAGE_RESULTS_PATH, sep='\t')

    def _log_phage_stats(stage: str, df: pd.DataFrame) -> None:
        sample_col = "sample"
        sample_count = df[sample_col].nunique(dropna=True) if sample_col in df.columns else 0
        print(f"[phage] {stage}: rows={len(df)}, samples={sample_count}")

    _log_phage_stats("loaded", phage_df)
    
    # Filter for high-quality phages
    if 'PhaMerConfidence' in phage_df.columns:
        phage_df = phage_df[phage_df['PhaMerConfidence'] == 'high-confidence'].copy()
        _log_phage_stats("after PhaMerConfidence", phage_df)

    # Keep only prokaryotic viruses (bacteriophages and archaeal viruses)
    prok_col = 'Prokaryotic virus (Bacteriophages and Archaeal virus)'
    if prok_col in phage_df.columns:
        phage_df = phage_df[
            phage_df[prok_col].astype(str).str.strip().str.upper() == 'Y'
        ].copy()
        _log_phage_stats("after prokaryotic virus filter", phage_df)
    else:
        print(f"Warning: Column '{prok_col}' not found; no prokaryotic virus filter applied.")
    
    phage_df.index = phage_df.index.map(normalize_sample_name)
    phage_df.index.name = "sample"
    phage_df['sample'] = phage_df['sample'].apply(normalize_sample_name)
    
    phage_counts = phage_df['sample'].value_counts().reset_index()
    phage_counts.columns = ['sample', 'phage_count']
    
    # Merge phage counts into the main dataframe
    phage_counts = phage_counts.set_index('sample')
    mpa4_df = mpa4_df.join(phage_counts, how='left')
    mpa4_df['phage_count'] = mpa4_df['phage_count'].fillna(0).astype(int)

    mpa4_sample_total = mpa4_df.index.nunique()
    mpa4_with_phage = (mpa4_df['phage_count'] > 0).sum()
    phage_sample_set = set(phage_counts.index)
    mpa4_sample_set = set(mpa4_df.index)
    missing_in_mpa4 = sorted(phage_sample_set - mpa4_sample_set)
    print(f"[phage] mpa4 samples: total={mpa4_sample_total}, with_phage={mpa4_with_phage}")
    if missing_in_mpa4:
        preview = ", ".join(missing_in_mpa4[:10])
        print(f"[phage] phage samples missing from mpa4: {len(missing_in_mpa4)} (e.g., {preview})")
    else:
        print("[phage] phage samples missing from mpa4: 0")
else:
    print(f"Warning: Phage results not found at {PHAGE_RESULTS_PATH}. All phage counts will be 0.")
    mpa4_df['phage_count'] = 0


# Load cluster assignments
cluster_col = "cluster"
if CLUSTER_ASSIGNMENTS_PATH.exists():
    cluster_df = pd.read_csv(CLUSTER_ASSIGNMENTS_PATH, sep="\t")
    if "SampleID" in cluster_df.columns and "Cluster" in cluster_df.columns:
        cluster_df = cluster_df[["SampleID", "Cluster"]].copy()
        cluster_df["sample"] = cluster_df["SampleID"].apply(normalize_sample_name)
        cluster_df = cluster_df.drop_duplicates("sample").set_index("sample")
        cluster_df = cluster_df.rename(columns={"Cluster": cluster_col})
        mpa4_df = mpa4_df.join(cluster_df[[cluster_col]], how="left")
    else:
        print(
            "Warning: cluster_assignments.tsv missing SampleID/Cluster columns; "
            "cluster plot will use grey only."
        )
        mpa4_df[cluster_col] = np.nan
else:
    print(f"Warning: Cluster assignments not found at {CLUSTER_ASSIGNMENTS_PATH}.")
    mpa4_df[cluster_col] = np.nan


# Resolve species columns
crispatus_col = find_species_column(mpa4_df, "Lactobacillus crispatus")
gardnerella_col = find_species_column(mpa4_df, "Gardnerella vaginalis")


color_plot = OUTPUT_DIR / "gvag_vs_crispatus_phage_count.png"
plot_scatter_by_phage_count(
    df=mpa4_df,
    y_col=gardnerella_col,
    x_col=crispatus_col,
    output_path=color_plot,
)
print(f"Saved plot to: {color_plot}")

no_color_plot = OUTPUT_DIR / "gvag_vs_crispatus_no_color.png"
plot_scatter_by_phage_count(
    df=mpa4_df,
    y_col=gardnerella_col,
    x_col=crispatus_col,
    output_path=no_color_plot,
    color_by_phage=False,
)


print(f"Saved plot to: {no_color_plot}")

cluster_plot = OUTPUT_DIR / "gvag_vs_crispatus_cluster.png"
plot_scatter_by_cluster(
    df=mpa4_df,
    y_col=gardnerella_col,
    x_col=crispatus_col,
    cluster_col=cluster_col,
    output_path=cluster_plot,
)
print(f"Saved plot to: {cluster_plot}")

print(f"Total vaginal samples: {len(mpa4_df)}")


origin_df = load_mpa4_table(ORIGIN_INPUT_PATH)
origin_crispatus_col = find_species_column_optional(
    origin_df,
    "Lactobacillus_crispatus",
    allow_partial=True,
)
origin_gardnerella_col = find_species_column_optional(
    origin_df,
    "Gardnerella_vaginalis",
    allow_partial=True,
)

if origin_crispatus_col is None or origin_gardnerella_col is None:
    print("Warning: OriGiN plot skipped (required species columns not found).")
else:
    origin_no_color_plot = OUTPUT_DIR / "gvag_vs_crispatus_no_color_origin.png"
    plot_scatter_by_phage_count(
        df=origin_df,
        y_col=origin_gardnerella_col,
        x_col=origin_crispatus_col,
        output_path=origin_no_color_plot,
        color_by_phage=False,
    )
    print(f"Saved plot to: {origin_no_color_plot}")
    print(f"Total OriGiN vaginal samples: {len(origin_df)}")

    facet_plot = OUTPUT_DIR / "gvag_vs_crispatus_no_color_facet.png"
    plot_no_color_facet(
        left_df=mpa4_df,
        left_x_col=crispatus_col,
        left_y_col=gardnerella_col,
        right_df=origin_df,
        right_x_col=origin_crispatus_col,
        right_y_col=origin_gardnerella_col,
        output_path=facet_plot,
    )
    print(f"Saved plot to: {facet_plot}")







