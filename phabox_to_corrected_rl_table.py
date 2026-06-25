#!/usr/bin/env python3
"""
phabox_to_corrected_rl_table.py

Converts PhaBOX per-contig virus calls into the same "corrected" wide-format
relative abundance (RL) table used elsewhere in this project:

    rows    = samples
    columns = full k-to-s taxonomy strings, e.g.
              "k__Viruses|cl__Duplodnaviria|ki__Heunggongvirae|p__Uroviricota|
               c__Caudoviricetes|o__unclassified|f__Herelleviridae|
               sf__unclassified|g__Mooreparkvirus|s__Mooreparkvirus Lb3381"
    values  = relative abundance (%), each row summing to 100

WHY THIS APPROACH
------------------
PhaBOX's "Lineage" column reports whichever ranks it could resolve, e.g.:
    superkingdom:Viruses;clade:Duplodnaviria;kingdom:Heunggongvirae;
    phylum:Uroviricota;class:Caudoviricetes;family:Herelleviridae;
    genus:Mooreparkvirus;species:Mooreparkvirus Lb3381
Note "order" is skipped here -- not just truncated at the end, but missing in
the MIDDLE of the string. About 44% of contigs in this file have at least one
skipped rank like this. To build a clean 10-level taxonomy string consistent
with the rest of the project (and to avoid the "different ranks treated as
separate, correlated features" problem from earlier), every missing rank --
whether skipped in the middle or simply unresolved at the tip -- is filled in
explicitly as "unclassified".

ABUNDANCE ESTIMATION
---------------------
This is contig-level assembly output, not a read-mapping abundance table, so
relative abundance has to be estimated from something in this file. Each
contig's accession encodes its assembly coverage, e.g.
"NODE_113_length_4470_cov_30.449830", which made coverage x length seem like
the obvious choice (the usual proxy for sequencing-depth-weighted abundance).
However, validating against this project's existing relative-abundance table
showed that is NOT what was actually used: weighting by COVERAGE x LENGTH
only correlates at r=0.985 with the existing values (mean abs diff 0.034,
some cells off by >50 percentage points), whereas weighting by LENGTH ALONE
reproduces the existing table exactly -- r=1.0000, zero difference in any
cell, across all 267 samples. So the convention here is: relative abundance
= each taxon's share of the total assembled viral contig length in that
sample, with coverage/depth not factored in. WEIGHT_BY defaults to "length"
for that reason; "coverage_length" and "count" are kept as options below in
case you want depth-weighted abundance for a different analysis, but they
will NOT match the existing table's numbers.

Contigs that resolve to the IDENTICAL full taxonomy string within a sample
(very common for unclassified/singleton bins) are summed into one column,
not kept as separate features.
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

# --- Config ----------------------------------------------------------------
# "length" matches this project's existing relative-abundance table exactly
# (validated: r=1.0000 against viral_relative_abundance_corrected.tsv).
# "coverage_length" and "count" are alternative proxies, not validated matches.
WEIGHT_BY = "length"  # "length" | "coverage_length" | "count"

# PhaBOX's Lineage rank words -> this project's standard rank prefixes
RANK_MAP = {
    "superkingdom": "k",
    "clade":        "cl",
    "kingdom":      "ki",
    "phylum":       "p",
    "class":        "c",
    "order":        "o",
    "family":       "f",
    "subfamily":    "sf",
    "genus":        "g",
    "species":      "s",
}
RANK_ORDER = ["k", "cl", "ki", "p", "c", "o", "f", "sf", "g", "s"]

ACCESSION_PATTERN = re.compile(r"length_(\d+)_cov_([\d.]+)")


def parse_lineage(lineage: str) -> dict:
    """Parse a PhaBOX Lineage string into {rank_prefix: name}, only for the
    ranks actually present (missing/skipped ranks are handled separately)."""
    parsed = {}
    if not lineage or lineage == "-":
        return parsed
    for chunk in lineage.split(";"):
        if ":" not in chunk:
            continue
        rank_word, name = chunk.split(":", 1)
        prefix = RANK_MAP.get(rank_word.strip())
        if prefix is not None:
            parsed[prefix] = name.strip()
    return parsed


def build_full_taxonomy(lineage: str) -> str:
    """Build the standardized 10-level 'k__...|cl__...|...|s__...' string,
    filling any missing or skipped rank with 'unclassified'."""
    parsed = parse_lineage(lineage)
    return "|".join(f"{r}__{parsed.get(r, 'unclassified')}" for r in RANK_ORDER)


def parse_coverage_length(accession: str, fallback_length) -> tuple:
    """Extract (length, coverage) from a SPAdes-style contig accession like
    'NODE_113_length_4470_cov_30.449830'. Falls back to the table's own
    Length column (and coverage=1) if the accession doesn't match."""
    m = ACCESSION_PATTERN.search(str(accession))
    if m:
        return int(m.group(1)), float(m.group(2))
    return fallback_length, 1.0


def compute_weight(length: int, coverage: float, weight_by: str) -> float:
    if weight_by == "coverage_length":
        return length * coverage
    if weight_by == "length":
        return float(length)
    if weight_by == "count":
        return 1.0
    raise ValueError(f"Unknown WEIGHT_BY option: {weight_by}")


def main():
    parser = argparse.ArgumentParser(
        description="Convert PhaBOX per-contig virus calls into a corrected "
                    "wide-format relative abundance table."
    )
    parser.add_argument(
        "input_tsv",
        nargs="?",
        default="combined_phabox_results_virus_only_high_confidence.tsv",
        help="Path to the PhaBOX combined results TSV.",
    )
    parser.add_argument(
        "-o", "--output",
        default="viral_relative_abundance_corrected_from_phabox.tsv",
        help="Path to write the corrected relative abundance table.",
    )
    args = parser.parse_args()

    in_path = Path(args.input_tsv)
    if not in_path.exists():
        sys.exit(f"Input file not found: {in_path}")

    print(f"Loading {in_path} ...")
    df = pd.read_csv(in_path, sep="\t")
    print(f"  {len(df)} contig calls across {df['sample'].nunique()} samples")

    required_cols = {"sample", "Accession", "Length", "Lineage"}
    missing = required_cols - set(df.columns)
    if missing:
        sys.exit(f"Input file is missing expected column(s): {missing}")

    # --- Per-contig: taxonomy string + abundance weight ---------------------
    df["FullTaxonomy"] = df["Lineage"].apply(build_full_taxonomy)

    parsed = df.apply(
        lambda row: parse_coverage_length(row["Accession"], row["Length"]),
        axis=1,
        result_type="expand",
    )
    parsed.columns = ["ParsedLength", "Coverage"]
    df = pd.concat([df, parsed], axis=1)

    n_fallback = (df["ParsedLength"] != df["Length"]).sum()
    if n_fallback > 0:
        print(
            f"  Warning: {n_fallback} contig(s) had an Accession that didn't "
            f"match the expected 'length_X_cov_Y' pattern; used Length column "
            f"and coverage=1 for those."
        )

    df["Weight"] = df.apply(
        lambda row: compute_weight(row["ParsedLength"], row["Coverage"], WEIGHT_BY),
        axis=1,
    )

    # --- Aggregate weight by (sample, FullTaxonomy) --------------------------
    # Multiple contigs landing on the identical full taxonomy string within a
    # sample (e.g. several unclassified singletons) get summed, not kept as
    # separate columns.
    grouped = (
        df.groupby(["sample", "FullTaxonomy"])["Weight"]
        .sum()
        .reset_index()
    )

    # --- Normalize to relative abundance (%) within each sample --------------
    sample_totals = grouped.groupby("sample")["Weight"].transform("sum")
    grouped["RelAbundance"] = grouped["Weight"] / sample_totals * 100

    # --- Pivot to wide format: rows = samples, columns = taxonomy strings ----
    wide = grouped.pivot_table(
        index="sample",
        columns="FullTaxonomy",
        values="RelAbundance",
        fill_value=0,
    )
    wide.index.name = None
    wide = wide.sort_index(axis=1)

    # --- Sanity checks ---------------------------------------------------------
    row_sums = wide.sum(axis=1)
    bad_rows = row_sums[(row_sums - 100).abs() > 0.01]
    if len(bad_rows) > 0:
        print(f"  Warning: {len(bad_rows)} sample(s) do not sum to ~100%:")
        print(bad_rows)
    else:
        print(f"  All {len(wide)} samples sum to 100% (max deviation: "
              f"{(row_sums - 100).abs().max():.6f}).")

    print(f"  Output table: {wide.shape[0]} samples x {wide.shape[1]} taxa")

    # --- Save -------------------------------------------------------------------
    out_path = Path(args.output)
    wide.to_csv(out_path, sep="\t")
    print(f"Saved corrected relative abundance table to: {out_path}")


if __name__ == "__main__":
    main()
