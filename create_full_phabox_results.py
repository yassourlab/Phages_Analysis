#!/usr/bin/env python3
"""
Combine all phabox results from multiple samples into a single file.
- Filters out rows where Pred == 'filtered'
- Adds 'sample' column with the sample name
- Adds 'MAG_mapping' column with GTDB-tk classification if contig is in a bin
"""

import os
import pandas as pd
from pathlib import Path
from collections import defaultdict


def load_gtdbtk_classifications(gtdbtk_path: str) -> dict:
    """
    Load GTDB-tk classifications from the summary file.
    Returns a dict mapping user_genome (bin name) to classification.
    """
    gtdbtk_df = pd.read_csv(gtdbtk_path, sep='\t')
    return dict(zip(gtdbtk_df['user_genome'], gtdbtk_df['classification']))


def build_contig_to_bin_mapping(metabat2_base_path: str, sample_name: str) -> dict:
    """
    Build a mapping from contig_id to bin name for a given sample.
    Reads all bin.*.fa files in the sample's metabat2 directory.
    """
    contig_to_bin = {}
    metabat2_sample_path = Path(metabat2_base_path) / sample_name
    
    if not metabat2_sample_path.exists():
        return contig_to_bin
    
    # Iterate over all bin files
    for bin_file in metabat2_sample_path.glob('bin.*.fa'):
        bin_name = f"{sample_name}_{bin_file.stem}"  # e.g., MOB.001.Vag_R_bin.1
        
        # Read the fasta file and extract contig names
        with open(bin_file, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    # Extract contig ID (remove '>' and any trailing info)
                    contig_id = line[1:].strip().split()[0]
                    contig_to_bin[contig_id] = bin_name
    
    return contig_to_bin


def get_mag_classification(contig_id: str, contig_to_bin: dict, gtdbtk_classifications: dict) -> str:
    """
    Get the MAG classification for a contig.
    Returns the GTDB-tk classification if the contig is in a bin, otherwise returns empty string.
    """
    bin_name = contig_to_bin.get(contig_id)
    if bin_name:
        return gtdbtk_classifications.get(bin_name, '')
    return ''


def process_sample(sample_path: Path, sample_name: str, 
                   metabat2_base_path: str, gtdbtk_classifications: dict) -> pd.DataFrame:
    """
    Process a single sample's final_prediction_summary.tsv file.
    """
    summary_file = sample_path / 'final_prediction' / 'final_prediction_summary.tsv'
    
    if not summary_file.exists():
        print(f"Warning: {summary_file} not found, skipping sample {sample_name}")
        return pd.DataFrame()
    
    # Read the summary file
    df = pd.read_csv(summary_file, sep='\t')
    
    # Filter out rows where Pred == 'filtered'
    df = df[df['Pred'] != 'filtered'].copy()
    
    if df.empty:
        return df
    
    # Add sample column
    df['sample'] = sample_name
    
    # Build contig to bin mapping for this sample
    contig_to_bin = build_contig_to_bin_mapping(metabat2_base_path, sample_name)
    
    # Add MAG_mapping column
    df['MAG_mapping'] = df['Accession'].apply(
        lambda x: get_mag_classification(x, contig_to_bin, gtdbtk_classifications)
    )
    
    return df


def main():
    # Define paths
    phabox_results_path = Path('/cs/usr/nimrodshai/lab/Projects/MOBILE/Phages/phabox_results')
    metabat2_base_path = Path.home() / 'lab/Projects/MOBILE_vag_assembly/data/metabat2'
    gtdbtk_path = Path.home() / 'lab/Projects/MOBILE_vag_assembly/data/gtdbtk_r226_v2.6.0/gtdbtk.bac120.summary.tsv'
    output_path = Path('/cs/usr/nimrodshai/lab/Projects/MOBILE/Phages/combined_virus_phabox_results.tsv')
    
    print("Loading GTDB-tk classifications...")
    gtdbtk_classifications = load_gtdbtk_classifications(gtdbtk_path)
    print(f"Loaded {len(gtdbtk_classifications)} bin classifications")
    
    # Collect all sample directories
    sample_dirs = [d for d in phabox_results_path.iterdir() if d.is_dir()]
    print(f"Found {len(sample_dirs)} sample directories")
    
    # Process all samples
    all_dfs = []
    for sample_dir in sorted(sample_dirs):
        sample_name = sample_dir.name
        df = process_sample(sample_dir, sample_name, str(metabat2_base_path), gtdbtk_classifications)
        if not df.empty:
            all_dfs.append(df)
            print(f"Processed {sample_name}: {len(df)} non-filtered rows")
    
    # Combine all dataframes
    if all_dfs:
        combined_df = pd.concat(all_dfs, ignore_index=True)
        
        # Reorder columns to put 'sample' and 'MAG_mapping' at the beginning
        cols = combined_df.columns.tolist()
        cols.remove('sample')
        cols.remove('MAG_mapping')
        cols = ['sample', 'MAG_mapping'] + cols
        combined_df = combined_df[cols]
        
        # Save to file
        combined_df.to_csv(output_path, sep='\t', index=False)
        print(f"\nCombined results saved to {output_path}")
        print(f"Total rows: {len(combined_df)}")
        print(f"Rows with MAG mapping: {(combined_df['MAG_mapping'] != '').sum()}")
        
        # Create virus-only file
        virus_df = combined_df[combined_df['Pred'] == 'virus'].copy()
        if not virus_df.empty:
            virus_output_path = output_path.parent / 'combined_phabox_results_virus_only.tsv'
            virus_df.to_csv(virus_output_path, sep='\t', index=False)
            print(f"\nVirus-only results saved to {virus_output_path}")
            print(f"Total virus rows: {len(virus_df)}")
            print(f"Virus rows with MAG mapping: {(virus_df['MAG_mapping'] != '').sum()}")
        else:
            print("\nNo virus predictions found!")
    else:
        print("No data to combine!")


if __name__ == '__main__':
    main()
