#!/usr/bin/env python3
"""
take combined_phabox_results_virus_only and
Filters out rows where confidence = low
"""

import os
import pandas as pd
from pathlib import Path
from collections import defaultdict


def main():
    # Define paths
    phabox_results_path = Path('~/lab/Projects/MOBILE/Phages/combined_phabox_results_virus_only.tsv').expanduser()
    output_path = Path('~/lab/Projects/MOBILE/Phages/combined_phabox_results_virus_only_high_confidence.tsv').expanduser()

    if not phabox_results_path.exists():
        print(f"Error: Input file not found at {phabox_results_path}")
        return

    # Read the input file
    combined_df = pd.read_csv(phabox_results_path, sep='\t')
    
    # Create virus-only without low confidence file
    virus_high_conf_df = combined_df[combined_df['PhaMerConfidence'] != 'low-confidence; please run contamination detection task'].copy()
    
    if not virus_high_conf_df.empty:
        virus_high_conf_df.to_csv(output_path, sep='\t', index=False)
        print(f"\nVirus-only high confidence results saved to {output_path}")
        print(f"Total virus high confidence rows: {len(virus_high_conf_df)}")
    else:
        print("No high-confidence virus data found to save!")


if __name__ == '__main__':
    main()
