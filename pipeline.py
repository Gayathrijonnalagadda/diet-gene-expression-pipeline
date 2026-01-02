#The pipeline code
#importing necessary modules
from os.path import exists

import requests
import gzip
import shutil
import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

def download_geo_data(geo_id="GSE115342", output_dir="output"):
    """Download and unzip GEO series matrix file."""

    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/{geo_id}/suppl/{geo_id}_S1_Appendix_Array_result_of_liver.txt.gz"

    os.makedirs(output_dir, exist_ok=True)
    print(f"Output directory ready: {output_dir}")

    gz_path = os.path.join(output_dir, f"{geo_id}_series_matrix.txt.gz")
    txt_path = os.path.join(output_dir, f"{geo_id}_series_matrix.txt")

    print(f"Downloading from {url}...")

    try:
        response = requests.get(url, stream=True)
        print(f"HTTP Status Code: {response.status_code}")  # Should be 200

        if response.status_code != 200:
            print(f"Failed! Server returned status {response.status_code}")
            print("Response text:", response.text[:500])  # Show first part of error page
            return None

        # Check content length
        content_length = response.headers.get('Content-Length')
        print(f"File size from server: {content_length} bytes")

        total_downloaded = 0
        with open(gz_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                if chunk:
                    f.write(chunk)
                    total_downloaded += len(chunk)

        print(f"Downloaded {total_downloaded} bytes to {gz_path}")

        if total_downloaded == 0:
            print("Warning: No data was downloaded — file is empty!")
            return None

    except requests.exceptions.RequestException as e:
        print(f"Error downloading file: {e}")
        return None

    # Unzip
    print("Unzipping...")
    try:
        with gzip.open(gz_path, 'rb') as f_in:
            with open(txt_path, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
        print(f"Unzipped data saved to {txt_path}")
    except Exception as e:
        print(f"Error unzipping: {e}")
        return None

    return txt_path  # Return the path to the TXT file for next steps

#Loading the data into pandas dataframe
def load_geo_expression(txt_path):
    """Load the GEO series matrix into a pandas DataFrame."""

    # Skip all lines starting with "!" (metadata)
    # The data starts with a header line like "ID_REF" or probe ID
    df = pd.read_csv(txt_path, sep="\t", comment="!", low_memory=False)

    print(f"Loaded data shape: {df.shape}")  # Rows x columns
    print("First few rows:")
    print(df.head())

    print("\nColumn names (samples):")
    print(df.columns.tolist())

    return df


def analyze_liver_results(df):
    """Find key glucose metabolism genes and show diet effects."""

    # Our genes of interest (mouse symbols)
    genes_of_interest = ['Pck1', 'Gck', 'Tcf7l2', 'Ppargc1a', 'Fasn', 'Pdk4', 'G6pc', 'Hmgcs2', 'Acaca']

    # Filter rows where GeneSymbol is in our list
    results = df[df['GeneSymbol'].isin(genes_of_interest)]

    # Sort by fold change (most upregulated first)
    results = results.sort_values('LOGRatio', ascending=False)

    print("Key Genes in Low-Carb Ketogenic Diet (Liver)")
    print("=" * 60)
    print(results[['GeneSymbol', 'Description', 'LOGRatio', 'pvalue', 'qvalue']])

    return results
def plot_fold_changes(results_df, output_dir = "output"):
    """Create horizontal bar plot of log2 fold change for key genes"""

    if results_df.empty:
        print(" No data to plot")
        return

    #Sorting by absolute fold change for nicer display
    results_df = results_df.reindex(results_df['LOGRatio'].abs().sort_values(ascending=True).index)

    #colour coding is as red for up and blue for down
    colors = ['red' if x> 0 else 'blue' for x in results_df['LOGRatio']]

    plt.figure(figsize= (10,8))
    bars = plt.barh(results_df['GeneSymbol'], results_df['LOGRatio'], color = colors, edgecolor = 'black')
    # Add value labels on bars
    for bar in bars:
        width = bar.get_width()
        plt.text(width + (0.05 if width > 0 else -0.05),
                 bar.get_y() + bar.get_height() / 2,
                 f'{width:.2f}',
                 ha='left' if width > 0 else 'right',
                 va='center', fontweight='bold', color='black')

    plt.axvline(x=0, color='black', linewidth=1)
    plt.title("Gene Expression Changes in Liver\n(Low-Carb Ketogenic Diet vs Chow)", fontsize=16, pad=20)
    plt.xlabel("Log2 Fold Change (LCKD / Chow)", fontsize=12)
    plt.ylabel("Gene Symbol", fontsize=12)
    plt.grid(axis='x', linestyle='--', alpha=0.7)

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor='red', label='Upregulated'),
                       Patch(facecolor='blue', label='Downregulated')]
    plt.legend(handles=legend_elements, loc='lower right')

    plot_path = os.path.join(output_dir, "liver_gene_fold_changes.png")
    plt.tight_layout()
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close()

    print(f"Bar plot saved to {plot_path}")

def plot_volcano(df, genes_of_interest, output_dir = 'output'):
    """Create a volcano plot highlighting key genes."""

    # Calculate -log10(pvalue) - avoid log(0)
    df['neg_log_p'] = -np.log10(df['pvalue'].replace(0, np.nan))
    df['neg_log_p'] = df['neg_log_p'].fillna(0)

    plt.figure(figsize=(10, 8))

    # All genes (gray)
    plt.scatter(df['LOGRatio'], df['neg_log_p'],
                c='lightgray', alpha=0.6, s=30)

    # Highlight our key genes
    highlight = df[df['GeneSymbol'].isin(genes_of_interest)]
    plt.scatter(highlight['LOGRatio'], highlight['neg_log_p'],
                c='red', s=80, edgecolor='black', label='Key Genes')

    # Add gene labels
    for _, row in highlight.iterrows():
        plt.text(row['LOGRatio'] + 0.05, row['neg_log_p'] + 0.2,
                 row['GeneSymbol'], fontsize=12, fontweight='bold')

    # Significance lines
    plt.axhline(y=-np.log10(0.05), color='black', linestyle='--', alpha=0.7, label='p = 0.05')
    plt.axvline(x=1, color='black', linestyle='--', alpha=0.7)
    plt.axvline(x=-1, color='black', linestyle='--', alpha=0.7)

    plt.title("Volcano Plot: Liver Gene Expression\n(LCKD vs Chow Diet)", fontsize=16, pad=20)
    plt.xlabel("Log2 Fold Change", fontsize=12)
    plt.ylabel("-Log10(p-value)", fontsize=12)
    plt.legend()
    plt.grid(alpha=0.3)

    plot_path = os.path.join(output_dir, "liver_volcano_plot.png")
    plt.tight_layout()
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close()

    print(f"Volcano plot saved to {plot_path}")


