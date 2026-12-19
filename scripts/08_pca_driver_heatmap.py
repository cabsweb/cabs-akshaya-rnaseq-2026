
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")
LOADINGS_FILE = Path(
    "results/quality_control/pca_gene_loadings_PC2.csv"
)

OUT = Path("results/quality_control")
OUT.mkdir(parents=True, exist_ok=True)

# Load data
counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(
    METADATA_FILE
).set_index("sample")

loadings = pd.read_csv(
    LOADINGS_FILE,
    index_col=0
)

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Select top 15 PC2 genes
top_genes = loadings.nlargest(
    15, "PC2_absolute"
).index.astype(str)

top_genes = counts.index[
    counts.index.astype(str).isin(top_genes)
]

selected = counts.loc[top_genes]

# Calculate log2 CPM
library_sizes = counts.sum(axis=0)

cpm = selected.div(
    library_sizes,
    axis=1
) * 1_000_000

log_cpm = np.log2(cpm + 1)

# Z-score each gene across samples
z_scores = log_cpm.sub(
    log_cpm.mean(axis=1),
    axis=0
).div(
    log_cpm.std(axis=1).replace(0, np.nan),
    axis=0
).fillna(0)

z_scores.to_csv(
    OUT / "PC2_driver_gene_expression.csv"
)

# Heatmap
plt.figure(figsize=(12, 9))

sns.heatmap(
    z_scores,
    cmap="vlag",
    center=0,
    annot=True,
    fmt=".1f"
)

plt.title("Expression of Top PC2-Contributing Genes")
plt.xlabel("Samples")
plt.ylabel("Gene IDs")
plt.tight_layout()

plt.savefig(
    OUT / "PC2_driver_gene_heatmap.png",
    dpi=300
)

plt.show()

print("Top PC2 gene expression:")
print(z_scores.round(2))

print("\nHeatmap completed.")
