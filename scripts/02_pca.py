
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")
OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Load data
counts = pd.read_csv(COUNT_FILE, sep="\t", compression="gzip", index_col=0)
metadata = pd.read_csv(METADATA_FILE).set_index("sample")

# Confirm all eight samples are present
samples = metadata.index.tolist()
missing = [sample for sample in samples if sample not in counts.columns]

if missing:
    raise ValueError(f"Missing samples in count matrix: {missing}")

counts = counts[samples].apply(pd.to_numeric, errors="raise")

if (counts < 0).any().any():
    raise ValueError("Negative values found. This is not a valid raw count matrix.")

if not (counts.values == counts.values.astype(int)).all():
    raise ValueError("Non-integer values found. Verify that this is the raw count file.")

# Remove genes with very low total counts
counts = counts.loc[counts.sum(axis=1) >= 10]

# Convert to log2 CPM for exploratory PCA
library_sizes = counts.sum(axis=0)
cpm = counts.div(library_sizes, axis=1) * 1_000_000
log_cpm = (cpm + 1).apply(lambda x: __import__("numpy").log2(x))

# Select the 500 most variable genes
top_genes = log_cpm.var(axis=1).nlargest(min(500, len(log_cpm))).index
pca_input = log_cpm.loc[top_genes].T

# PCA
pca = PCA(n_components=2)
coordinates = pca.fit_transform(pca_input)

pca_df = pd.DataFrame(
    coordinates,
    columns=["PC1", "PC2"],
    index=samples
).join(metadata)

pca_df.to_csv(OUTPUT_DIR / "pca_sample_coordinates.csv")

# Plot
plt.figure(figsize=(8, 6))

for condition, group in pca_df.groupby("condition"):
    plt.scatter(group["PC1"], group["PC2"], label=condition, s=100)

for sample, row in pca_df.iterrows():
    plt.annotate(sample, (row["PC1"], row["PC2"]), xytext=(5, 5),
                 textcoords="offset points")

variance = pca.explained_variance_ratio_ * 100
plt.xlabel(f"PC1 ({variance[0]:.1f}% variance)")
plt.ylabel(f"PC2 ({variance[1]:.1f}% variance)")
plt.title("GSE164871: Exploratory PCA")
plt.legend()
plt.tight_layout()
plt.savefig(OUTPUT_DIR / "GSE164871_PCA.png", dpi=300)
plt.show()

print("PCA completed.")
print("Variance explained:", variance)
print(pca_df)
