
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Load count matrix
counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(
    METADATA_FILE
).set_index("sample")

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Filter low-count genes
counts = counts.loc[counts.sum(axis=1) >= 10].astype(int)

# Fit DESeq2 normalization
dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition",
    n_cpus=2
)

dds.deseq2()

# Obtain size-factor-normalized counts
normalized = pd.DataFrame(
    dds.layers["normed_counts"],
    index=counts.columns,
    columns=counts.index
)

# Log transformation
log_normalized = np.log2(normalized + 1)

# Select most variable genes
top_genes = (
    log_normalized.var(axis=0)
    .nlargest(min(500, log_normalized.shape[1]))
    .index
)

pca_input = log_normalized[top_genes]

# PCA
pca = PCA(n_components=2)
coordinates = pca.fit_transform(pca_input)

pca_df = pd.DataFrame(
    coordinates,
    columns=["PC1", "PC2"],
    index=samples
).join(metadata)

pca_df.to_csv(
    OUTPUT_DIR / "normalized_pca_coordinates.csv"
)

# Plot
plt.figure(figsize=(9, 7))

for condition, group in pca_df.groupby("condition"):
    plt.scatter(
        group["PC1"],
        group["PC2"],
        label=condition,
        s=110
    )

for sample, row in pca_df.iterrows():
    plt.annotate(
        sample,
        (row["PC1"], row["PC2"]),
        xytext=(5, 5),
        textcoords="offset points"
    )

variance = pca.explained_variance_ratio_ * 100

plt.xlabel(f"PC1 ({variance[0]:.2f}%)")
plt.ylabel(f"PC2 ({variance[1]:.2f}%)")
plt.title("PCA Using DESeq2 Normalized Counts")
plt.legend()
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "normalized_PCA.png",
    dpi=300
)

plt.show()

print("Normalized PCA completed.")
print("Explained variance:", variance)
print(pca_df)
