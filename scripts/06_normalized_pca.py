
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

# ==========================================
# PCA VISUALIZATION
# ==========================================

fig, ax = plt.subplots(figsize=(11, 8))

# Consistent group colors
color_palette = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

# Plot samples by condition
for condition, group in pca_df.groupby("condition"):

    ax.scatter(
        group["PC1"],
        group["PC2"],
        label=condition,
        color=color_palette.get(condition, "#777777"),
        s=150,
        edgecolors="black",
        linewidths=0.8,
        alpha=0.9,
        zorder=3
    )

# Custom label positions for each sample
label_offsets = {
    "GSM5021302": (8, 10),
    "GSM5021303": (10, -18),
    "GSM5021304": (-55, 10),
    "GSM5021305": (10, 12),
    "GSM5021306": (-65, 15),
    "GSM5021307": (12, -22),
    "GSM5021308": (-55, 15),
    "GSM5021309": (12, -18)
}

for sample, row in pca_df.iterrows():

    offset = label_offsets.get(sample, (8, 8))

    ax.annotate(
        sample,
        (row["PC1"], row["PC2"]),
        xytext=offset,
        textcoords="offset points",
        fontsize=9,
        fontweight="medium",
        bbox=dict(
            boxstyle="round,pad=0.25",
            facecolor="white",
            edgecolor="lightgray",
            alpha=0.9
        ),
        arrowprops=dict(
            arrowstyle="-",
            color="gray",
            linewidth=0.6
        ),
        zorder=4
    )

# Explained variance
variance = pca.explained_variance_ratio_ * 100

# Axis labels
ax.set_xlabel(
    f"PC1 ({variance[0]:.2f}% variance explained)",
    fontsize=12,
    fontweight="bold"
)

ax.set_ylabel(
    f"PC2 ({variance[1]:.2f}% variance explained)",
    fontsize=12,
    fontweight="bold"
)

# Title
ax.set_title(
    "PCA Using DESeq2 Normalized Counts",
    fontsize=15,
    fontweight="bold",
    pad=18
)

# Reference lines
ax.axhline(
    0,
    color="gray",
    linestyle="--",
    linewidth=0.7,
    alpha=0.5
)

ax.axvline(
    0,
    color="gray",
    linestyle="--",
    linewidth=0.7,
    alpha=0.5
)

# Grid and legend
ax.grid(
    True,
    linestyle=":",
    alpha=0.3
)

ax.legend(
    title="Sample Group",
    fontsize=10,
    title_fontsize=10,
    frameon=True,
    loc="best"
)

ax.tick_params(
    axis="both",
    labelsize=10
)

# Clean plot borders
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()

# Save high-resolution figure
plt.savefig(
    OUTPUT_DIR / "normalized_PCA.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()

print("Normalized PCA completed.")
print("Explained variance:", variance)
print(pca_df)