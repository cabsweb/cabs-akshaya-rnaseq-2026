
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(METADATA_FILE).set_index("sample")

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Remove low-expression genes
counts = counts.loc[counts.sum(axis=1) >= 10]

# Log2 CPM transformation
library_sizes = counts.sum(axis=0)
cpm = counts.div(library_sizes, axis=1) * 1_000_000
log_cpm = np.log2(cpm + 1)

# Calculate Pearson correlation
correlation = log_cpm.corr(method="pearson")

correlation.to_csv(
    OUTPUT_DIR / "sample_correlation.csv"
)

# ==========================================
# PLOT SAMPLE CORRELATION HEATMAP
# ==========================================

fig, ax = plt.subplots(figsize=(10, 8))

sns.heatmap(
    correlation,
    annot=True,
    fmt=".2f",
    cmap="vlag",
    vmin=-1,
    vmax=1,
    center=0,
    square=True,
    linewidths=0.8,
    linecolor="white",
    annot_kws={
        "size": 11,
        "weight": "bold"
    },
    cbar_kws={
        "label": "Pearson Correlation Coefficient",
        "shrink": 0.8
    },
    ax=ax
)

ax.set_title(
    "Sample-to-Sample Expression Correlation",
    fontsize=15,
    fontweight="bold",
    pad=18
)

ax.set_xlabel("Samples", fontsize=12, fontweight="bold")
ax.set_ylabel("Samples", fontsize=12, fontweight="bold")

# X-axis labels
plt.xticks(
    rotation=45,
    ha="right",
    fontsize=10
)

# Y-axis labels
plt.yticks(
    rotation=0,
    fontsize=10
)

plt.subplots_adjust(
    bottom=0.25,
    left=0.20
)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "sample_correlation_heatmap.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()

print("\nSample correlation matrix:")
print(correlation.round(3))

print("\nCorrelation analysis completed.")