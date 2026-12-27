
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# ==========================================
# PROJECT PATHS
# ==========================================

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

LOADINGS_FILE = Path(
    "results/quality_control/pca_gene_loadings_PC2.csv"
)

ANNOTATION_FILE = Path(
    "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
)

OUT = Path("results/quality_control")
OUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
# ==========================================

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

counts = counts[samples].apply(
    pd.to_numeric,
    errors="raise"
)

# ==========================================
# SELECT TOP 15 PC2 GENES
# ==========================================

top_loadings = loadings.nlargest(
    15,
    "PC2_absolute"
)

top_genes = top_loadings.index.astype(str)

top_genes = counts.index[
    counts.index.astype(str).isin(top_genes)
]

selected = counts.loc[top_genes]

# ==========================================
# MAP GENE IDs TO SYMBOLS
# ==========================================

annotation = pd.read_csv(
    ANNOTATION_FILE,
    sep="\t",
    compression="gzip",
    usecols=["GeneID", "Symbol", "Description"]
)

annotation["GeneID"] = (
    annotation["GeneID"].astype(str)
)

annotation = annotation.drop_duplicates(
    subset="GeneID"
).set_index("GeneID")

gene_symbols = selected.index.astype(str).map(
    annotation["Symbol"]
)

gene_symbols = pd.Series(
    gene_symbols,
    index=selected.index
)

gene_symbols = gene_symbols.fillna(
    pd.Series(
        selected.index.astype(str),
        index=selected.index
    )
)

# ==========================================
# LOG2 CPM NORMALIZATION
# ==========================================

library_sizes = counts.sum(axis=0)

cpm = selected.div(
    library_sizes,
    axis=1
) * 1_000_000

log_cpm = np.log2(cpm + 1)

# ==========================================
# Z-SCORE NORMALIZATION
# ==========================================

z_scores = log_cpm.sub(
    log_cpm.mean(axis=1),
    axis=0
).div(
    log_cpm.std(axis=1).replace(0, np.nan),
    axis=0
).fillna(0)

# Replace GeneIDs with gene symbols
z_scores.index = gene_symbols.values

# Save expression matrix
z_scores.to_csv(
    OUT / "PC2_driver_gene_expression.csv"
)

# ==========================================
# SAMPLE GROUP ANNOTATION
# ==========================================

sample_groups = metadata.loc[
    z_scores.columns,
    "condition"
]

group_colors = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

column_colors = sample_groups.map(group_colors)

# ==========================================
# PCA DRIVER GENE HEATMAP
# ==========================================

fig, ax = plt.subplots(figsize=(13, 9))

sns.heatmap(
    z_scores,
    cmap="vlag",
    center=0,
    vmin=-2,
    vmax=2,
    annot=True,
    fmt=".1f",
    annot_kws={"size": 9},
    linewidths=0.6,
    linecolor="white",
    cbar_kws={
        "label": "Z-score (relative expression)",
        "shrink": 0.8
    },
    ax=ax
)

# Sample group labels
for i, sample in enumerate(z_scores.columns):
    group = sample_groups.loc[sample]

    ax.text(
        i + 0.5,
        -0.35,
        group,
        ha="center",
        va="center",
        fontsize=9,
        fontweight="bold",
        color=group_colors[group],
        clip_on=False
    )

ax.set_title(
    "Expression of Top 15 PC2-Contributing Genes",
    fontsize=15,
    fontweight="bold",
    pad=30
)

ax.set_xlabel("Samples", fontsize=12, fontweight="bold")
ax.set_ylabel("Gene Symbols", fontsize=12, fontweight="bold")

ax.set_xticklabels(
    ax.get_xticklabels(),
    rotation=45,
    ha="right",
    fontsize=9
)

ax.set_yticklabels(
    ax.get_yticklabels(),
    rotation=0,
    fontsize=10
)

plt.tight_layout()

plt.savefig(
    OUT / "PC2_driver_gene_heatmap.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()
plt.close(fig)
