
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from pathlib import Path
from pydeseq2.dds import DeseqDataSet

# ==========================================
# PROJECT PATHS
# ==========================================

BASE = Path(__file__).resolve().parent.parent

COUNTS_FILE = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"
METADATA_FILE = BASE / "data/metadata.csv"

OUTPUT_DIR = BASE / "results/quality_control"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD RAW COUNTS AND METADATA
# ==========================================

counts = pd.read_csv(
    COUNTS_FILE,
    sep="\t",
    index_col=0
)

counts = counts.apply(pd.to_numeric, errors="raise")

metadata = pd.read_csv(METADATA_FILE)
metadata = metadata.set_index("sample")

counts = counts[metadata.index]

print("Samples:", counts.shape[1])
print("Genes:", counts.shape[0])

# ==========================================
# CPM NORMALIZATION
# ==========================================

library_sizes = counts.sum(axis=0)

cpm = counts.div(
    library_sizes,
    axis=1
) * 1_000_000

log_cpm = np.log2(cpm + 1)

# ==========================================
# DESEQ2 NORMALIZATION
# ==========================================

dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition"
)

dds.deseq2()

normalized = pd.DataFrame(
    dds.layers["normed_counts"],
    index=dds.obs_names,
    columns=dds.var_names
).T

log_deseq = np.log2(normalized + 1)

# ==========================================
# VERIFY GENE ID MATCHING
# ==========================================

log_cpm.index = log_cpm.index.astype(str)
log_deseq.index = log_deseq.index.astype(str)

print("\nCPM genes:", len(log_cpm.index))
print("DESeq2 genes:", len(log_deseq.index))

common_available = log_cpm.index.intersection(
    log_deseq.index
)

print("Common gene IDs:", len(common_available))

# ==========================================
# SELECT COMMON 500 VARIABLE GENES
# ==========================================

variances = log_deseq.var(axis=1)

common_genes = variances.nlargest(500).index

print("\nCommon genes selected:", len(common_genes))

# ==========================================
# VISUALIZATION SETTINGS
# ==========================================

group_colors = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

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

# ==========================================
# PCA FUNCTION
# ==========================================

def run_pca(expression, method):

    selected = expression.loc[common_genes].T

    pca = PCA(n_components=2)

    coordinates = pca.fit_transform(selected)

    result = pd.DataFrame(
        coordinates,
        index=selected.index,
        columns=["PC1", "PC2"]
    )

    result["condition"] = metadata.loc[
        result.index, "condition"
    ]

    # Save PCA coordinates
    result.to_csv(
        OUTPUT_DIR /
        f"{method}_common_genes_PCA_coordinates.csv"
    )

    # ======================================
    # PCA PLOT
    # ======================================

    fig, ax = plt.subplots(figsize=(10, 7))

    for group in ["Control", "Crohns"]:

        subset = result[
            result["condition"] == group
        ]

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            color=group_colors[group],
            label=group,
            s=130,
            edgecolor="black",
            linewidth=0.8,
            alpha=0.9,
            zorder=3
        )

    # Sample labels
    for sample, row in result.iterrows():

        offset = label_offsets.get(
            sample,
            (8, 8)
        )

        ax.annotate(
            sample,
            (row["PC1"], row["PC2"]),
            xytext=offset,
            textcoords="offset points",
            fontsize=8,
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor="white",
                edgecolor="lightgray",
                alpha=0.9
            )
        )

    # Reference lines
    ax.axhline(
        0,
        color="gray",
        linestyle="--",
        linewidth=0.8,
        alpha=0.6
    )

    ax.axvline(
        0,
        color="gray",
        linestyle="--",
        linewidth=0.8,
        alpha=0.6
    )

    # Axis labels
    pc1 = pca.explained_variance_ratio_[0] * 100
    pc2 = pca.explained_variance_ratio_[1] * 100

    ax.set_xlabel(
        f"PC1 ({pc1:.2f}% variance)",
        fontsize=11,
        fontweight="bold"
    )

    ax.set_ylabel(
        f"PC2 ({pc2:.2f}% variance)",
        fontsize=11,
        fontweight="bold"
    )

    ax.set_title(
        f"PCA Comparison - {method} Normalization\n"
        "(Common 500 Variable Genes)",
        fontsize=14,
        fontweight="bold",
        pad=15
    )

    ax.legend(
        title="Condition",
        frameon=True,
        loc="best"
    )

    ax.grid(
        linestyle=":",
        alpha=0.25
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR /
        f"{method}_common_genes_PCA.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.show()
    plt.close(fig)

    # ======================================
    # PRINT RESULTS
    # ======================================

    print(f"\n{method} - Common Genes PCA")

    print(f"PC1: {pc1:.3f}%")
    print(f"PC2: {pc2:.3f}%")

    print(
        f"Total: "
        f"{pca.explained_variance_ratio_.sum() * 100:.3f}%"
    )

    print("\nSample coordinates:")
    print(result.round(3))


# ==========================================
# RUN BOTH NORMALIZATION METHODS
# ==========================================

run_pca(log_cpm, "CPM")
run_pca(log_deseq, "DESeq2")

print(
    "\nCommon-gene normalization comparison "
    "completed successfully!"
)
