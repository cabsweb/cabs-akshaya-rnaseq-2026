
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet

# Project paths
BASE = Path(__file__).resolve().parent.parent

COUNTS_FILE = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"
METADATA_FILE = BASE / "data/metadata.csv"

OUTPUT_DIR = BASE / "results/quality_control"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Consistent group colors
GROUP_COLORS = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

# 1. Load raw counts and metadata
counts = pd.read_csv(
    COUNTS_FILE,
    sep="\t",
    index_col=0
)

counts = counts.apply(pd.to_numeric)
counts.index = counts.index.astype(str)

metadata = pd.read_csv(METADATA_FILE)
metadata["sample"] = metadata["sample"].astype(str)
metadata = metadata.set_index("sample")

counts = counts[metadata.index]

print("Original genes:", counts.shape[0])
print("Samples:", counts.shape[1])

# 2. Low-count filtering
# Retain genes with at least 10 counts
# in at least 4 of the 8 samples.

keep_genes = (counts >= 10).sum(axis=1) >= 4

filtered_counts = counts.loc[keep_genes].copy()

print("\nLow-count filtering results")
print("Genes before filtering:", counts.shape[0])
print("Genes after filtering:", filtered_counts.shape[0])
print(
    "Genes removed:",
    counts.shape[0] - filtered_counts.shape[0]
)

# Save filtering summary
summary = pd.DataFrame({
    "Metric": [
        "Original genes",
        "Genes retained",
        "Genes removed",
        "Filtering threshold"
    ],
    "Value": [
        counts.shape[0],
        filtered_counts.shape[0],
        counts.shape[0] - filtered_counts.shape[0],
        "Count >= 10 in at least 4 samples"
    ]
})

summary.to_csv(
    OUTPUT_DIR / "low_count_filtering_summary.csv",
    index=False
)

filtered_counts.to_csv(
    BASE / "data/processed/filtered_raw_counts.csv"
)

# 3. Create DESeq2 dataset using filtered raw counts
dds = DeseqDataSet(
    counts=filtered_counts.T,
    metadata=metadata,
    design="~condition"
)

dds.deseq2()

# 4. Extract normalized counts
normalized = pd.DataFrame(
    dds.layers["normed_counts"],
    index=dds.obs_names,
    columns=dds.var_names
).T

log_normalized = np.log2(normalized + 1)

# 5. Apply variance stabilizing transformation
dds.vst(use_design=False)

vst_counts = pd.DataFrame(
    dds.layers["vst_counts"],
    index=dds.obs_names,
    columns=dds.var_names
).T

# Save transformed expression matrix
vst_counts.to_csv(
    OUTPUT_DIR / "VST_expression_matrix.csv"
)

# 6. PCA function
def create_pca(expression, method):

    variances = expression.var(axis=1)

    top_genes = variances.nlargest(
        min(500, len(variances))
    ).index

    selected = expression.loc[top_genes].T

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

    result.to_csv(
        OUTPUT_DIR / f"{method}_PCA_coordinates.csv"
    )

    # PCA visualization
    fig, ax = plt.subplots(figsize=(9, 7))

    for group in ["Control", "Crohns"]:

        subset = result[
            result["condition"] == group
        ]

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            label=group,
            color=GROUP_COLORS[group],
            s=130,
            edgecolor="black",
            linewidth=0.8,
            alpha=0.9,
            zorder=3
        )

    # Sample labels with small offsets
    offsets = {
        "GSM5021302": (-12, 9),
        "GSM5021303": (-12, -15),
        "GSM5021304": (8, -15),
        "GSM5021305": (8, 9),
        "GSM5021306": (8, -15),
        "GSM5021307": (8, 9),
        "GSM5021308": (-12, 9),
        "GSM5021309": (8, 9)
    }

    for sample in result.index:

        x = result.loc[sample, "PC1"]
        y = result.loc[sample, "PC2"]

        ax.annotate(
            sample,
            (x, y),
            xytext=offsets.get(sample, (7, 7)),
            textcoords="offset points",
            fontsize=8,
            bbox=dict(
                boxstyle="round,pad=0.25",
                facecolor="white",
                edgecolor="lightgray",
                alpha=0.85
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

    pc1 = pca.explained_variance_ratio_[0] * 100
    pc2 = pca.explained_variance_ratio_[1] * 100

    ax.set_xlabel(
        f"PC1 ({pc1:.2f}% variance explained)",
        fontsize=11
    )

    ax.set_ylabel(
        f"PC2 ({pc2:.2f}% variance explained)",
        fontsize=11
    )

    ax.set_title(
        f"PCA - {method}",
        fontsize=14,
        fontweight="bold"
    )

    ax.legend(
        title="Condition",
        frameon=True
    )

    ax.grid(
        alpha=0.2,
        linestyle=":"
    )

    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / f"{method}_PCA.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close()

    print(f"\n{method}")
    print(f"PC1: {pc1:.3f}%")
    print(f"PC2: {pc2:.3f}%")
    print(
        f"Total: "
        f"{pca.explained_variance_ratio_.sum() * 100:.3f}%"
    )

    print(result)


# 7. Compare log-normalized counts and VST
create_pca(
    log_normalized,
    "Filtered_DESeq2_LogNormalized"
)

create_pca(
    vst_counts,
    "Filtered_DESeq2_VST"
)

print("\nLow-count filtering and VST analysis completed!")
