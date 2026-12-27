
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


# ==========================================
# PROJECT PATHS
# ==========================================

BASE = Path(__file__).resolve().parent.parent

counts_file = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"
annotation_file = BASE / "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
metadata_file = BASE / "data/metadata.csv"

output_dir = BASE / "results/quality_control/PCA_sensitivity"
output_dir.mkdir(parents=True, exist_ok=True)


# ==========================================
# LOAD DATA
# ==========================================

counts = pd.read_csv(
    counts_file,
    sep="\t",
    compression="gzip",
    index_col=0
)

counts.index = counts.index.astype(str)
counts.columns = counts.columns.astype(str)

annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

# FIX: Set GeneID as the annotation index
annotation["GeneID"] = annotation["GeneID"].astype(str)
annotation = annotation.set_index("GeneID")

metadata = pd.read_csv(metadata_file)
metadata["sample"] = metadata["sample"].astype(str)
metadata = metadata.set_index("sample")

# Check sample matching
if not counts.columns.isin(metadata.index).all():
    raise ValueError(
        "Some samples in the count matrix are missing from metadata."
    )

# Keep metadata order
counts = counts[metadata.index]


# ==========================================
# MATCH GENES WITH ANNOTATION
# ==========================================

common_genes = counts.index.intersection(annotation.index)

counts = counts.loc[common_genes]
annotation = annotation.loc[common_genes]

print("Genes before filtering:", counts.shape[0])


# ==========================================
# LOW-COUNT FILTERING
# ==========================================

filtered = counts.loc[
    (counts >= 10).sum(axis=1) >= 4
].copy()

print("Genes after filtering:", filtered.shape[0])


# ==========================================
# IDENTIFY MITOCHONDRIAL AND rRNA GENES
# ==========================================

symbols = (
    annotation.loc[filtered.index, "Symbol"]
    .fillna("")
    .astype(str)
    .str.upper()
)

gene_types = (
    annotation.loc[filtered.index, "GeneType"]
    .fillna("")
    .astype(str)
    .str.lower()
)

chromosomes = (
    annotation.loc[filtered.index, "ChrAcc"]
    .fillna("")
    .astype(str)
)

mito_mask = (
    symbols.str.startswith("MT-")
    | chromosomes.str.contains("NC_012920", na=False)
)

rrna_mask = (
    gene_types.str.contains("rrna", na=False)
    | symbols.str.contains(
        r"^RNA(18S|28S|5S|5\.8S)|^MT-RNR",
        na=False
    )
)

print("Mitochondrial genes:", mito_mask.sum())
print("rRNA genes:", rrna_mask.sum())
print("Mitochondrial/rRNA overlap:", (mito_mask & rrna_mask).sum())


# ==========================================
# CREATE FOUR DATASETS
# ==========================================

datasets = {
    "All_genes": filtered,
    "Without_mito": filtered.loc[~mito_mask],
    "Without_rRNA": filtered.loc[~rrna_mask],
    "Without_mito_rRNA": filtered.loc[
        ~(mito_mask | rrna_mask)
    ]
}


# ==========================================
# PCA SENSITIVITY ANALYSIS
# ==========================================

summary_results = []
all_coordinates = []

for analysis_name, data in datasets.items():

    print("\nRunning:", analysis_name)
    print("Genes:", data.shape[0])

    # --------------------------------------
    # Median-of-ratios normalization
    # --------------------------------------

    positive_data = data.loc[
        (data > 0).all(axis=1)
    ]

    if positive_data.empty:
        raise ValueError(
            f"No genes with positive counts in every sample for {analysis_name}"
        )

    geometric_means = np.exp(
        np.log(positive_data).mean(axis=1)
    )

    size_factors = (
        positive_data.div(geometric_means, axis=0)
        .median(axis=0)
    )

    normalized = data.div(size_factors, axis=1)

    # Log transformation
    log_normalized = np.log2(normalized + 1)

    # --------------------------------------
    # Select top 500 variable genes
    # --------------------------------------

    gene_variances = log_normalized.var(axis=1)

    top_genes = gene_variances.nlargest(
        min(500, len(gene_variances))
    ).index

    expression = log_normalized.loc[top_genes]

    # --------------------------------------
    # Standard scaling
    # --------------------------------------

    scaled_expression = StandardScaler().fit_transform(
        expression.T
    )

    # --------------------------------------
    # PCA
    # --------------------------------------

    pca = PCA(n_components=2)

    coordinates = pca.fit_transform(
        scaled_expression
    )

    coords = pd.DataFrame(
        coordinates,
        index=expression.columns,
        columns=["PC1", "PC2"]
    )

    coords.index.name = "sample"

    # Assign conditions using metadata
    coords["Condition"] = metadata.loc[
        coords.index, "condition"
    ]

    coords["Analysis"] = analysis_name

    # --------------------------------------
    # Save individual coordinates
    # --------------------------------------

    coords.to_csv(
        output_dir / f"{analysis_name}_coordinates.csv"
    )

    all_coordinates.append(coords.reset_index())

    # --------------------------------------
    # Store summary
    # --------------------------------------

    pc1 = pca.explained_variance_ratio_[0] * 100
    pc2 = pca.explained_variance_ratio_[1] * 100

    summary_results.append({
        "Analysis": analysis_name,
        "Genes": data.shape[0],
        "PC1_variance": pc1,
        "PC2_variance": pc2,
        "Total_variance": pc1 + pc2
    })

    print(f"PC1: {pc1:.3f}%")
    print(f"PC2: {pc2:.3f}%")
    print(f"Total variance: {pc1 + pc2:.3f}%")


# ==========================================
# SAVE SUMMARY AND COMBINED COORDINATES
# ==========================================

summary_df = pd.DataFrame(summary_results)

summary_df.to_csv(
    output_dir / "PCA_sensitivity_summary.csv",
    index=False
)

combined_coordinates = pd.concat(
    all_coordinates,
    ignore_index=True
)

combined_coordinates.to_csv(
    output_dir / "PCA_sensitivity_all_coordinates.csv",
    index=False
)

print("\nPCA SENSITIVITY SUMMARY")
print(summary_df.to_string(index=False))


# ==========================================
# PLOT FOUR PCA COMPARISONS
# ==========================================

fig, axes = plt.subplots(
    2, 2,
    figsize=(15, 12)
)

axes = axes.flatten()

colors = {
    "Control": "steelblue",
    "Crohns": "indianred"
}

for i, (analysis_name, data) in enumerate(datasets.items()):

    ax = axes[i]

    coords = pd.read_csv(
        output_dir / f"{analysis_name}_coordinates.csv",
        index_col="sample"
    )

    variance_row = summary_df[
        summary_df["Analysis"] == analysis_name
    ].iloc[0]

    for condition, color in colors.items():

        subset = coords[
            coords["Condition"] == condition
        ]

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            color=color,
            s=110,
            edgecolor="black",
            linewidth=0.8,
            label=condition,
            alpha=0.9
        )

        for sample, row in subset.iterrows():

            ax.annotate(
                sample,
                (row["PC1"], row["PC2"]),
                xytext=(5, 6),
                textcoords="offset points",
                fontsize=8
            )

    ax.axhline(
        0,
        color="gray",
        linestyle="--",
        linewidth=0.7
    )

    ax.axvline(
        0,
        color="gray",
        linestyle="--",
        linewidth=0.7
    )

    ax.set_title(
        analysis_name.replace("_", " "),
        fontsize=12,
        fontweight="bold"
    )

    ax.set_xlabel(
        f"PC1 ({variance_row['PC1_variance']:.2f}%)"
    )

    ax.set_ylabel(
        f"PC2 ({variance_row['PC2_variance']:.2f}%)"
    )

    ax.legend()
    ax.grid(
        alpha=0.2
    )

fig.suptitle(
    "PCA Sensitivity Analysis: Mitochondrial and rRNA Gene Removal",
    fontsize=15,
    fontweight="bold"
)

plt.tight_layout()

plt.savefig(
    output_dir / "PCA_sensitivity_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nPCA sensitivity analysis completed successfully.")
print("Results saved in:", output_dir)
