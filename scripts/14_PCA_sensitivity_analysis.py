
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# --------------------------------------------------
# 1. Load data
# --------------------------------------------------

counts_file = "data/raw/GSE164871_raw_counts.tsv.gz"
annotation_file = "data/annotation/Human.GRCh38.p13.annot.tsv.gz"

output_dir = Path("results/quality_control/PCA_sensitivity")
output_dir.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(
    counts_file,
    sep="\t",
    compression="gzip",
    index_col=0
)

annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

counts.index = counts.index.astype(str)

annotation = (
    annotation.drop_duplicates("GeneID")
    .set_index("GeneID")
)

# Match genes
common = counts.index.intersection(annotation.index)

counts = counts.loc[common]
annotation = annotation.loc[common]

# --------------------------------------------------
# 2. Low-count filtering
# --------------------------------------------------

filtered = counts.loc[
    (counts >= 10).sum(axis=1) >= 4
].copy()

print("Genes before filtering:", counts.shape[0])
print("Genes after filtering:", filtered.shape[0])

# --------------------------------------------------
# 3. Identify gene categories
# --------------------------------------------------

symbols = annotation.loc[filtered.index, "Symbol"].fillna("").str.upper()

gene_types = (
    annotation.loc[filtered.index, "GeneType"]
    .fillna("")
    .str.lower()
)

chromosomes = (
    annotation.loc[filtered.index, "ChrAcc"]
    .fillna("")
)

mito_mask = (
    symbols.str.startswith("MT-")
    | chromosomes.str.startswith("NC_012920")
)

rrna_mask = (
    gene_types.str.contains("rrna", regex=False)
    | symbols.str.contains(
        r"^(?:RNA(?:18S|28S|5S|5\.8S)|MT-RNR)",
        regex=True
    )
)

print("Filtered mitochondrial genes:", mito_mask.sum())
print("Filtered rRNA genes:", rrna_mask.sum())

# --------------------------------------------------
# 4. Define four datasets
# --------------------------------------------------

datasets = {
    "All_genes": filtered,
    "Without_mito": filtered.loc[~mito_mask],
    "Without_rRNA": filtered.loc[~rrna_mask],
    "Without_mito_rRNA": filtered.loc[~(mito_mask | rrna_mask)]
}

# --------------------------------------------------
# 5. DESeq2-style median-of-ratios normalization
# --------------------------------------------------

def normalize_counts(data):

    values = data.to_numpy(dtype=float)

    # Geometric means using only genes with no zero counts
    positive = np.all(values > 0, axis=1)

    if positive.sum() == 0:
        raise ValueError("No genes available for size-factor estimation.")

    log_geomeans = np.mean(
        np.log(values[positive]),
        axis=1
    )

    geomeans = np.exp(log_geomeans)

    ratios = values[positive] / geomeans[:, None]

    size_factors = np.median(ratios, axis=0)

    normalized = values / size_factors

    return pd.DataFrame(
        np.log2(normalized + 1),
        index=data.index,
        columns=data.columns
    ), size_factors

# --------------------------------------------------
# 6. Perform PCA for each dataset
# --------------------------------------------------

results = []
variance_results = []
plot_data = {}

for name, data in datasets.items():

    print(f"\nRunning PCA: {name}")

    expression, size_factors = normalize_counts(data)

    # Select top 500 variable genes
    variances = expression.var(axis=1)

    top_genes = variances.nlargest(
        min(500, len(variances))
    ).index

    selected = expression.loc[top_genes]

    # Transpose: samples x genes
    X = selected.T

    # Standardize genes
    X_scaled = StandardScaler().fit_transform(X)

    pca = PCA(n_components=2)

    coordinates = pca.fit_transform(X_scaled)

    coords = pd.DataFrame(
        coordinates,
        index=X.index,
        columns=["PC1", "PC2"]
    )

    coords.index.name = "Sample"
    coords["Condition"] = [
        "Control" if sample.endswith(("1302", "1303", "1304", "1305"))
        else "Crohns"
        for sample in coords.index
    ]

    coords.to_csv(
        output_dir / f"{name}_coordinates.csv"
    )

    variance = pca.explained_variance_ratio_ * 100

    variance_results.append({
        "Analysis": name,
        "Genes_used": len(data),
        "PC1_variance": variance[0],
        "PC2_variance": variance[1],
        "Total_variance": variance.sum()
    })

    coords["Analysis"] = name
    results.append(coords.reset_index())

    plot_data[name] = coords

    print("Genes used:", len(data))
    print("Size factors:", np.round(size_factors, 3))
    print("PC1 variance:", round(variance[0], 3))
    print("PC2 variance:", round(variance[1], 3))
    print("Total variance:", round(variance.sum(), 3))

# --------------------------------------------------
# 7. Save summary
# --------------------------------------------------

summary = pd.DataFrame(variance_results)

summary.to_csv(
    output_dir / "PCA_sensitivity_summary.csv",
    index=False
)

all_coordinates = pd.concat(results, ignore_index=True)

all_coordinates.to_csv(
    output_dir / "PCA_sensitivity_all_coordinates.csv",
    index=False
)

print("\nPCA sensitivity summary:")
print(summary.round(3).to_string(index=False))

# --------------------------------------------------
# 8. Plot four PCA comparisons
# --------------------------------------------------

fig, axes = plt.subplots(2, 2, figsize=(13, 10))

for ax, (name, coords) in zip(
    axes.flatten(),
    plot_data.items()
):

    for condition in ["Control", "Crohns"]:

        subset = coords[
            coords["Condition"] == condition
        ]

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            label=condition,
            s=85
        )

        for sample, row in subset.iterrows():
            ax.annotate(
                sample,
                (row["PC1"], row["PC2"]),
                fontsize=8,
                xytext=(5, 5),
                textcoords="offset points"
            )

    variance_row = summary[
        summary["Analysis"] == name
    ].iloc[0]

    ax.set_title(
        f"{name}\n"
        f"PC1: {variance_row['PC1_variance']:.2f}% | "
        f"PC2: {variance_row['PC2_variance']:.2f}%"
    )

    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.legend()
    ax.grid(alpha=0.2)

plt.tight_layout()

plt.savefig(
    output_dir / "PCA_sensitivity_comparison.png",
    dpi=300
)

plt.show()

print("\nPCA sensitivity analysis completed.")
