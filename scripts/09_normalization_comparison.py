
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from pathlib import Path
from pydeseq2.dds import DeseqDataSet

# Project paths
BASE = Path(__file__).resolve().parent.parent
COUNTS_FILE = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"
METADATA_FILE = BASE / "data/metadata.csv"
OUTPUT_DIR = BASE / "results/quality_control"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load raw counts and metadata
counts = pd.read_csv(COUNTS_FILE, sep="\t", index_col=0)
counts = counts.apply(pd.to_numeric)

metadata = pd.read_csv(METADATA_FILE)
metadata = metadata.set_index("sample")

# Keep sample order consistent
counts = counts[metadata.index]

print("Samples:", counts.shape[1])
print("Genes:", counts.shape[0])

# 2. CPM normalization
library_sizes = counts.sum(axis=0)
cpm = counts.div(library_sizes, axis=1) * 1_000_000
log_cpm = np.log2(cpm + 1)

# 3. DESeq2 median-of-ratios normalization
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

# Convert gene IDs to strings in both matrices
log_cpm.index = log_cpm.index.astype(str)
log_deseq.index = log_deseq.index.astype(str)

# Verify matching gene IDs
print("CPM genes:", len(log_cpm.index))
print("DESeq2 genes:", len(log_deseq.index))
print("Common gene IDs:",
      len(log_cpm.index.intersection(log_deseq.index)))

# 4. Select one common set of 500 variable genes
# Use DESeq2-normalized expression to define the common set

variances = log_deseq.var(axis=1)
common_genes = variances.nlargest(500).index

print("\nCommon genes selected:", len(common_genes))


# 5. PCA function using the same genes for both methods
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

    result.to_csv(
        OUTPUT_DIR / f"{method}_common_genes_PCA_coordinates.csv"
    )

    plt.figure(figsize=(8, 6))

    for group in result["condition"].unique():
        subset = result[result["condition"] == group]

        plt.scatter(
            subset["PC1"],
            subset["PC2"],
            label=group,
            s=100
        )

        for sample in subset.index:
            plt.annotate(
                sample,
                (result.loc[sample, "PC1"],
                 result.loc[sample, "PC2"]),
                fontsize=8
            )

    plt.xlabel(
        f"PC1 ({pca.explained_variance_ratio_[0]*100:.2f}%)"
    )
    plt.ylabel(
        f"PC2 ({pca.explained_variance_ratio_[1]*100:.2f}%)"
    )

    plt.title(f"PCA - {method} (Common 500 Genes)")
    plt.legend()
    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / f"{method}_common_genes_PCA.png",
        dpi=300
    )

    plt.close()

    print(f"\n{method} - Common Genes PCA")
    print("PC1:", pca.explained_variance_ratio_[0] * 100)
    print("PC2:", pca.explained_variance_ratio_[1] * 100)
    print("Total:",
          pca.explained_variance_ratio_.sum() * 100)

    print(result)


# 6. Run both methods using identical genes
run_pca(log_cpm, "CPM")
run_pca(log_deseq, "DESeq2")

print("\nCommon-gene normalization comparison completed!")
