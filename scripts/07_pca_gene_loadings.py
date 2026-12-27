
import matplotlib.pyplot as plt
from pathlib import Path
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet

# ==========================================
# PROJECT PATHS
# ==========================================

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")
ANNOTATION_FILE = Path(
    "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
)

OUT = Path("results/quality_control")
OUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD COUNT MATRIX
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

samples = metadata.index.tolist()

counts = counts[samples].apply(
    pd.to_numeric,
    errors="raise"
)

# Filter low-count genes
counts = counts.loc[
    counts.sum(axis=1) >= 10
].astype(int)

# ==========================================
# DESEQ2 NORMALIZATION
# ==========================================

dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition",
    n_cpus=2
)

dds.deseq2()

normalized = pd.DataFrame(
    dds.layers["normed_counts"],
    index=samples,
    columns=counts.index
)

# Log transformation
log_data = np.log2(normalized + 1)

# Select top 500 variable genes
top_genes = (
    log_data.var(axis=0)
    .nlargest(min(500, log_data.shape[1]))
    .index
)

X = log_data[top_genes]

# ==========================================
# PCA ANALYSIS
# ==========================================

pca = PCA(n_components=2)
pca.fit(X)

loadings = pd.DataFrame(
    pca.components_.T,
    index=top_genes,
    columns=["PC1_loading", "PC2_loading"]
)

loadings["PC1_absolute"] = (
    loadings["PC1_loading"].abs()
)

loadings["PC2_absolute"] = (
    loadings["PC2_loading"].abs()
)

# ==========================================
# MAP GENE IDs TO GENE SYMBOLS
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

loadings.index = loadings.index.astype(str)

loadings["Symbol"] = loadings.index.map(
    annotation["Symbol"]
)

loadings["Description"] = loadings.index.map(
    annotation["Description"]
)

print("\nGene ID mapping summary:")
print("Total genes:", len(loadings))
print("Mapped symbols:", loadings["Symbol"].notna().sum())
print("Unmapped symbols:", loadings["Symbol"].isna().sum())

# ==========================================
# SAVE LOADING RESULTS
# ==========================================

loadings.sort_values(
    "PC1_absolute",
    ascending=False
).to_csv(
    OUT / "pca_gene_loadings_PC1.csv"
)

loadings.sort_values(
    "PC2_absolute",
    ascending=False
).to_csv(
    OUT / "pca_gene_loadings_PC2.csv"
)

# ==========================================
# PCA GENE LOADING VISUALIZATIONS
# ==========================================

def plot_top_loadings(loadings, component, output_file):

    loading_column = f"{component}_loading"
    absolute_column = f"{component}_absolute"

    # Select top 15 genes
    top = (
        loadings.nlargest(15, absolute_column)
        .sort_values(loading_column)
    ).copy()

    # Use gene symbols; fall back to GeneID
    symbols = top["Symbol"].fillna("").astype(str).str.strip()

    top["Plot_Label"] = symbols.where(
        symbols != "",
        pd.Series(
            top.index.astype(str),
            index=top.index
        )
    )

    # Colors based on loading direction
    colors = [
        "#2878B5" if value < 0 else "#D9534F"
        for value in top[loading_column]
    ]

    fig, ax = plt.subplots(figsize=(10, 8))

    ax.barh(
        top["Plot_Label"],
        top[loading_column],
        color=colors,
        edgecolor="black",
        linewidth=0.5,
        height=0.7
    )

    # Zero reference line
    ax.axvline(
        0,
        color="black",
        linewidth=0.9
    )

    ax.set_title(
        f"Top 15 Gene Loadings for {component}",
        fontsize=15,
        fontweight="bold",
        pad=15
    )

    ax.set_xlabel(
        f"{component} Loading",
        fontsize=12,
        fontweight="bold"
    )

    ax.set_ylabel(
        "Gene Symbols",
        fontsize=12,
        fontweight="bold"
    )

    ax.tick_params(
        axis="y",
        labelsize=9
    )

    ax.tick_params(
        axis="x",
        labelsize=10
    )

    ax.grid(
        axis="x",
        linestyle=":",
        alpha=0.3
    )

    ax.set_axisbelow(True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()

    plt.savefig(
        OUT / output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.show()
    plt.close(fig)


# ==========================================
# GENERATE PC1 AND PC2 PLOTS
# ==========================================

plot_top_loadings(
    loadings,
    "PC1",
    "pca_gene_loadings_PC1.png"
)

plot_top_loadings(
    loadings,
    "PC2",
    "pca_gene_loadings_PC2.png"
)

# ==========================================
# DISPLAY TOP CONTRIBUTING GENES
# ==========================================

print("\nTop genes contributing to PC1:")

print(
    loadings.nlargest(
        15,
        "PC1_absolute"
    )[
        [
            "Symbol",
            "Description",
            "PC1_loading",
            "PC1_absolute"
        ]
    ]
)

print("\nTop genes contributing to PC2:")

print(
    loadings.nlargest(
        15,
        "PC2_absolute"
    )[
        [
            "Symbol",
            "Description",
            "PC2_loading",
            "PC2_absolute"
        ]
    ]
)

print("\nPCA loading analysis completed.")
print("Generated files:")
print("- pca_gene_loadings_PC1.csv")
print("- pca_gene_loadings_PC2.csv")
print("- pca_gene_loadings_PC1.png")
print("- pca_gene_loadings_PC2.png")
