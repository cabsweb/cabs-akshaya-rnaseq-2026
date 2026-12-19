
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

from pathlib import Path

# -----------------------------------------
# 1. File paths
# -----------------------------------------

counts_file = "data/processed/filtered_raw_counts.csv"
metadata_file = "data/metadata.csv"

deg_file = (
    "results/differential_expression/"
    "final_DESeq2_all_genes_annotated.csv"
)

output_dir = Path("results/visualizations")
output_dir.mkdir(parents=True, exist_ok=True)

# -----------------------------------------
# 2. Load data
# -----------------------------------------

counts = pd.read_csv(counts_file, index_col=0)
metadata = pd.read_csv(metadata_file)

deg = pd.read_csv(deg_file, index_col=0)

counts.index = counts.index.astype(str)
counts.columns = counts.columns.astype(str)
deg.index = deg.index.astype(str)

metadata["sample"] = metadata["sample"].astype(str)
metadata = metadata.set_index("sample")

counts = counts.loc[:, metadata.index]

# -----------------------------------------
# 3. Volcano plot
# -----------------------------------------

deg = deg.dropna(subset=["log2FoldChange", "padj"]).copy()

deg["-log10_padj"] = -np.log10(
    deg["padj"].clip(lower=1e-300)
)

deg["Regulation"] = "Not significant"

deg.loc[
    (deg["padj"] < 0.05) &
    (deg["log2FoldChange"] > 0),
    "Regulation"
] = "Upregulated"

deg.loc[
    (deg["padj"] < 0.05) &
    (deg["log2FoldChange"] < 0),
    "Regulation"
] = "Downregulated"

plt.figure(figsize=(11, 8))

palette = {
    "Upregulated": "red",
    "Downregulated": "blue",
    "Not significant": "lightgray"
}

sns.scatterplot(
    data=deg,
    x="log2FoldChange",
    y="-log10_padj",
    hue="Regulation",
    palette=palette,
    alpha=0.7,
    s=25,
    edgecolor=None
)

plt.axhline(
    -np.log10(0.05),
    linestyle="--",
    color="black",
    linewidth=1
)

plt.axvline(0, color="black", linewidth=0.8)

# Label top 10 significant genes
top_genes = deg[
    deg["padj"] < 0.05
].nsmallest(10, "padj")

for gene_id, row in top_genes.iterrows():

    label = row["Symbol"] if pd.notna(
        row.get("Symbol")
    ) else gene_id

    plt.annotate(
        label,
        (row["log2FoldChange"], row["-log10_padj"]),
        fontsize=8,
        xytext=(4, 4),
        textcoords="offset points"
    )

plt.title(
    "Volcano Plot: Crohn's Disease vs Healthy Control",
    fontsize=14
)

plt.xlabel("Log2 Fold Change")
plt.ylabel("-Log10 Adjusted P-value")
plt.legend(title="Gene regulation")
plt.tight_layout()

plt.savefig(
    output_dir / "Crohns_Volcano_Plot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("Volcano plot saved.")

# -----------------------------------------
# 4. Select top 30 significant genes
# -----------------------------------------

significant = deg[
    deg["padj"] < 0.05
].copy()

top30 = significant.nsmallest(30, "padj")

top30.to_csv(
    output_dir / "Top30_significant_genes.csv"
)

print("\nTop 30 significant genes:")
print(
    top30[
        ["Symbol", "log2FoldChange", "padj"]
    ].to_string()
)

# -----------------------------------------
# 5. Normalize counts using CPM
# -----------------------------------------

library_sizes = counts.sum(axis=0)

cpm = counts.div(library_sizes, axis=1) * 1_000_000

log_cpm = np.log2(cpm + 1)

# Select top 30 genes
heatmap_data = log_cpm.loc[
    log_cpm.index.intersection(top30.index)
]

# -----------------------------------------
# 6. Row-wise Z-score transformation
# -----------------------------------------

row_means = heatmap_data.mean(axis=1)

row_stds = heatmap_data.std(axis=1).replace(0, np.nan)

heatmap_z = heatmap_data.sub(
    row_means, axis=0
).div(
    row_stds, axis=0
).fillna(0)

# Use gene symbols as row labels
symbol_map = deg["Symbol"].to_dict()

heatmap_z.index = [
    f"{symbol_map.get(gene, gene)} ({gene})"
    for gene in heatmap_z.index
]

# -----------------------------------------
# 7. Generate heatmap
# -----------------------------------------

column_colors = metadata["condition"].map({
    "Control": "skyblue",
    "Crohns": "salmon"
})

g = sns.clustermap(
    heatmap_z,
    cmap="RdBu_r",
    center=0,
    col_colors=column_colors,
    figsize=(13, 12),
    linewidths=0.2,
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "Row Z-score"}
)

g.fig.suptitle(
    "Top 30 Differentially Expressed Genes",
    y=1.02,
    fontsize=15
)

g.ax_heatmap.set_xlabel("Samples")
g.ax_heatmap.set_ylabel("Genes")

g.savefig(
    output_dir / "Crohns_Top30_Gene_Heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nHeatmap saved.")
print("\nVisualization workflow completed.")
