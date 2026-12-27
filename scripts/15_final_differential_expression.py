
import pandas as pd
import numpy as np
from pathlib import Path

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ---------------------------------------
# 1. File paths
# ---------------------------------------

counts_file = "data/processed/filtered_raw_counts.csv"
metadata_file = "data/metadata.csv"
annotation_file = "data/annotation/Human.GRCh38.p13.annot.tsv.gz"

output_dir = Path("results/differential_expression")
output_dir.mkdir(parents=True, exist_ok=True)

# ---------------------------------------
# 2. Load data
# ---------------------------------------

counts = pd.read_csv(counts_file, index_col=0)
metadata = pd.read_csv(metadata_file)

annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

counts.index = counts.index.astype(str)
counts.columns = counts.columns.astype(str)

metadata["sample"] = metadata["sample"].astype(str)
metadata = metadata.set_index("sample")

# ---------------------------------------
# 3. Prepare count matrix
# ---------------------------------------

counts = counts.loc[:, metadata.index]

# PyDESeq2 requires samples as rows
counts = counts.T

# Ensure integer counts
counts = counts.round().astype(int)

# Remove genes with zero counts across all samples
counts = counts.loc[:, counts.sum(axis=0) > 0]

# Confirm sample order
metadata = metadata.loc[counts.index]

print("Sample count:", len(counts))
print("Gene count:", counts.shape[1])

print("\nGroup distribution:")
print(metadata["condition"].value_counts())

# ---------------------------------------
# 4. Run PyDESeq2
# ---------------------------------------

dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    n_cpus=1
)

dds.deseq2()

# ---------------------------------------
# 4A. Export DESeq2 normalized counts
# ---------------------------------------

normalized_counts = pd.DataFrame(
    dds.layers["normed_counts"],
    index=counts.index,
    columns=counts.columns
)

# Convert to genes as rows and samples as columns
normalized_counts = normalized_counts.T

normalized_counts.index.name = "GeneID"

normalized_counts = normalized_counts.reset_index()

normalized_counts.to_csv(
    output_dir / "deseq2_normalized_counts.csv",
    index=False
)

print(
    "\nDESeq2 normalized counts saved:",
    output_dir / "deseq2_normalized_counts.csv"
)


# ---------------------------------------
# 5. Statistical analysis
# ---------------------------------------

stat_res = DeseqStats(
    dds,
    contrast=["condition", "Crohns", "Control"],
    n_cpus=1
)

stat_res.summary()

results = stat_res.results_df.copy()
results.index.name = "GeneID"

# ---------------------------------------
# 6. Add gene annotation
# ---------------------------------------

annotation = annotation.drop_duplicates("GeneID")
annotation = annotation.set_index("GeneID")

results.index = results.index.astype(str)

results = results.join(
    annotation[["Symbol", "Description", "GeneType"]],
    how="left"
)

# ---------------------------------------
# 7. Sort and save results
# ---------------------------------------

results = results.sort_values("padj", na_position="last")

results.to_csv(
    output_dir / "final_DESeq2_all_genes_annotated.csv"
)

significant = results[
    (results["padj"] < 0.05)
    & results["padj"].notna()
]

significant.to_csv(
    output_dir / "significant_DEGs_annotated.csv"
)

# ---------------------------------------
# 8. Upregulated and downregulated genes
# ---------------------------------------

upregulated = significant[
    significant["log2FoldChange"] > 0
]

downregulated = significant[
    significant["log2FoldChange"] < 0
]

upregulated.to_csv(
    output_dir / "upregulated_genes.csv"
)

downregulated.to_csv(
    output_dir / "downregulated_genes.csv"
)

# ---------------------------------------
# 9. Summary
# ---------------------------------------

print("\nFINAL DIFFERENTIAL EXPRESSION SUMMARY")

print("Total genes tested:", len(results))
print("Significant genes:", len(significant))
print("Upregulated genes:", len(upregulated))
print("Downregulated genes:", len(downregulated))

print("\nTop 15 significant genes:")
print(
    significant[
        ["Symbol", "log2FoldChange", "pvalue", "padj"]
    ].head(15).to_string()
)

print("\nAnalysis completed successfully.")
