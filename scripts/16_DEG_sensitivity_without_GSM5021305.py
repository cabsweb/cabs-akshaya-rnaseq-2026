
import pandas as pd
import numpy as np
from pathlib import Path

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Paths
counts_file = "data/processed/filtered_raw_counts.csv"
metadata_file = "data/metadata.csv"
primary_file = "results/differential_expression/final_DESeq2_all_genes_annotated.csv"

output_dir = Path("results/differential_expression")
output_dir.mkdir(parents=True, exist_ok=True)

# Load data
counts = pd.read_csv(counts_file, index_col=0)
metadata = pd.read_csv(metadata_file).set_index("sample")

counts.index = counts.index.astype(str)
counts.columns = counts.columns.astype(str)
metadata.index = metadata.index.astype(str)

# Remove the potential outlier from this sensitivity analysis only
excluded_sample = "GSM5021305"

counts = counts.drop(columns=[excluded_sample])
metadata = metadata.drop(index=excluded_sample)

# Prepare matrix
counts = counts.loc[:, metadata.index].T
counts = counts.round().astype(int)
counts = counts.loc[:, counts.sum(axis=0) > 0]

metadata = metadata.loc[counts.index]

print("Samples:", len(counts))
print("Genes:", counts.shape[1])
print(metadata["condition"].value_counts())

# Run PyDESeq2
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    n_cpus=1
)

dds.deseq2()

stats = DeseqStats(
    dds,
    contrast=["condition", "Crohns", "Control"],
    n_cpus=1
)

stats.summary()

# Save results
results = stats.results_df.copy()
results.index = results.index.astype(str)
results.index.name = "GeneID"

results.to_csv(
    output_dir / "DESeq2_without_GSM5021305.csv"
)

# Load primary results
primary = pd.read_csv(
    primary_file,
    index_col=0
)

primary.index = primary.index.astype(str)

# Compare results
comparison = primary[
    ["log2FoldChange", "padj"]
].join(
    results[["log2FoldChange", "padj"]],
    how="inner",
    lsuffix="_primary",
    rsuffix="_without_sample"
)

# Significant genes
primary_sig = (
    comparison["padj_primary"].notna()
    & (comparison["padj_primary"] < 0.05)
)

sensitivity_sig = (
    comparison["padj_without_sample"].notna()
    & (comparison["padj_without_sample"] < 0.05)
)

both_sig = primary_sig & sensitivity_sig

comparison["significant_primary"] = primary_sig
comparison["significant_without_sample"] = sensitivity_sig

comparison.to_csv(
    output_dir / "DEG_sensitivity_comparison.csv"
)

# Fold-change correlation
valid = comparison[
    ["log2FoldChange_primary", "log2FoldChange_without_sample"]
].dropna()

correlation = valid.corr().iloc[0, 1]

# Direction agreement
direction_agreement = (
    np.sign(valid["log2FoldChange_primary"])
    == np.sign(valid["log2FoldChange_without_sample"])
).mean() * 100

# Summary
print("\nSENSITIVITY ANALYSIS SUMMARY")

print("Primary significant genes:", int(primary_sig.sum()))
print("Without GSM5021305:", int(sensitivity_sig.sum()))
print("Significant in both:", int(both_sig.sum()))

print(
    "Fold-change correlation:",
    round(correlation, 4)
)

print(
    "Fold-change direction agreement:",
    round(direction_agreement, 2), "%"
)

print("\nTop genes without GSM5021305:")

print(
    results.sort_values("padj")[
        ["baseMean", "log2FoldChange", "pvalue", "padj"]
    ].head(15).to_string()
)

print("\nSensitivity analysis completed.")
