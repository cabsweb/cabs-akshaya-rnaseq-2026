from pathlib import Path
import pandas as pd
import numpy as np

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ==========================================
# PATHS
# ==========================================

BASE = Path(__file__).resolve().parent.parent

DATA_DIR = BASE / "data" / "validation"

OUTPUT_DIR = (
    BASE / "results" / "independent_validation"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

COUNT_FILE = DATA_DIR / "GSE221161_colon_counts_rounded.csv"
METADATA_FILE = DATA_DIR / "GSE221161_colon_metadata_analysis.csv"

# ==========================================
# LOAD DATA
# ==========================================

counts = pd.read_csv(COUNT_FILE, index_col="gene")
metadata = pd.read_csv(METADATA_FILE, index_col=0)
metadata.index.name = "GSM"

metadata = metadata.loc[counts.columns].copy()

counts = counts.astype("int64")

metadata["status"] = pd.Categorical(
    metadata["status"],
    categories=["nonIBD", "CD"]
)

metadata["batch"] = metadata["batch"].astype(str)
metadata["sex"] = metadata["sex"].astype(str)

print("Original count matrix:", counts.shape)
print("\nSample groups:")
print(metadata["status"].value_counts())

# ==========================================
# LOW-EXPRESSION FILTERING
# ==========================================

library_sizes = counts.sum(axis=0)

median_library_size = library_sizes.median()

cpm = counts.div(library_sizes, axis=1) * 1_000_000

# Approximate edgeR-style CPM threshold
cpm_threshold = 10 / median_library_size * 1_000_000

# Effective sample requirement for the two groups
minimum_samples = int(np.ceil(
    10 + (45 - 10) * 0.70
))

keep = (
    (cpm > cpm_threshold).sum(axis=1) >= minimum_samples
) & (
    counts.sum(axis=1) >= 15
)

filtered_counts = counts.loc[keep].copy()

print("\nFiltering summary:")
print("Genes before filtering:", len(counts))
print("Genes retained:", len(filtered_counts))
print("Genes removed:", len(counts) - len(filtered_counts))
print("CPM threshold:", cpm_threshold)
print("Minimum samples above threshold:", minimum_samples)

if filtered_counts.empty:
    raise ValueError("No genes remained after filtering.")

# ==========================================
# PYDESEQ2 ANALYSIS
# ==========================================

# PyDESeq2 expects samples in rows and genes in columns
counts_for_deseq = filtered_counts.T.copy()

# Align metadata with count matrix sample order
metadata_for_deseq = metadata.loc[counts_for_deseq.index].copy()

print("\nFinal PyDESeq2 input:")
print("Counts:", counts_for_deseq.shape)
print("Metadata:", metadata_for_deseq.shape)
print("Sample order matches:",
      list(counts_for_deseq.index) == list(metadata_for_deseq.index))

dds = DeseqDataSet(
    counts=counts_for_deseq,
    metadata=metadata_for_deseq,
    design="~ batch + sex + status",
    refit_cooks=True,
    n_cpus=4,
    quiet=False
)

print("\nRunning PyDESeq2...")
dds.deseq2()

# ==========================================
# CROHN'S VS NON-IBD
# ==========================================

stats = DeseqStats(
    dds,
    contrast=["status", "CD", "nonIBD"],
    alpha=0.05,
    cooks_filter=True,
    independent_filter=True,
    n_cpus=4,
    quiet=False
)

stats.summary()

results = stats.results_df.copy()
results.index.name = "gene"
results = results.reset_index()

results = results.sort_values(
    "padj",
    na_position="last"
)

# ==========================================
# SIGNIFICANT GENES
# ==========================================

significant = results[
    (results["padj"] < 0.05) &
    results["padj"].notna()
].copy()

significant["direction"] = np.where(
    significant["log2FoldChange"] > 0,
    "Upregulated in CD",
    "Downregulated in CD"
)

# ==========================================
# SAVE RESULTS
# ==========================================

results.to_csv(
    OUTPUT_DIR / "GSE221161_all_DE_results.csv",
    index=False
)

significant.to_csv(
    OUTPUT_DIR / "GSE221161_significant_DEGs.csv",
    index=False
)

filtered_counts.to_csv(
    OUTPUT_DIR / "GSE221161_filtered_counts.csv"
)
# ==========================================
# BATCH SENSITIVITY ANALYSIS
# ==========================================

print("\nRunning sensitivity model without batch...")

dds_sensitivity = DeseqDataSet(
    counts=counts_for_deseq,
    metadata=metadata_for_deseq,
    design="~ sex + status",
    refit_cooks=True,
    n_cpus=4,
    quiet=False
)

dds_sensitivity.deseq2()

stats_sensitivity = DeseqStats(
    dds_sensitivity,
    contrast=["status", "CD", "nonIBD"],
    alpha=0.05,
    cooks_filter=True,
    independent_filter=True,
    n_cpus=4,
    quiet=False
)

stats_sensitivity.summary()

sensitivity_results = stats_sensitivity.results_df.copy()
sensitivity_results.index.name = "gene"
sensitivity_results = sensitivity_results.reset_index()

sensitivity_results.to_csv(
    OUTPUT_DIR / "GSE221161_no_batch_DE_results.csv",
    index=False
)

print("\nSensitivity analysis completed.")
print("Genes tested:", len(sensitivity_results))
print(
    "Significant DEGs:",
    (
        (sensitivity_results["padj"] < 0.05) &
        sensitivity_results["padj"].notna()
    ).sum()
)
# PyDESeq2 requires samples as rows and genes as columns
filtered_counts = filtered_counts.T

# Ensure metadata follows exactly the same sample order
metadata = metadata.loc[filtered_counts.index].copy()

print("\nPyDESeq2 input dimensions:")
print("Counts:", filtered_counts.shape)
print("Metadata:", metadata.shape)
print("Sample order matches:", 
      list(filtered_counts.index) == list(metadata.index))
# ==========================================
# SUMMARY
# ==========================================

up = (significant["log2FoldChange"] > 0).sum()
down = (significant["log2FoldChange"] < 0).sum()

print("\n========== VALIDATION ANALYSIS SUMMARY ==========")

print("Samples:", counts.shape[1])
print("Genes tested:", counts_for_deseq.shape[1])
print("Significant DEGs:", len(significant))
print("Upregulated in CD:", up)
print("Downregulated in CD:", down)

print("\nTop 15 significant genes:")
print(
    significant[
        ["gene", "log2FoldChange", "pvalue", "padj"]
    ].head(15).to_string(index=False)
)

print("\nResults saved in:")
print(OUTPUT_DIR)