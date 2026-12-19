
from pathlib import Path

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")
OUTPUT_DIR = Path("results/differential_expression")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Load count matrix and metadata
counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(METADATA_FILE).set_index("sample")

# Match the sample order
samples = metadata.index.tolist()
missing = [sample for sample in samples if sample not in counts.columns]

if missing:
    raise ValueError(f"Missing samples: {missing}")

counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Validate raw counts
if (counts < 0).any().any():
    raise ValueError("Negative values found in raw counts.")

if not (counts.values == counts.values.astype(int)).all():
    raise ValueError("Counts must be integers.")

# Remove genes with very low total counts
counts = counts.loc[counts.sum(axis=1) >= 10].astype(int)

# Set Control as the reference group
metadata["condition"] = pd.Categorical(
    metadata["condition"],
    categories=["Control", "Crohns"]
)

print("Samples:", len(samples))
print("Genes after filtering:", len(counts))
print(metadata["condition"].value_counts())

# Run PyDESeq2
dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    n_cpus=2
)

dds.deseq2()

# Crohns compared with Control
stats = DeseqStats(
    dds,
    contrast=["condition", "Crohns", "Control"],
    n_cpus=2
)

stats.summary()

results = stats.results_df.sort_values("padj", na_position="last")
results.to_csv(OUTPUT_DIR / "initial_deseq2_results.csv")

print("\nInitial PyDESeq2 analysis completed.")
print("\nTop results:")
print(results.head(10))

print("\nGenes with adjusted p-value < 0.05:")
print((results["padj"] < 0.05).sum())
