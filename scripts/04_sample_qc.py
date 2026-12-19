
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Load data
counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(METADATA_FILE).set_index("sample")

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Calculate sample statistics
qc = pd.DataFrame(index=samples)

qc["condition"] = metadata["condition"]
qc["total_counts"] = counts.sum(axis=0)
qc["detected_genes"] = (counts > 0).sum(axis=0)
qc["zero_count_genes"] = (counts == 0).sum(axis=0)
qc["mean_count"] = counts.mean(axis=0)
qc["median_count"] = counts.median(axis=0)

# Save report
qc.to_csv(OUTPUT_DIR / "sample_qc_report.csv")

print("\nSAMPLE QC REPORT")
print(qc.to_string())

# Library size plot
plt.figure(figsize=(10, 6))

plt.bar(qc.index, qc["total_counts"])

plt.xticks(rotation=45)
plt.ylabel("Total raw counts")
plt.title("Library Size Across Samples")
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "library_size.png",
    dpi=300
)

plt.show()

# Detected genes plot
plt.figure(figsize=(10, 6))

plt.bar(qc.index, qc["detected_genes"])

plt.xticks(rotation=45)
plt.ylabel("Number of detected genes")
plt.title("Detected Genes Across Samples")
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "detected_genes.png",
    dpi=300
)

plt.show()

print("\nQC completed.")
