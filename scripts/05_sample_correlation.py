
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(METADATA_FILE).set_index("sample")

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")

# Remove low-expression genes
counts = counts.loc[counts.sum(axis=1) >= 10]

# Log2 CPM transformation
library_sizes = counts.sum(axis=0)
cpm = counts.div(library_sizes, axis=1) * 1_000_000
log_cpm = np.log2(cpm + 1)

# Calculate Pearson correlation
correlation = log_cpm.corr(method="pearson")

correlation.to_csv(
    OUTPUT_DIR / "sample_correlation.csv"
)

# Plot heatmap
plt.figure(figsize=(9, 7))

sns.heatmap(
    correlation,
    annot=True,
    cmap="vlag",
    vmin=0,
    vmax=1,
    fmt=".2f"
)

plt.title("Sample-to-Sample Expression Correlation")
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "sample_correlation_heatmap.png",
    dpi=300
)

plt.show()

print("\nSample correlation matrix:")
print(correlation.round(3))

print("\nCorrelation analysis completed.")
