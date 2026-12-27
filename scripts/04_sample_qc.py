
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# ==========================================
# PROJECT PATHS
# ==========================================

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUTPUT_DIR = Path("results/quality_control")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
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

# ==========================================
# CALCULATE SAMPLE QC STATISTICS
# ==========================================

qc = pd.DataFrame(index=samples)

qc["condition"] = metadata["condition"]
qc["total_counts"] = counts.sum(axis=0)
qc["detected_genes"] = (counts > 0).sum(axis=0)
qc["zero_count_genes"] = (counts == 0).sum(axis=0)
qc["mean_count"] = counts.mean(axis=0)
qc["median_count"] = counts.median(axis=0)

# ==========================================
# SAVE QC REPORT
# ==========================================

qc.to_csv(
    OUTPUT_DIR / "sample_qc_report.csv"
)

print("\nSAMPLE QC REPORT")
print(qc.to_string())

# ==========================================
# CONSISTENT GROUP COLORS
# ==========================================

group_colors = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

bar_colors = [
    group_colors.get(group, "#8492A6")
    for group in qc["condition"]
]

# ==========================================
# PLOT 1: LIBRARY SIZE
# ==========================================

fig, ax = plt.subplots(figsize=(11, 6))

bars = ax.bar(
    qc.index,
    qc["total_counts"],
    color=bar_colors,
    edgecolor="white",
    linewidth=0.8,
    width=0.65
)

# Add values above bars
for bar in bars:
    height = bar.get_height()

    ax.annotate(
        f"{height:,.0f}",
        xy=(bar.get_x() + bar.get_width() / 2, height),
        xytext=(0, 5),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=8
    )

ax.set_title(
    "Library Size Across Samples",
    fontsize=15,
    fontweight="bold",
    pad=15
)

ax.set_xlabel("Samples", fontsize=11, fontweight="bold")
ax.set_ylabel("Total Raw Counts", fontsize=11, fontweight="bold")

ax.set_xticks(range(len(qc.index)))
ax.set_xticklabels(
    qc.index,
    rotation=35,
    ha="right",
    fontsize=9
)

ax.grid(
    axis="y",
    linestyle="--",
    alpha=0.3
)

ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.margins(y=0.15)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "library_size.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()
plt.close(fig)

# ==========================================
# PLOT 2: DETECTED GENES
# ==========================================

fig, ax = plt.subplots(figsize=(11, 6))

bars = ax.bar(
    qc.index,
    qc["detected_genes"],
    color=bar_colors,
    edgecolor="white",
    linewidth=0.8,
    width=0.65
)

# Add values above bars
for bar in bars:
    height = bar.get_height()

    ax.annotate(
        f"{height:,.0f}",
        xy=(bar.get_x() + bar.get_width() / 2, height),
        xytext=(0, 5),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=9
    )

ax.set_title(
    "Detected Genes Across Samples",
    fontsize=15,
    fontweight="bold",
    pad=15
)

ax.set_xlabel("Samples", fontsize=11, fontweight="bold")
ax.set_ylabel("Number of Detected Genes", fontsize=11, fontweight="bold")

ax.set_xticks(range(len(qc.index)))
ax.set_xticklabels(
    qc.index,
    rotation=35,
    ha="right",
    fontsize=9
)

ax.grid(
    axis="y",
    linestyle="--",
    alpha=0.3
)

ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.margins(y=0.15)

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "detected_genes.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.show()
plt.close(fig)

# ==========================================
# COMPLETION
# ==========================================

print("\nQC visualization files saved:")
print("1. library_size.png")
print("2. detected_genes.png")
print("3. sample_qc_report.csv")

print("\nQC completed successfully.")
