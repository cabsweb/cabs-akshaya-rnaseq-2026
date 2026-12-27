
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# File paths
BASE = Path(__file__).resolve().parent.parent

ANNOTATION_FILE = (
    BASE / "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
)

COUNTS_FILE = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"

OUTPUT_DIR = BASE / "results/quality_control"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

GROUP_COLORS = {
    "Control": "#2878B5",
    "Crohns": "#D9534F"
}

# 1. Load annotation
annotation = pd.read_csv(
    ANNOTATION_FILE,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

# Check duplicate annotation IDs
duplicate_ids = annotation["GeneID"].duplicated().sum()

print("Duplicate annotation GeneIDs:", duplicate_ids)

annotation = annotation.drop_duplicates(
    subset="GeneID"
)

annotation = annotation.set_index("GeneID")

# 2. Load raw counts
counts = pd.read_csv(
    COUNTS_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

counts.index = counts.index.astype(str)

# 3. Match GeneIDs
common_ids = counts.index.intersection(annotation.index)

print("\nOriginal count genes:", len(counts))
print("Original annotation genes:", len(annotation))
print("Matched genes:", len(common_ids))
print("Unmatched count genes:", len(counts.index.difference(common_ids)))

counts = counts.loc[common_ids]
annotation = annotation.loc[common_ids]

# 4. Identify mitochondrial genes
mito_mask = (
    annotation["Symbol"].fillna("").str.startswith("MT-")
    | annotation["ChrAcc"].fillna("").str.startswith("NC_012920")
)

# 5. Identify ribosomal RNA genes
rrna_mask = (
    annotation["GeneType"]
    .fillna("")
    .str.lower()
    .str.contains("rrna")
    | annotation["Symbol"]
    .fillna("")
    .str.upper()
    .str.contains(r"^RNA(18S|28S|5S|5\.8S)|^MT-RNR")
)

# 6. Report gene groups
gene_groups = {
    "Mitochondrial": mito_mask,
    "rRNA": rrna_mask
}

print("\nGene counts:")

for name, mask in gene_groups.items():
    print(f"{name}: {mask.sum()}")

overlap = mito_mask & rrna_mask

print("Genes overlapping both groups:", overlap.sum())

# 7. Calculate sample-level proportions
results = []

for sample in counts.columns:

    total = counts[sample].sum()

    row = {
        "Sample": sample,
        "Total_counts": total
    }

    for name, mask in gene_groups.items():

        category_counts = counts.loc[mask, sample].sum()

        percentage = (
            category_counts / total * 100
            if total > 0 else 0
        )

        row[f"{name}_counts"] = category_counts
        row[f"{name}_percentage"] = percentage

    results.append(row)

qc_df = pd.DataFrame(results)

# 8. Add sample condition
metadata = pd.read_csv(
    BASE / "data/metadata.csv"
)

metadata["sample"] = metadata["sample"].astype(str)

condition_map = metadata.set_index("sample")["condition"]

qc_df["condition"] = qc_df["Sample"].map(condition_map)

# 9. Save results
qc_df.to_csv(
    OUTPUT_DIR / "mitochondrial_rRNA_QC.csv",
    index=False
)

# 10. Print results
print("\nSample-level QC:")

print(
    qc_df.round(3).to_string(index=False)
)

# 11. Plot percentages
plot_data = qc_df.set_index("Sample")[
    ["Mitochondrial_percentage", "rRNA_percentage"]
]

fig, ax = plt.subplots(figsize=(11, 6))

x = np.arange(len(plot_data))
width = 0.35

ax.bar(
    x - width / 2,
    plot_data["Mitochondrial_percentage"],
    width,
    label="Mitochondrial",
    color="#2878B5"
)

ax.bar(
    x + width / 2,
    plot_data["rRNA_percentage"],
    width,
    label="rRNA",
    color="#D9534F"
)

ax.set_ylabel("Percentage of total counts")
ax.set_xlabel("Sample")
ax.set_title(
    "Mitochondrial and rRNA Expression QC",
    fontsize=14,
    fontweight="bold"
)

ax.set_xticks(x)
ax.set_xticklabels(plot_data.index, rotation=45)

ax.legend(title="Gene category")
ax.grid(axis="y", alpha=0.2)

fig.patch.set_facecolor("white")
ax.set_facecolor("white")

plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "mitochondrial_rRNA_QC.png",
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

plt.close()

print("\nQC analysis completed.")
