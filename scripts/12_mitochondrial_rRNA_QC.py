
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# File paths
annotation_file = "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
counts_file = "data/raw/GSE164871_raw_counts.tsv.gz"

output_dir = Path("results/quality_control")
output_dir.mkdir(parents=True, exist_ok=True)

# Load annotation
annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

# Load raw counts
counts = pd.read_csv(
    counts_file,
    sep="\t",
    compression="gzip",
    index_col=0
)

counts.index = counts.index.astype(str)

# Match GeneIDs
annotation = annotation.drop_duplicates(subset="GeneID")
annotation = annotation.set_index("GeneID")

common_ids = counts.index.intersection(annotation.index)

counts = counts.loc[common_ids]
annotation = annotation.loc[common_ids]

print("Matched genes:", len(common_ids))

# Identify mitochondrial genes
mito_mask = (
    annotation["Symbol"].fillna("").str.startswith("MT-")
    | annotation["ChrAcc"].fillna("").str.startswith("NC_012920")
)

# Identify ribosomal RNA genes
rrna_mask = (
    annotation["GeneType"].fillna("").str.lower().str.contains("rrna")
    | annotation["Symbol"].fillna("").str.upper().str.contains(
        r"^RNA(18S|28S|5S|5\.8S)|^MT-RNR"
    )
)

# Create gene groups
gene_groups = {
    "Mitochondrial": mito_mask,
    "rRNA": rrna_mask
}

print("\nGene counts:")
for name, mask in gene_groups.items():
    print(f"{name}: {mask.sum()}")

# Calculate sample-level proportions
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
            category_counts / total * 100 if total > 0 else 0
        )

        row[f"{name}_counts"] = category_counts
        row[f"{name}_percentage"] = percentage

    results.append(row)

qc_df = pd.DataFrame(results)

# Save results
qc_df.to_csv(
    output_dir / "mitochondrial_rRNA_QC.csv",
    index=False
)

# Print results
print("\nSample-level QC:")
print(qc_df.round(3).to_string(index=False))

# Plot percentages
plot_data = qc_df.set_index("Sample")[
    ["Mitochondrial_percentage", "rRNA_percentage"]
]

ax = plot_data.plot(
    kind="bar",
    figsize=(11, 6)
)

ax.set_ylabel("Percentage of total counts")
ax.set_xlabel("Sample")
ax.set_title("Mitochondrial and rRNA Expression QC")
ax.legend(["Mitochondrial", "rRNA"])
plt.xticks(rotation=45)
plt.tight_layout()

plt.savefig(
    output_dir / "mitochondrial_rRNA_QC.png",
    dpi=300
)

plt.show()

print("\nQC analysis completed.")
