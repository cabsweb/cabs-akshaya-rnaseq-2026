
import pandas as pd
from pathlib import Path

# Project paths
BASE = Path(__file__).resolve().parent.parent

ANNOTATION_FILE = (
    BASE / "data/annotation/Human.GRCh38.p13.annot.tsv.gz"
)

COUNTS_FILE = BASE / "data/raw/GSE164871_raw_counts.tsv.gz"

OUTPUT_DIR = BASE / "results/quality_control"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load files
annotation = pd.read_csv(
    ANNOTATION_FILE,
    sep="\t",
    compression="gzip",
    low_memory=False,
    dtype={"GeneID": str}
)

counts = pd.read_csv(
    COUNTS_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

counts.index = counts.index.astype(str)

annotation = (
    annotation
    .drop_duplicates("GeneID")
    .set_index("GeneID")
)

# 2. Match genes
common = counts.index.intersection(annotation.index)

print("Original count genes:", len(counts))
print("Matched genes:", len(common))
print("Unmatched count genes:", len(counts.index.difference(common)))

counts = counts.loc[common]
annotation = annotation.loc[common]

# 3. Validate sample
sample = "GSM5021305"

if sample not in counts.columns:
    raise ValueError(
        f"Sample {sample} not found in count matrix."
    )

# 4. Identify mitochondrial and rRNA genes
symbols = annotation["Symbol"].fillna("").str.upper()
gene_types = annotation["GeneType"].fillna("").str.lower()
chromosomes = annotation["ChrAcc"].fillna("")

mito = (
    symbols.str.startswith("MT-")
    | chromosomes.str.startswith("NC_012920")
)

rrna = (
    gene_types.str.contains("rrna", regex=False)
    | symbols.str.contains(
        r"^(?:RNA(?:18S|28S|5S|5\.8S)|MT-RNR)",
        regex=True
    )
)

# 5. Check overlap between categories
overlap = mito & rrna

print("\nGene category counts:")
print("Mitochondrial genes:", mito.sum())
print("rRNA genes:", rrna.sum())
print("Genes in both categories:", overlap.sum())

# 6. Investigate GSM5021305
for category, mask in [
    ("Mitochondrial", mito),
    ("rRNA", rrna)
]:

    table = pd.DataFrame({
        "GeneID": counts.index[mask],
        "Symbol": annotation.loc[mask, "Symbol"].values,
        "GeneType": annotation.loc[mask, "GeneType"].values,
        "GSM5021305_counts": counts.loc[mask, sample].values
    })

    table = table.sort_values(
        "GSM5021305_counts",
        ascending=False
    )

    table.to_csv(
        OUTPUT_DIR / f"GSM5021305_top_{category}_genes.csv",
        index=False
    )

    print(f"\nTop 15 {category} genes in {sample}:")
    print(table.head(15).to_string(index=False))

# 7. Compare mitochondrial counts across samples
mito_counts = counts.loc[mito].sum(axis=0)
total_counts = counts.sum(axis=0)

comparison = pd.DataFrame({
    "Total_counts": total_counts,
    "Mitochondrial_counts": mito_counts,
    "Mitochondrial_percentage":
        mito_counts / total_counts * 100
})

comparison.to_csv(
    OUTPUT_DIR / "mitochondrial_sample_comparison.csv"
)

print("\nMitochondrial comparison:")
print(comparison.round(3).to_string())

# 8. Calculate unique combined mitochondrial/rRNA contribution
combined_mask = mito | rrna

combined_counts = counts.loc[combined_mask].sum(axis=0)

combined = pd.DataFrame({
    "Combined_counts": combined_counts,
    "Combined_percentage":
        combined_counts / total_counts * 100
})

combined.to_csv(
    OUTPUT_DIR / "mitochondrial_rRNA_combined_QC.csv"
)

print("\nCombined mitochondrial + rRNA contribution:")
print(combined.round(3).to_string())

print("\nOutlier investigation completed!")
