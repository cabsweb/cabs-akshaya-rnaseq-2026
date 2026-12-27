
import pandas as pd
from pathlib import Path

# Project directory
BASE_DIR = Path(__file__).resolve().parent.parent

# Input files
de_file = BASE_DIR / "results/differential_expression/final_DESeq2_all_genes_annotated.csv"

# Output directory
output_dir = BASE_DIR / "results/biological_interpretation"
output_dir.mkdir(parents=True, exist_ok=True)

# Read differential expression results
df = pd.read_csv(de_file)

print("Input file:", de_file)
print("Data shape:", df.shape)

print("\nAvailable columns:")
print(df.columns.tolist())

print("\nFirst 5 rows:")
print(df.head().to_string(index=False))

print("\nNumber of rows:", len(df))
print("\nExample gene symbols:")
print(df["Symbol"].dropna().head(20).tolist())

# Important genes selected from the DEG results
key_genes = [
    "CXCL10", "CCL4", "SAA2", "IL1A", "SOCS3",
    "GBP1", "GBP4", "GBP5", "UBE2L6", "REG3A",
    "ADAMTS4", "PLAU", "PDPN", "ICAM1", "CASP1"
]

# Check available gene symbols
if "Symbol" not in df.columns:
    raise ValueError("Symbol column not found. Check the input file.")

# Select genes
selected = df[df["Symbol"].isin(key_genes)].copy()

# Keep useful columns that actually exist
wanted_columns = [
    "GeneID", "Symbol", "Description",
    "log2FoldChange", "padj",
    "GeneType", "GOFunction", "GOProcess", "GOComponent"
]

available_columns = [c for c in wanted_columns if c in selected.columns]
selected = selected[available_columns]

# Add regulation status
selected["Regulation"] = selected["log2FoldChange"].apply(
    lambda x: (
        "Upregulated" if x > 0
        else "Downregulated" if x < 0
        else "No change"
    ) if pd.notna(x) else "Unknown"
)

# Add interpretation categories
categories = {
    "CXCL10": "Chemokine signalling",
    "CCL4": "Chemokine signalling",
    "SAA2": "Acute-phase response",
    "IL1A": "Inflammatory cytokine signalling",
    "SOCS3": "Cytokine signalling regulation",
    "GBP1": "Interferon response",
    "GBP4": "Interferon response",
    "GBP5": "Interferon response",
    "UBE2L6": "Interferon-associated response",
    "REG3A": "Intestinal antimicrobial defence",
    "ADAMTS4": "Extracellular matrix remodelling",
    "PLAU": "Tissue remodelling",
    "PDPN": "Cellular interaction and tissue remodelling",
    "ICAM1": "Cell adhesion and immune-cell recruitment",
    "CASP1": "Inflammatory signalling"
}

selected["Biological_Category"] = selected["Symbol"].map(categories)

# Sort by adjusted p-value
selected = selected.sort_values("padj", ascending=True)

# Save output
output_file = output_dir / "key_gene_interpretation_table.csv"
selected.to_csv(output_file, index=False)

print("\nKey gene interpretation table created!")
print("Genes found:", len(selected))
print("Output:", output_file)
print("\nSelected genes:")
print(selected.to_string(index=False))
