
import pandas as pd
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

pathway_dir = BASE_DIR / "results/pathway_analysis"
interpretation_dir = BASE_DIR / "results/biological_interpretation"

gene_file = interpretation_dir / "key_gene_interpretation_table.csv"

# Selected genes
gene_df = pd.read_csv(gene_file)
key_genes = set(gene_df["Symbol"].dropna().str.upper())

# Enrichment files
files = {
    "Upregulated_GO_BP": "Upregulated_GO_Biological_Process_enrichment.csv",
    "Upregulated_GO_MF": "Upregulated_GO_Molecular_Function_enrichment.csv",
    "Upregulated_GO_CC": "Upregulated_GO_Cellular_Component_enrichment.csv",
    "Upregulated_KEGG": "Upregulated_KEGG_enrichment.csv",
    "Downregulated_GO_BP": "Downregulated_GO_Biological_Process_enrichment.csv",
    "Downregulated_GO_MF": "Downregulated_GO_Molecular_Function_enrichment.csv",
    "Downregulated_GO_CC": "Downregulated_GO_Cellular_Component_enrichment.csv",
    "Downregulated_KEGG": "Downregulated_KEGG_enrichment.csv"
}

all_results = []

for category, filename in files.items():

    file_path = pathway_dir / filename
    
    df = pd.read_csv(file_path)

    # Retain statistically significant pathways
    df = df[df["Adjusted P-value"] < 0.05].copy()

    if df.empty:
        continue

    # Separate pathway gene lists into individual genes
    df["Genes"] = df["Genes"].fillna("")
    df["Gene_List"] = df["Genes"].str.split(";")
    df = df.explode("Gene_List")

    df["Gene_List"] = df["Gene_List"].str.strip().str.upper()

    # Keep only selected genes
    df = df[df["Gene_List"].isin(key_genes)].copy()

    if df.empty:
        continue

    df["Analysis_Category"] = category
    df["Symbol"] = df["Gene_List"]

    all_results.append(
        df[[
            "Symbol",
            "Term",
            "Analysis_Category",
            "P-value",
            "Adjusted P-value"
        ]]
    )
gene_df = gene_df.drop_duplicates(subset="Symbol")
# Combine results
if all_results:

    relationships = pd.concat(all_results, ignore_index=True)

    # Add fold change and biological category
    relationships = relationships.merge(
        gene_df[[
            "Symbol",
            "log2FoldChange",
            "padj",
            "Biological_Category"
        ]],
        on="Symbol",
        how="left"
    )

    relationships = relationships.sort_values(
        "Adjusted P-value"
    )

else:
    relationships = pd.DataFrame(columns=[
        "Symbol", "Term", "Analysis_Category",
        "P-value", "Adjusted P-value",
        "log2FoldChange", "padj", "Biological_Category"
    ])

# Save detailed relationship table
output_file = interpretation_dir / "gene_pathway_relationships.csv"
relationships.to_csv(output_file, index=False)

# Create a summary by gene
summary = (
    relationships.groupby("Symbol")
    .agg(
        Number_of_Significant_Pathways=("Term", "nunique"),
        Biological_Category=("Biological_Category", "first"),
        log2FoldChange=("log2FoldChange", "first")
    )
    .reset_index()
)

summary_file = interpretation_dir / "gene_pathway_summary.csv"
summary.to_csv(summary_file, index=False)

print("\nGene-pathway mapping completed!")
print("Selected genes:", len(key_genes))
print("Gene-pathway relationships:", len(relationships))
print("Genes mapped:", relationships["Symbol"].nunique())

print("\nOutput files:")
print(output_file)
print(summary_file)

print("\nGene-pathway mapping completed!")
print("Selected genes:", len(key_genes))
print("Gene-pathway relationships:", len(relationships))
print("Genes mapped:", relationships["Symbol"].nunique())

print("\nGene mapping summary:")
print(summary.to_string(index=False))

print("\nOutput files:")
print(output_file)
print(summary_file)