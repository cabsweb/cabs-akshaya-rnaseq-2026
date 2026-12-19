
import pandas as pd
import gseapy as gp

from pathlib import Path

# ----------------------------------
# 1. Paths
# ----------------------------------

deg_file = (
    "results/differential_expression/"
    "final_DESeq2_all_genes_annotated.csv"
)

output_dir = Path("results/pathway_analysis")
output_dir.mkdir(parents=True, exist_ok=True)

# ----------------------------------
# 2. Load differential expression
# ----------------------------------

deg = pd.read_csv(deg_file)

deg["padj"] = pd.to_numeric(deg["padj"], errors="coerce")
deg["log2FoldChange"] = pd.to_numeric(
    deg["log2FoldChange"], errors="coerce"
)

deg = deg.dropna(subset=["Symbol", "padj", "log2FoldChange"])

deg["Symbol"] = deg["Symbol"].astype(str)

# Remove empty symbols and duplicate symbols
deg = deg[
    (deg["Symbol"] != "")
    & (deg["Symbol"] != "nan")
]

deg = deg.drop_duplicates(subset="Symbol")

# ----------------------------------
# 3. Significant genes
# ----------------------------------

significant = deg[deg["padj"] < 0.05]

upregulated = significant[
    significant["log2FoldChange"] > 0
]["Symbol"].tolist()

downregulated = significant[
    significant["log2FoldChange"] < 0
]["Symbol"].tolist()

background = deg["Symbol"].tolist()

print("Background genes:", len(background))
print("Significant genes:", len(significant))
print("Upregulated genes:", len(upregulated))
print("Downregulated genes:", len(downregulated))

# Save gene lists
pd.DataFrame({"Gene": upregulated}).to_csv(
    output_dir / "upregulated_genes.txt",
    index=False
)

pd.DataFrame({"Gene": downregulated}).to_csv(
    output_dir / "downregulated_genes.txt",
    index=False
)

# ----------------------------------
# 4. Enrichment function
# ----------------------------------

gene_sets = {
    "GO_Biological_Process": "GO_Biological_Process_2023",
    "GO_Molecular_Function": "GO_Molecular_Function_2023",
    "GO_Cellular_Component": "GO_Cellular_Component_2023",
    "KEGG": "KEGG_2021_Human"
}

for direction, genes in [
    ("Upregulated", upregulated),
    ("Downregulated", downregulated)
]:

    for category, library in gene_sets.items():

        print(f"\nRunning {category}: {direction}")

        if len(genes) < 5:
            print("Not enough genes. Skipping.")
            continue

        try:
            result = gp.enrichr(
                gene_list=genes,
                gene_sets=library,
                background=background,
                organism="human",
                outdir=None,
                no_plot=True
            )

            enrichment = result.results

            if enrichment is not None and not enrichment.empty:

                enrichment.to_csv(
                    output_dir /
                    f"{direction}_{category}_enrichment.csv",
                    index=False
                )

                print(
                    enrichment[
                        ["Term", "Adjusted P-value"]
                    ].head(10).to_string(index=False)
                )

            else:
                print("No enriched terms found.")

        except Exception as error:
            print("Enrichment error:", error)

print("\nPathway enrichment completed.")
