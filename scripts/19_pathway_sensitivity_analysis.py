
import os
import pandas as pd
import gseapy as gp

OUTPUT_DIR = "results/pathway_analysis/sensitivity"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Input files
DE_FILE = "results/differential_expression/DESeq2_without_GSM5021305.csv"
ANNOTATION_FILE = "data/annotation/Human.GRCh38.p13.annot.tsv.gz"

# Load DESeq2 results
de = pd.read_csv(DE_FILE)

# Load NCBI annotation
annotation = pd.read_csv(
    ANNOTATION_FILE,
    sep="\t",
    compression="gzip",
    low_memory=False
)

print("DE columns:", de.columns.tolist())
print("Annotation columns:", annotation.columns.tolist())

# Merge GeneID with unique NCBI gene symbols
de["GeneID"] = de["GeneID"].astype(str)
annotation["GeneID"] = annotation["GeneID"].astype(str)

annotation_unique = annotation[
    ["GeneID", "Symbol", "Description"]
].drop_duplicates(subset="GeneID")

de = de.merge(
    annotation_unique,
    on="GeneID",
    how="left",
    validate="one_to_one"
)

# Remove genes without valid symbols
de = de.dropna(subset=["Symbol", "padj", "log2FoldChange"])
de["Symbol"] = de["Symbol"].astype(str).str.strip()

de = de[
    (de["Symbol"] != "") &
    (de["Symbol"] != "-")
]

# Significant genes
sig = de[de["padj"] < 0.05].copy()

up = sig.loc[
    sig["log2FoldChange"] > 0, "Symbol"
].drop_duplicates().tolist()

down = sig.loc[
    sig["log2FoldChange"] < 0, "Symbol"
].drop_duplicates().tolist()

background = de["Symbol"].drop_duplicates().tolist()

print("\nSensitivity analysis")
print("Background genes:", len(background))
print("Significant genes:", len(sig))
print("Upregulated genes:", len(up))
print("Downregulated genes:", len(down))

gene_sets = {
    "GO_Biological_Process": "GO_Biological_Process_2023",
    "GO_Molecular_Function": "GO_Molecular_Function_2023",
    "GO_Cellular_Component": "GO_Cellular_Component_2023",
    "KEGG": "KEGG_2021_Human"
}

groups = {
    "Upregulated": up,
    "Downregulated": down
}

for group, genes in groups.items():

    if not genes:
        print(f"No genes found for {group}")
        continue

    for category, library in gene_sets.items():

        print(f"\nRunning {category}: {group}")

        try:
            result = gp.enrichr(
                gene_list=genes,
                gene_sets=library,
                organism="human",
                background=background,
                outdir=None,
                no_plot=True
            )

            if result.results.empty:
                print("No enrichment terms found.")
                continue

            output_file = os.path.join(
                OUTPUT_DIR,
                f"{group}_{category}_sensitivity.csv"
            )

            result.results.to_csv(output_file, index=False)

            print(
                result.results[
                    ["Term", "Adjusted P-value"]
                ].head(10).to_string(index=False)
            )

        except Exception as e:
            print("Enrichment error:", e)

print("\nPathway sensitivity analysis completed.")
