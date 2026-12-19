
import pandas as pd
from pathlib import Path

# Project paths
input_file = Path(
    "results/biological_interpretation/"
    "detailed_pathway_biological_interpretation.csv"
)

output_dir = Path("results/biological_interpretation")
output_dir.mkdir(parents=True, exist_ok=True)

# Load pathway interpretation results
df = pd.read_csv(input_file)

# Therapeutic pathway and candidate gene mapping
target_mapping = {
    "TNF signalling": ["TNF"],
    "IL-23 signalling": ["IL23A", "IL12B"],
    "JAK-STAT signalling": [
        "JAK1", "JAK2", "TYK2", "STAT1", "STAT3"
    ],
    "TL1A signalling": ["TNFSF15", "TNFRSF25"],
    "Wnt signalling": ["WNT5A"]
}

# Keep statistically significant pathway records
significant = df[
    (df["Significance"].astype(str).str.lower() == "significant")
].copy()

results = []

for _, row in significant.iterrows():

    genes_value = row.get("Genes", "")

    if pd.isna(genes_value):
        continue

    genes = {
        gene.strip().upper()
        for gene in str(genes_value).split(";")
        if gene.strip()
    }

    for pathway, target_genes in target_mapping.items():

        matched = sorted(set(target_genes) & genes)

        if matched:
            results.append({
                "Enrichment_Term": row["Term"],
                "Analysis_Category": row["Analysis_Category"],
                "Adjusted_P_value": row["Adjusted_P_value"],
                "Therapeutic_Pathway": pathway,
                "Matched_Genes": ";".join(matched),
                "Interpretation": (
                    "Candidate biological connection; "
                    "requires further validation."
                )
            })

# Save results
result_df = pd.DataFrame(results)

output_file = (
    output_dir / "therapeutic_target_pathway_mapping.csv"
)

result_df.to_csv(output_file, index=False)

print("Therapeutic target mapping completed.")
print("Significant pathway records examined:", len(significant))
print("Target-pathway matches:", len(result_df))
print("Output saved to:", output_file)

if not result_df.empty:
    print("\nMatched therapeutic pathways:")
    print(
        result_df.groupby("Therapeutic_Pathway")[
            "Matched_Genes"
        ].agg(lambda x: "; ".join(sorted(set(x))).replace("; ", ";"))
    )
else:
    print("No matches found for the selected candidate genes.")
