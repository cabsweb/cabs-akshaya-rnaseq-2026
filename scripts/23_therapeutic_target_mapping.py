
import pandas as pd
from pathlib import Path

# Project paths
ROOT = Path(__file__).resolve().parent.parent

input_file = (
    ROOT / "results/biological_interpretation/"
    "detailed_pathway_biological_interpretation.csv"
)

output_dir = ROOT / "results/biological_interpretation"
output_dir.mkdir(parents=True, exist_ok=True)

# Load pathway interpretation results
df = pd.read_csv(input_file)

# Candidate gene-to-signalling pathway associations
target_mapping = {
    "TNF signalling": ["TNF"],
    "IL-23 signalling": ["IL23A", "IL12B"],
    "JAK-STAT signalling": [
        "JAK1", "JAK2", "TYK2", "STAT1", "STAT3"
    ],
    "TL1A signalling": ["TNFSF15", "TNFRSF25"],
    "Wnt signalling": ["WNT5A"]
}

# Keep statistically significant enrichment records
significant = df[
    df["Significance"].astype(str).str.lower() == "significant"
].copy()

results = []

for _, row in significant.iterrows():

    genes_value = row.get("Genes", "")

    if pd.isna(genes_value):
        continue

    genes = {
        gene.strip().upper()
        for gene in str(genes_value).replace(",", ";").split(";")
        if gene.strip()
    }

    for pathway, target_genes in target_mapping.items():

        matched = sorted(set(target_genes) & genes)

        if matched:
            results.append({
                "Enrichment_Term": row["Term"],
                "Analysis_Category": row["Analysis_Category"],
                "Adjusted_P_value": row["Adjusted_P_value"],
                "Candidate_Signalling_Pathway": pathway,
                "Matched_Genes": ";".join(matched),
                "Mapping_Basis": "Candidate gene overlap with enriched gene set",
                "Evidence_Status": "Exploratory association; requires validation",
                "Interpretation": (
                    "The candidate gene occurs in the gene list "
                    "for this enriched term. This does not establish "
                    "activation or enrichment of the candidate "
                    "signalling pathway."
                )
            })

# Save results
result_df = pd.DataFrame(results)

output_file = (
    output_dir / "therapeutic_target_pathway_mapping.csv"
)

result_df.to_csv(output_file, index=False)

print("Candidate target mapping completed.")
print("Significant enrichment records examined:", len(significant))
print("Candidate gene-overlap records:", len(result_df))

if not result_df.empty:
    print("\nCandidate signalling pathway summary:")
    print(
        result_df.groupby("Candidate_Signalling_Pathway")[
            "Matched_Genes"
        ].count()
    )

    print("\nWNT5A associations:")
    print(
        result_df[
            result_df["Matched_Genes"].str.contains(
                "WNT5A", na=False
            )
        ][["Enrichment_Term", "Candidate_Signalling_Pathway"]]
    )

print("\nOutput saved to:", output_file)
