
import pandas as pd
import re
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
# WNT5A is intentionally excluded here to avoid generic GO-term matches.
target_mapping = {
    "TNF signalling": ["TNF"],
    "IL-23 signalling": ["IL23A", "IL12B"],
    "JAK-STAT signalling": [
        "JAK1", "JAK2", "TYK2", "STAT1", "STAT3"
    ],
    "TL1A signalling": ["TNFSF15", "TNFRSF25"]
}

# Keep statistically significant enrichment records
significant = df[
    df["Significance"].astype(str).str.lower() == "significant"
].copy()

results = []

# Examine significant enrichment records
for _, row in significant.iterrows():

    genes_value = row.get("Genes", "")

    if pd.isna(genes_value):
        continue

    genes = {
        gene.strip().upper()
        for gene in str(genes_value).replace(",", ";").split(";")
        if gene.strip()
    }

    term = str(row.get("Term", ""))

    # General candidate gene-overlap mapping
    for pathway, target_genes in target_mapping.items():

        matched = sorted(set(target_genes) & genes)

        if matched:
            results.append({
                "Enrichment_Term": term,
                "Analysis_Category": row["Analysis_Category"],
                "Adjusted_P_value": row["Adjusted_P_value"],
                "Candidate_Signalling_Pathway": pathway,
                "Matched_Genes": ";".join(matched),
                "Mapping_Basis": (
                    "Candidate gene overlap with enriched gene set"
                ),
                "Evidence_Status": (
                    "Exploratory association; requires validation"
                ),
                "Interpretation": (
                    "The candidate gene occurs in the gene list "
                    "for this enriched term. This does not establish "
                    "activation or enrichment of the candidate "
                    "signalling pathway."
                )
            })

    # WNT5A: retain only explicitly Wnt-related enrichment terms.
    # Generic GO terms are not treated as evidence of Wnt enrichment.
    wnt_pattern = r"\b(wnt|wingless)\b"

    if "WNT5A" in genes and re.search(
        wnt_pattern, term, flags=re.IGNORECASE
    ):
        results.append({
            "Enrichment_Term": term,
            "Analysis_Category": row["Analysis_Category"],
            "Adjusted_P_value": row["Adjusted_P_value"],
            "Candidate_Signalling_Pathway": "Wnt signalling",
            "Matched_Genes": "WNT5A",
            "Mapping_Basis": (
                "Wnt-specific enrichment term and gene overlap"
            ),
            "Evidence_Status": (
                "Exploratory association; requires validation"
            ),
            "Interpretation": (
                "WNT5A overlaps an explicitly Wnt-related enriched "
                "gene set. This does not establish pathway activation."
            )
        })

# Convert results to DataFrame
result_df = pd.DataFrame(results)

# Save results
output_file = (
    output_dir / "therapeutic_target_pathway_mapping.csv"
)

result_df.to_csv(output_file, index=False)

# Print summary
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
    wnt_results = result_df[
        result_df["Candidate_Signalling_Pathway"] == "Wnt signalling"
    ]

    if wnt_results.empty:
        print("No explicitly Wnt-related significant enrichment found.")
    else:
        print(
            wnt_results[
                ["Enrichment_Term", "Candidate_Signalling_Pathway"]
            ].to_string(index=False)
        )

print("\nOutput saved to:", output_file)
