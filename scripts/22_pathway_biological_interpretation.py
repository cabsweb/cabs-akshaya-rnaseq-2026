
import pandas as pd
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

PATHWAY_DIR = BASE_DIR / "results" / "pathway_analysis"
OUTPUT_DIR = BASE_DIR / "results" / "biological_interpretation"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Files to analyse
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

# General biological interpretations
pathway_meanings = {
    "cytokine-mediated signalling": "Cellular communication through cytokines that coordinate immune and inflammatory responses.",
    "cytokine production": "Processes controlling the production and release of immune signalling molecules.",
    "inflammatory response": "Coordinated immune processes involved in responding to tissue injury or inflammatory stimuli.",
    "response to lipopolysaccharide": "Cellular response to bacterial lipopolysaccharide, an immune-stimulating component of Gram-negative bacteria.",
    "response to bacterial-origin molecule": "Immune responses triggered by molecules derived from bacteria.",
    "extracellular matrix organization": "Formation, modification and breakdown of the extracellular structural network of tissues.",
    "cellular response to cytokine stimulus": "Changes in cellular activity following cytokine signalling.",
    "cytokine activity": "Ability of cytokines to act as signalling molecules between cells.",
    "chemokine activity": "Ability of chemokines to guide the movement of immune cells.",
    "chemokine receptor binding": "Interaction between chemokines and their receptors to regulate immune-cell migration.",
    "collagen-containing extracellular matrix": "Extracellular tissue structures containing collagen that provide structural support.",
    "cytokine-cytokine receptor interaction": "Interactions between cytokines and their corresponding receptors.",
    "inflammatory bowel disease": "Immune and inflammatory processes associated with inflammatory bowel diseases, including Crohn's disease.",
    "rheumatoid arthritis": "An immune-related pathway containing inflammatory cytokine and immune-response genes; its enrichment does not indicate rheumatoid arthritis in this dataset.",
    "complement and coagulation cascades": "Immune defence and blood-clotting-related processes that can interact during inflammation.",
    "interferon": "Immune signalling pathways involved in antiviral defence and regulation of innate and adaptive immunity.",
    "leukocyte migration": "Movement of immune cells toward sites of inflammation or infection."
}

def interpret_pathway(term):
    term_lower = str(term).lower()

    for keyword, meaning in pathway_meanings.items():
        if keyword in term_lower:
            return meaning

    return "Biological function requires additional literature review."

# Read and combine enrichment results
all_results = []

for category, filename in files.items():

    file_path = PATHWAY_DIR / filename

    if not file_path.exists():
        print("Missing file:", filename)
        continue

    data = pd.read_csv(file_path)

    if data.empty:
        print("No enrichment terms in:", filename)
        continue

    data["Analysis_Category"] = category

    # Identify adjusted p-value column
    padj_col = next(
        (c for c in ["Adjusted P-value", "Adjusted P-value", "padj"]
         if c in data.columns),
        None
    )

    if padj_col is not None:
        data["Adjusted_P_value"] = pd.to_numeric(
            data[padj_col], errors="coerce"
        )
    else:
        data["Adjusted_P_value"] = float("nan")

    all_results.append(data)

if not all_results:
    raise ValueError("No pathway enrichment results were loaded.")

combined = pd.concat(all_results, ignore_index=True)

# Add biological interpretation
combined["Biological_Meaning"] = combined["Term"].apply(
    interpret_pathway
)

# Add Crohn's disease context
combined["Crohns_Relevance"] = combined["Term"].apply(
    lambda term:
    "Relevant to inflammatory and immune mechanisms that may contribute to Crohn's disease."
    if any(word in str(term).lower() for word in [
        "cytokine", "inflamm", "immune", "chemokine",
        "interferon", "bowel", "bacterial"
    ])
    else "Potentially relevant to intestinal tissue biology; disease-specific relevance requires further evaluation."
)

# Classify statistical significance
combined["Significance"] = combined["Adjusted_P_value"].apply(
    lambda p: "Significant" if pd.notna(p) and p < 0.05
    else "Not significant"
)

# Sort by adjusted p-value
combined = combined.sort_values(
    "Adjusted_P_value", na_position="last"
)

# Save complete table
output_file = OUTPUT_DIR / "detailed_pathway_biological_interpretation.csv"
combined.to_csv(output_file, index=False)

print("\nPathway interpretation completed!")
print("Total pathway records:", len(combined))
print("Significant pathways:",
      (combined["Significance"] == "Significant").sum())
print("Output file:", output_file)

print("\nResults by category:")
print(combined.groupby(
    ["Analysis_Category", "Significance"]
).size().to_string())

print("\nTop 15 pathways:")
print(combined[
    ["Analysis_Category", "Term",
     "Adjusted_P_value", "Significance",
     "Biological_Meaning"]
].head(15).to_string(index=False))
