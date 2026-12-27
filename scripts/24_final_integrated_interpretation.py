
from pathlib import Path
import pandas as pd

# ==========================================
# SCRIPT 24: FINAL INTEGRATED INTERPRETATION
# ==========================================

ROOT = Path(__file__).resolve().parent.parent

gene_file = ROOT / "results/biological_interpretation/detailed_gene_biological_interpretation.csv"
pathway_file = ROOT / "results/biological_interpretation/detailed_pathway_biological_interpretation.csv"
target_file = ROOT / "results/biological_interpretation/therapeutic_target_pathway_mapping.csv"

output_dir = ROOT / "results/biological_interpretation"
output_dir.mkdir(parents=True, exist_ok=True)

# Check input files
for file in [gene_file, pathway_file, target_file]:
    if not file.exists():
        raise FileNotFoundError(f"Input file not found: {file}")

# Load results
genes = pd.read_csv(gene_file)
pathways = pd.read_csv(pathway_file)
targets = pd.read_csv(target_file)

print("Input files loaded successfully.")
print("Genes:", genes.shape)
print("Pathways:", pathways.shape)
print("Target mappings:", targets.shape)

# ==========================================
# 1. KEY GENE SUMMARY
# ==========================================

gene_columns = [
    "Symbol",
    "log2FoldChange",
    "padj",
    "Biological_Category",
    "Gene_Function",
    "Crohns_Relevance",
    "Therapeutic_Relevance"
]

gene_summary = genes[
    [col for col in gene_columns if col in genes.columns]
].copy()

if "padj" in gene_summary.columns:
    gene_summary = gene_summary.sort_values("padj")

gene_summary.to_csv(
    output_dir / "integrated_key_genes.csv",
    index=False
)

# ==========================================
# 2. SIGNIFICANT PATHWAY SUMMARY
# ==========================================

pathways["Adjusted_P_value"] = pd.to_numeric(
    pathways["Adjusted_P_value"], errors="coerce"
)

significant_pathways = pathways[
    pathways["Adjusted_P_value"] < 0.05
].copy()

significant_pathways = significant_pathways.sort_values(
    "Adjusted_P_value"
)

pathway_columns = [
    "Term",
    "Analysis_Category",
    "Adjusted_P_value",
    "Biological_Meaning",
    "Crohns_Relevance",
    "Genes"
]

significant_pathways = significant_pathways[
    [col for col in pathway_columns if col in significant_pathways.columns]
]

significant_pathways.to_csv(
    output_dir / "integrated_significant_pathways.csv",
    index=False
)

# ==========================================
# 3. THERAPEUTIC TARGET SUMMARY
# ==========================================

target_summary = targets.copy()

if "Adjusted_P_value" in target_summary.columns:
    target_summary["Adjusted_P_value"] = pd.to_numeric(
        target_summary["Adjusted_P_value"], errors="coerce"
    )
    target_summary = target_summary.sort_values("Adjusted_P_value")

target_summary = target_summary.drop_duplicates(
    subset=[
        "Candidate_Signalling_Pathway",
        "Matched_Genes",
        "Enrichment_Term"
    ]
)

target_summary.to_csv(
    output_dir / "integrated_therapeutic_targets.csv",
    index=False
)

# ==========================================
# 4. GENERATE FINAL REPORT
# ==========================================

report = []

report.append("# Integrated Biological Interpretation")
report.append("")
report.append("## Project overview")
report.append(
    "This project investigates gene expression differences "
    "between Crohn's disease and healthy control colon tissue "
    "using the NCBI GEO dataset GSE164871."
)
report.append("")
report.append("## 1. Key gene findings")
report.append(f"- Key genes interpreted: {len(gene_summary)}")
report.append("")

for _, row in gene_summary.head(15).iterrows():
    symbol = row.get("Symbol", "Unknown")
    fold_change = row.get("log2FoldChange", "NA")
    padj = row.get("padj", "NA")
    function = row.get("Gene_Function", "Not available")
    relevance = row.get("Crohns_Relevance", "Not available")

    report.append(f"### {symbol}")
    report.append(f"- Log2 fold change: {fold_change}")
    report.append(f"- Adjusted p-value: {padj}")
    report.append(f"- Function: {function}")
    report.append(f"- Crohn's relevance: {relevance}")
    report.append("")

report.append("## 2. Pathway enrichment findings")
report.append(
    f"- Significant pathway records (adjusted p-value < 0.05): "
    f"{len(significant_pathways)}"
)
report.append(
    "- These are pathway records, not necessarily unique biological pathways."
)
report.append("")

for _, row in significant_pathways.head(15).iterrows():
    report.append(f"### {row.get('Term', 'Unknown')}")
    report.append(f"- Category: {row.get('Analysis_Category', 'NA')}")
    report.append(
        f"- Adjusted p-value: {row.get('Adjusted_P_value', 'NA')}"
    )
    report.append(
        f"- Biological meaning: {row.get('Biological_Meaning', 'NA')}"
    )
    report.append(
        f"- Crohn's relevance: {row.get('Crohns_Relevance', 'NA')}"
    )
    report.append("")

report.append("## 3. Candidate signalling pathway associations")
report.append(
    f"- Candidate mapping records: {len(target_summary)}"
)
report.append(
    "- These mappings represent gene-pathway associations "
    "and do not establish therapeutic efficacy or drug-target validation."
)
report.append("")

for _, row in target_summary.iterrows():
    report.append(
        f"- **{row.get('Candidate_Signalling_Pathway', 'Unknown')}**: "
        f"{row.get('Matched_Genes', 'NA')} — "
        f"{row.get('Interpretation', 'Requires further validation.')}"
    )

report.append("")
report.append("## 4. Sensitivity analysis")
report.append(
    "The analysis excluding sample GSM5021305 retained substantial "
    "overlap with the primary differential expression results. "
    "The major upregulated inflammatory and immune pathway findings "
    "were also consistent across the primary and sensitivity analyses."
)
report.append("")
report.append("## 5. Limitations")
report.append(
    "- The dataset contains only eight samples: four controls and four "
    "Crohn's disease samples."
)
report.append(
    "- RNA-seq measures transcript abundance, not protein abundance "
    "or protein activity."
)
report.append(
    "- Pathway enrichment indicates statistical overrepresentation, "
    "not direct experimental confirmation of pathway activity."
)
report.append(
    "- Therapeutic target matches are candidate biological associations, "
    "not evidence of treatment effectiveness."
)
report.append(
    "- Further independent datasets and experimental validation are needed."
)
report.append("")
report.append("## 6. Overall conclusion")
report.append(
    "The analysis identifies prominent inflammatory and immune-related "
    "gene expression patterns in Crohn's disease samples. Enrichment "
    "results highlight cytokine signalling, inflammatory responses and "
    "extracellular matrix-related processes. Candidate associations "
    "with TNF, IL-23 and JAK-STAT signalling provide directions for "
    "further investigation. No explicitly Wnt-related significant "
    "enrichment association was identified in the candidate mapping; "
    "this does not rule out a role for Wnt signalling."
)

report_file = output_dir / "final_integrated_interpretation.md"

report_file.write_text(
    "\n".join(report),
    encoding="utf-8"
)

# ==========================================
# 5. FINAL STATUS
# ==========================================

print("\nINTEGRATED INTERPRETATION COMPLETED")
print("----------------------------------")
print("Key genes:", len(gene_summary))
print("Significant pathway records:", len(significant_pathways))
print("Target mapping records:", len(target_summary))

print("\nFiles created:")
print("1. integrated_key_genes.csv")
print("2. integrated_significant_pathways.csv")
print("3. integrated_therapeutic_targets.csv")
print("4. final_integrated_interpretation.md")
