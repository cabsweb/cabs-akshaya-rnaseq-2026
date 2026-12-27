
import pandas as pd
from pathlib import Path

# Project directory
BASE_DIR = Path(__file__).resolve().parent.parent

# Input file
input_file = (
    BASE_DIR / "results" / "biological_interpretation"
    / "key_gene_interpretation_table.csv"
)

# Output directory
output_dir = BASE_DIR / "results" / "biological_interpretation"
output_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(input_file)

# Evidence-aware biological interpretation
interpretations = {
    "CXCL10": {
        "Gene_Function": "Encodes a chemokine involved in immune-cell recruitment.",
        "Crohns_Relevance": "May contribute to recruitment of activated immune cells to inflamed intestinal tissue.",
        "Biological_Significance": "Supports the chemokine and inflammatory response observed in the expression analysis.",
        "Associated_Pathway": "Chemokine signalling; cytokine-cytokine receptor interaction",
        "Therapeutic_Relevance": "Potential inflammatory biomarker or research target; not an established standard Crohn's treatment target."
    },
    "CCL4": {
        "Gene_Function": "Encodes a chemokine that participates in leukocyte migration.",
        "Crohns_Relevance": "May contribute to immune-cell recruitment in inflamed intestinal tissue.",
        "Biological_Significance": "Consistent with increased chemokine-mediated immune activity.",
        "Associated_Pathway": "Chemokine signalling; cytokine-cytokine receptor interaction",
        "Therapeutic_Relevance": "Exploratory inflammatory pathway candidate."
    },
    "SAA2": {
        "Gene_Function": "Encodes serum amyloid A2, an acute-phase response protein.",
        "Crohns_Relevance": "Its increased expression may reflect inflammatory activity.",
        "Biological_Significance": "Supports activation of acute-phase inflammatory responses.",
        "Associated_Pathway": "Acute-phase response; inflammatory signalling",
        "Therapeutic_Relevance": "Potential inflammation-associated biomarker; not an established direct therapeutic target."
    },
    "IL1A": {
        "Gene_Function": "Encodes interleukin-1 alpha, a pro-inflammatory cytokine.",
        "Crohns_Relevance": "May contribute to inflammatory signalling in intestinal tissue.",
        "Biological_Significance": "Supports increased cytokine-associated inflammatory activity.",
        "Associated_Pathway": "IL-1 signalling; cytokine signalling",
        "Therapeutic_Relevance": "IL-1 signalling is an area of inflammatory disease research; this result alone does not establish therapeutic benefit in Crohn's disease."
    },
    "SOCS3": {
        "Gene_Function": "Encodes a suppressor of cytokine signalling protein.",
        "Crohns_Relevance": "May reflect cellular feedback regulation in response to increased cytokine signalling.",
        "Biological_Significance": "Suggests activation of both cytokine responses and regulatory feedback mechanisms.",
        "Associated_Pathway": "JAK-STAT signalling; cytokine signalling",
        "Therapeutic_Relevance": "Relevant to research on cytokine regulation and JAK-STAT pathways; not itself an established Crohn's drug target."
    },
    "GBP1": {
        "Gene_Function": "Encodes an interferon-inducible GTPase involved in cell-autonomous immune defence.",
        "Crohns_Relevance": "May indicate increased interferon-associated immune activity.",
        "Biological_Significance": "Supports activation of interferon-responsive genes.",
        "Associated_Pathway": "Interferon signalling; innate immune response",
        "Therapeutic_Relevance": "Potential marker of interferon-associated inflammation."
    },
    "GBP4": {
        "Gene_Function": "Encodes an interferon-inducible guanylate-binding protein.",
        "Crohns_Relevance": "May reflect increased interferon-associated responses in intestinal tissue.",
        "Biological_Significance": "Provides additional evidence of an interferon-responsive expression pattern.",
        "Associated_Pathway": "Interferon signalling; innate immunity",
        "Therapeutic_Relevance": "Exploratory immune-response marker."
    },
    "GBP5": {
        "Gene_Function": "Encodes an interferon-inducible protein involved in innate immune responses.",
        "Crohns_Relevance": "May be associated with inflammatory and antimicrobial defence responses.",
        "Biological_Significance": "Supports the interferon-associated signature observed in the dataset.",
        "Associated_Pathway": "Interferon signalling; innate immune response",
        "Therapeutic_Relevance": "Potential research biomarker, not an established direct drug target."
    },
    "UBE2L6": {
        "Gene_Function": "Encodes a ubiquitin-conjugating enzyme associated with ubiquitin-like protein modification.",
        "Crohns_Relevance": "May reflect interferon-associated cellular responses.",
        "Biological_Significance": "Supports activation of immune-responsive protein modification processes.",
        "Associated_Pathway": "Ubiquitin-like modification; interferon-associated signalling",
        "Therapeutic_Relevance": "Exploratory candidate for studying inflammatory signalling."
    },
    "REG3A": {
        "Gene_Function": "Encodes a secreted protein involved in intestinal antimicrobial defence.",
        "Crohns_Relevance": "Increased expression may reflect changes in intestinal epithelial defence and microbial interactions.",
        "Biological_Significance": "Supports activation of intestinal host-defence responses.",
        "Associated_Pathway": "Antimicrobial defence; intestinal innate immunity",
        "Therapeutic_Relevance": "Potential marker of intestinal epithelial defence responses."
    },
    "ADAMTS4": {
        "Gene_Function": "Encodes a metalloprotease involved in extracellular matrix remodelling.",
        "Crohns_Relevance": "May be associated with tissue remodelling in inflamed intestinal tissue.",
        "Biological_Significance": "Consistent with the extracellular matrix enrichment observed in the analysis.",
        "Associated_Pathway": "Extracellular matrix organisation; proteolysis",
        "Therapeutic_Relevance": "Exploratory candidate for studying tissue remodelling."
    },
    "PLAU": {
        "Gene_Function": "Encodes urokinase-type plasminogen activator, involved in extracellular proteolysis.",
        "Crohns_Relevance": "May participate in tissue remodelling and inflammatory processes.",
        "Biological_Significance": "Supports changes in extracellular proteolytic activity.",
        "Associated_Pathway": "Plasminogen activation; extracellular matrix remodelling",
        "Therapeutic_Relevance": "Potential research candidate related to tissue remodelling."
    },
    "PDPN": {
        "Gene_Function": "Encodes podoplanin, a membrane glycoprotein involved in cellular interactions.",
        "Crohns_Relevance": "May be associated with changes in stromal or immune-cell interactions in inflamed tissue.",
        "Biological_Significance": "May reflect changes in tissue organisation and cellular interactions.",
        "Associated_Pathway": "Cell adhesion; cellular interaction",
        "Therapeutic_Relevance": "Exploratory candidate for studying tissue and cellular interactions."
    },
    "ICAM1": {
        "Gene_Function": "Encodes an intercellular adhesion molecule involved in leukocyte adhesion.",
        "Crohns_Relevance": "May contribute to immune-cell interactions with intestinal vascular and tissue cells.",
        "Biological_Significance": "Supports increased cell-adhesion and immune-cell recruitment activity.",
        "Associated_Pathway": "Cell adhesion; leukocyte transendothelial migration",
        "Therapeutic_Relevance": "Relevant to research on inflammatory cell recruitment; expression alone does not establish treatment efficacy."
    },
    "CASP1": {
        "Gene_Function": "Encodes caspase-1, an enzyme involved in inflammasome signalling.",
        "Crohns_Relevance": "May indicate increased inflammasome-associated inflammatory activity.",
        "Biological_Significance": "Connects the expression signature with innate immune and inflammatory signalling.",
        "Associated_Pathway": "Inflammasome signalling; IL-1 family cytokine maturation",
        "Therapeutic_Relevance": "Inflammasome signalling is an active research area; this result does not establish CASP1 as a validated Crohn's treatment target."
    }
}

# Convert dictionary into a DataFrame
interpretation_df = pd.DataFrame.from_dict(
    interpretations, orient="index"
).reset_index()

interpretation_df = interpretation_df.rename(
    columns={"index": "Symbol"}
)

# Merge with differential expression results
final_df = df.merge(
    interpretation_df,
    on="Symbol",
    how="left",
    validate="one_to_one"
)

# Save output
output_file = output_dir / "detailed_gene_biological_interpretation.csv"
final_df.to_csv(output_file, index=False)

print("Detailed gene interpretation completed!")
print("Number of genes:", len(final_df))
print("Missing interpretations:",
      final_df["Gene_Function"].isna().sum())
print("Output file:", output_file)

print("\nPreview:")
print(final_df[
    ["Symbol", "log2FoldChange", "padj",
     "Gene_Function", "Crohns_Relevance",
     "Therapeutic_Relevance"]
].to_string(index=False))
