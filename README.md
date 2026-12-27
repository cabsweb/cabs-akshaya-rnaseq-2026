# AI-Assisted Crohn’s Disease RNA-seq Dashboard

**Research Area:** Bioinformatics, Gene Expression Analysis, Data Science and Biological Data Visualization

**Primary Dataset:** NCBI GEO – GSE164871  
**Independent Validation Dataset:** NCBI GEO – GSE221161  
**Organism:** *Homo sapiens*  
**Primary Comparison:** Crohn's Disease vs. Healthy Controls  
**Analysis Environment:** Python, PyDESeq2, GSEApy, Streamlit and Plotly

**Live Demo (P**  
https://cabs-datascience-internship-4yqigiy76cm4p2txp8bv8z.streamlit.app/

**Live Demo (CABS Repository):**  
https://cabs-akshaya-rnaseq-2026-4yqigiy76cm4p2txp8bv8z.streamlit.app/

---

## 1. Project Overview

This project investigates gene expression differences associated with Crohn's disease using publicly available RNA-seq datasets from the NCBI Gene Expression Omnibus (GEO).

The project began as a gene expression analysis and visualization task and developed into an interactive bioinformatics research dashboard following discussions and recommendations from my CABS internship mentor.

The work includes quality control, normalization comparisons, Principal Component Analysis (PCA), differential gene expression, pathway enrichment, biological interpretation, exploratory therapeutic target mapping and independent dataset validation.

The final application presents precomputed analytical results through an interactive Streamlit dashboard, supported by a lightweight AI research assistant grounded in curated project data.

## 2. Research Question

**Which genes and biological pathways are significantly altered in Crohn's disease colon tissue compared with healthy controls, and are selected gene-expression findings reproducible in an independent public dataset?**

## 3. Primary Dataset Selection

Following my mentor's recommendation to use a publicly available RNA-seq dataset with clearly defined comparison groups, I selected:

**GSE164871 – Crohn's Disease**

Source: [NCBI GEO – GSE164871](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164871)

| Group | Samples |
|---|---:|
| Healthy Controls | 4 |
| Crohn's Disease | 4 |
| Total | 8 |

- Species: *Homo sapiens*
- Tissue: Human colon tissue
- Data type: Bulk RNA-seq
- Reference genome: GRCh38
- Input: Raw integer gene counts

The dataset was selected because it provides disease-relevant colon tissue and a raw count matrix suitable for PyDESeq2 analysis.

Only publicly available data were used.

## 4. Mentor Guidance and Project Decisions

### Initial project direction

My mentor recommended gene-expression analysis and visualization (Idea #2), considering the internship timeframe and the opportunity to learn statistical analysis and biological data visualization.

The suggested workflow included public dataset selection, data cleaning, normalization, PCA, differential expression, pathway enrichment and scientific visualization.

### Dataset and biological direction

My mentor recommended GSE164871 and suggested performing an initial PCA and PyDESeq2 analysis before proceeding with more detailed analysis.

Further discussions led to:
- CPM vs. DESeq2 normalization comparisons.
- Low-count filtering and variance stabilization.
- Mitochondrial and rRNA quality-control sensitivity.
- Disease-associated gene and pathway exploration.
- Exploratory therapeutic pathway connections.

### Project expansion to Track #3

Following the CABS Track #3 discussion, the project was expanded into an interactive dashboard using Streamlit and Plotly.

My mentor recommended keeping the application lightweight, using precomputed results and avoiding supervised machine-learning classifiers because the primary dataset contains only eight samples.

### AI integration guidance

The dashboard includes a Google Gemini-based research assistant with a Bring Your Own Key (BYOK) input approach. The dashboard's main analytical features remain accessible without an API key. API keys are not committed to GitHub.

## 5. Analysis Workflow

The primary analysis followed this workflow:

1. **Dataset acquisition:** Downloaded the public GEO raw count matrix, sample metadata and gene annotation.
2. **Quality control:** Examined library sizes, detected genes, sample correlations, low-count genes and mitochondrial/rRNA contributions.
3. **Normalization and PCA:** Compared CPM, DESeq2 normalization, filtered log-normalized expression and variance-stabilized expression.
4. **Differential expression:** Used PyDESeq2 to compare Crohn's disease with healthy controls.
5. **Pathway enrichment:** Performed GO Biological Process, Cellular Component, Molecular Function and KEGG enrichment using GSEApy.
6. **Biological interpretation:** Investigated selected genes, enriched pathways and exploratory therapeutic target associations.
7. **Independent validation:** Evaluated selected genes using a second public Crohn's disease colon RNA-seq dataset.
8. **Dashboard development:** Integrated precomputed results into a Streamlit and Plotly application.

## 6. Quality Control and PCA Results

Several preprocessing and normalization strategies were investigated rather than relying on a single PCA result.

| Analysis | PC1 | PC2 |
|---|---:|---:|
| Initial PCA | 60.75% | 13.10% |
| CPM PCA | 53.97% | 16.14% |
| DESeq2 PCA | 46.60% | 15.99% |
| Filtered log-normalized PCA | 46.96% | 18.09% |
| VST PCA | 52.30% | 12.95% |

Additional QC investigations included:
- Library size and detected gene comparisons.
- Sample-to-sample Pearson correlation analysis.
- Low-count filtering.
- Mitochondrial and rRNA contribution analysis.
- PCA sensitivity analysis after excluding mitochondrial and/or rRNA genes.
- Investigation of GSM5021305 as a potential QC outlier.

A notably high mitochondrial and rRNA contribution was observed in GSM5021305. Rather than automatically excluding this sample, I retained it in the primary analysis and performed a separate sensitivity analysis.

The sample-exclusion sensitivity analysis showed substantial consistency in the differential-expression results.

## 7. Differential Gene Expression Results

Differential expression analysis was performed using PyDESeq2.

**Primary analysis:**

| Metric | Result |
|---|---:|
| Samples | 8 |
| Control samples | 4 |
| Crohn's samples | 4 |
| Genes analysed | 18,195 |
| Significant DEGs (adjusted p-value < 0.05) | 1,594 |
| Upregulated genes | 1,102 |
| Downregulated genes | 492 |

Prominent upregulated genes included:

- CXCL10
- CCL4
- SAA2
- IL1A
- SOCS3
- GBP5
- REG3A
- GBP1

A sensitivity analysis excluding GSM5021305 identified 1,397 significant genes, with 1,178 genes shared between the primary and sensitivity analyses.

The correlation of log2 fold changes between the two analyses was approximately 0.958, indicating substantial consistency.

## 8. Pathway Enrichment and Biological Interpretation

Pathway enrichment was performed separately for upregulated and downregulated genes using GO and KEGG databases.

Major enriched biological themes among upregulated genes included:

- Cytokine production and cytokine-mediated signalling.
- Inflammatory response.
- Chemokine activity and receptor interactions.
- Responses to bacterial-origin molecules.
- Extracellular matrix organization.
- Cytokine-cytokine receptor interactions.

The KEGG Cytokine-cytokine receptor interaction pathway was among the strongest enriched results.

The downregulated gene set did not produce significant pathways in the primary enrichment analysis at the selected adjusted significance threshold.

Sensitivity analysis showed that major inflammatory, cytokine and extracellular matrix findings remained broadly consistent after excluding GSM5021305.

## 9. Exploratory Therapeutic Target Mapping

To connect the biological findings with translational research, I developed an exploratory mapping between significantly enriched pathways, associated genes and selected therapeutic signalling areas.

The mapping explored:
- TNF signalling.
- IL-23 signalling.
- JAK-STAT signalling.

An important refinement was made to the Wnt mapping: WNT5A was excluded from the candidate pathway mapping because no significant Wnt-specific enrichment was identified in the primary analysis.

The remaining associations are exploratory biological connections based on gene overlap. They do not establish pathway activation, validated therapeutic targets, clinical response or drug effectiveness.

### Crohn's disease therapy overview

The dashboard also includes a separate overview of representative medicines with US FDA-approved Crohn's disease indications, including:

- Infliximab.
- Adalimumab.
- Certolizumab pegol.
- Natalizumab.
- Vedolizumab.
- Ustekinumab.
- Risankizumab.
- Upadacitinib.
- Mirikizumab.
- Guselkumab.

The overview presents medicine categories, mechanisms, regulatory status, evidence-source descriptions and verification dates.

Regulatory status refers to the United States and should not be interpreted as confirmation of approval or availability in other countries. The therapy overview is informational and does not provide treatment recommendations.

## 10. Independent Validation Using GSE221161

To evaluate whether selected gene-expression findings from GSE164871 were reproducible, I performed an independent validation analysis using:

**GSE221161 – Developing biomarkers incorporating high throughput RNA, DNA, small RNA sequencing and protein expression in Inflammatory Bowel Disease**

Source: [NCBI GEO – GSE221161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221161)

Related publication:

Chen KA, Nishiyama NC, Kennedy Ng MM, Shumway A et al. *Linking gene expression to clinical outcomes in pediatric Crohn's disease using machine learning.* Scientific Reports. 2024;14:2667.

### Dataset selection and preprocessing

The validation analysis focused on colon tissue samples:

| Group | Samples |
|---|---:|
| Crohn's disease | 56 |
| Non-IBD controls | 45 |
| Total | 101 |

One control sample, GSM6846724, was excluded in accordance with the original authors' analysis because the individual was subsequently diagnosed with indeterminate IBD.

The original processed expression values were retained, and a rounded count matrix was prepared to follow the original authors' count-processing approach.

A CPM-based low-expression filtering approximation was used before PyDESeq2 analysis. This was not an exact reproduction of the original edgeR `filterByExpr` procedure.

### Differential expression and validation results

The validation analysis used the design:

`~ batch + sex + status`

The comparison was Crohn's disease versus non-IBD controls.

Fifteen selected genes from the primary analysis were evaluated:

CXCL10, CCL4, SAA2, IL1A, SOCS3, GBP5, REG3A, GBP1, ADAMTS4, PLAU, UBE2L6, ICAM1, CASP1, PDPN and GBP4.

<|-- table --|>
| Validation measure | Result |
|---|---:|
| Candidate genes evaluated | 15 |
| Genes detected | 15 |
| Genes with matching direction | 15 |
| Genes significant in validation (adjusted p-value < 0.05) | 15 |
<|-- end table --|>

All 15 selected genes showed positive log2 fold changes and statistically significant adjusted p-values in the validation dataset.

### Batch sensitivity analysis

A second model excluding the batch term was evaluated:

`~ sex + status`

The comparison showed:
- Primary batch-adjusted model: 14,567 significant DEGs.
- No-batch sensitivity model: 14,822 significant DEGs.
- All 15 selected candidate genes retained their positive direction and statistical significance in both models.

This supports the consistency of the selected gene-expression associations under the two tested model specifications. However, the validation dataset has an imbalanced batch distribution, including only one Crohn's sample in batch 1, so batch-related uncertainty remains.

### Interpretation

The independent dataset supports replication of the expression direction and statistical significance of the 15 selected genes.

This does not establish causality, protein activity, pathway activation or therapeutic efficacy.

## 11. Interactive Dashboard Development

Following mentor feedback, I developed a Streamlit dashboard using Plotly and precomputed analytical results.

The application contains nine sections:

1. **Project Overview** – Research objective, dataset and project summary.
2. **Quality Control & PCA** – Library size, detected genes, sample-correlation heatmap, mitochondrial/rRNA QC, four PCA comparisons and PCA sensitivity analysis.
3. **Differential Expression** – DEG summaries, volcano plot, gene searches and filters.
4. **Key Gene Exploration** – Biological interpretation and expression exploration of selected genes.
5. **Pathway Enrichment** – GO and KEGG enrichment results and interactive visualizations.
6. **Candidate Signalling Pathway Exploration** – Exploratory gene-to-pathway associations and Crohn's disease therapy overview.
7. **Independent Validation** – Comparison of selected genes between GSE164871 and GSE221161, including batch sensitivity.
8. **AI Research Assistant** – A lightweight assistant that retrieves information from curated project datasets.
9. **Scientific Limitations & Reliability** – Interpretation boundaries, sensitivity analyses and limitations.

### Dashboard improvements

Following mentor feedback, the dashboard was improved with:
- A light theme and higher-contrast text and tables.
- Interactive PCA normalization-method selection.
- Per-gene sample-expression exploration.
- Pathway enrichment dot plots.
- Sample-correlation heatmap integration.
- Crohn's disease therapy overview.
- Independent validation visualizations.
- Scientific limitations and interpretation notes.

The AI research assistant uses curated project information and includes a distinction between RNA transcript abundance and protein activity or therapeutic effectiveness.

## 12. Project Activity and Decision Log

| Stage | Activity and decision | Outcome |
|---|---|---|
| 1. Initial planning | Discussed possible internship project ideas with my mentor. | Selected gene-expression analysis and visualization. |
| 2. Dataset selection | Evaluated public GEO datasets. | Selected GSE164871. |
| 3. Initial analysis | Performed initial PCA and PyDESeq2 analysis. | Established the primary analysis workflow. |
| 4. Normalization | Compared CPM and DESeq2 normalization. | Evaluated normalization effects on PCA. |
| 5. QC investigation | Examined low-count genes, VST, mitochondrial and rRNA contributions. | Identified GSM5021305 for further investigation. |
| 6. Sensitivity analysis | Compared primary results with and without GSM5021305. | Evaluated robustness of findings. |
| 7. Differential expression | Performed PyDESeq2 analysis. | Identified 1,594 significant DEGs. |
| 8. Pathway analysis | Performed GO and KEGG enrichment. | Identified inflammatory and cytokine-related themes. |
| 9. Biological interpretation | Developed gene and pathway interpretation tables. | Connected statistical results with biological functions. |
| 10. Therapeutic mapping | Explored candidate pathway associations. | Developed an exploratory target-mapping component. |
| 11. Dashboard development | Built the Streamlit application. | Implemented interactive analytical sections. |
| 12. AI integration | Developed a curated-data research assistant. | Added AI-assisted exploration with a BYOK approach. |
| 13. Independent validation | Analysed GSE221161 colon samples. | Evaluated 15 selected genes in an independent cohort. |
| 14. Dashboard refinement | Added validation visualizations, drug overview and correlation heatmap. | Expanded the dashboard following mentor feedback. |
| 15. GitHub documentation | Committed and pushed project updates to the CABS repository. | Maintained version-controlled project progress. |

## 13. Technology Stack

- **Python:** Main programming language.
- **Pandas and NumPy:** Data manipulation.
- **PyDESeq2:** Differential gene-expression analysis.
- **GSEApy:** GO and KEGG pathway enrichment.
- **Matplotlib and Seaborn:** Static scientific visualizations.
- **Plotly:** Interactive visualizations.
- **Streamlit:** Interactive dashboard development.
- **Git and GitHub:** Version control and project documentation.
- **NCBI GEO:** Public RNA-seq dataset source.
- **Google Gemini API:** Optional AI research assistant integration.

## 14. Scientific Limitations

- The primary dataset contains only eight samples, with four samples per group.
- The small primary sample size limits statistical power and generalizability.
- Bulk RNA-seq measurements may reflect differences in cell composition as well as changes in gene expression.
- PCA separation does not independently establish disease-specific biological effects.
- Mitochondrial and rRNA contributions require careful interpretation.
- Enrichment results indicate statistical overrepresentation, not direct pathway activation.
- Gene-to-therapeutic-target associations are exploratory and do not demonstrate clinical efficacy.
- The independent validation dataset has batch and sex imbalances.
- The validation workflow is not an exact reproduction of the original authors' complete analysis, including their TIN and RUV-derived covariates.
- The independent validation supports selected gene-expression associations but does not establish causality or therapeutic relevance.
- Further validation using larger cohorts and experimental evidence is needed.

## 15. Project Objective and Learning Outcomes

This internship project combines computational biology, statistical analysis and interactive data science to explore disease-associated gene-expression patterns.

Through this work, I developed practical experience in:

- Public biological dataset acquisition and preparation.
- RNA-seq quality control and statistical analysis.
- Differential expression and pathway enrichment.
- Independent dataset validation.
- Biological interpretation of computational findings.
- Scientific data visualization.
- Interactive dashboard development.
- Building transparent, evidence-grounded AI-assisted research tools.
- Version control and documenting iterative project decisions.

The project demonstrates how mentor feedback, iterative experimentation, independent validation and analytical decisions shaped the final application.

---

**Primary Dataset:** [NCBI GEO GSE164871](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164871)

**Independent Validation Dataset:** [NCBI GEO GSE221161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221161)

