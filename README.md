# Crohn's Disease RNA-seq Analysis & AI-Assisted Interactive Dashboard

**CABS Data Science Winter Internship**

**Research Area:** Bioinformatics, Gene Expression Analysis, Data Science and Biological Data Visualization

**Dataset:** NCBI GEO – GSE164871  
**Organism:** Homo sapiens  
**Comparison:** Crohn's Disease vs. Healthy Controls  
**Analysis Environment:** Python, VS Code, Streamlit and Plotly
https://cabs-datascience-internship-4yqigiy76cm4p2txp8bv8z.streamlit.app/

---

## 1. Project Overview

This project investigates gene expression differences between Crohn's disease patients and healthy controls using publicly available RNA-seq data from the NCBI Gene Expression Omnibus (GEO).

The project began as a gene expression analysis and visualization task and gradually developed into an interactive bioinformatics research dashboard, following discussions and recommendations from my CABS internship mentor.

The analysis includes quality control, normalization comparisons, Principal Component Analysis (PCA), differential gene expression, pathway enrichment, biological interpretation, and exploratory mapping of altered pathways to potential therapeutic targets.

The final objective is to make complex RNA-seq results easier to explore and interpret through an interactive Streamlit dashboard with a lightweight, results-grounded research assistant.

## 2. Research Question

**Which genes and biological pathways are significantly altered in Crohn's disease colon tissue compared with healthy controls, and how can these findings be connected to biological functions and potential therapeutic targets?**

## 3. Dataset Selection

Following the mentor's recommendation to use a publicly available RNA-seq dataset with two clearly defined groups, I evaluated suitable datasets and selected:

**GSE164871 – Crohn's Disease**

Source: [NCBI GEO – GSE164871](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164871)

| Group | Samples |
|---|---:|
| Healthy Controls | 4 |
| Crohn's Disease | 4 |
| Total | 8 |

- Species: Homo sapiens
- Tissue: Human colon tissue
- Data type: Bulk RNA-seq
- Reference genome: GRCh38
- Input: Raw integer gene counts

The dataset was selected because it provides disease-relevant colon tissue and an available raw count matrix suitable for PyDESeq2 analysis.

Only publicly available data were used.

## 4. Mentor Guidance and Project Decisions

The project direction evolved through the following discussions:

**Initial project direction**

My mentor recommended gene expression analysis and visualization (Idea #2), considering the two-week project timeframe and the opportunity to learn statistical analysis and data visualization.

The suggested workflow was:
1. Select a public RNA-seq dataset.
2. Formulate a clear biological research question.
3. Perform data cleaning, normalization, PCA, differential expression and pathway enrichment.
4. Create visualizations such as PCA plots, volcano plots and heatmaps.

**Dataset and biological direction**

My mentor recommended GSE164871 and suggested performing an initial PCA and PyDESeq2 analysis before proceeding with more detailed analysis.

The mentor also suggested exploring:
- Normalization methods: CPM vs. DESeq2 median-of-ratios.
- Low-count filtering and variance stabilization.
- Mitochondrial and rRNA quality-control sensitivity.
- Disease-associated genes and pathways.
- Potential therapeutic connections involving TNF, IL-23, JAK, TL1A and WNT5A.

**Project expansion to Track #3**

Following the CABS Track #3 discussion, the project was expanded into an interactive dashboard using Streamlit and Plotly.

My mentor advised keeping the application lightweight, using precomputed results and avoiding supervised machine-learning classifiers because the dataset contains only eight samples.

The proposed dashboard structure included:
1. Multi-version QC and PCA.
2. Biological and drug insights.
3. A lightweight AI research assistant grounded in curated project knowledge.

**AI integration guidance**

My mentor recommended supporting a Google Gemini API key through a user-input field (Bring Your Own Key / BYOK), without committing API keys to GitHub. The dashboard should remain usable even without an API key.

## 5. Analysis Workflow

The project followed this analytical workflow:

1. **Dataset acquisition and preparation:** Downloaded the public GEO raw count matrix, sample metadata and gene annotation.
2. **Quality control and preprocessing:** Examined library sizes, detected genes, sample correlations, low-count genes, mitochondrial and rRNA contributions.
3. **Normalization and PCA:** Compared CPM, DESeq2 normalization, filtered log-normalized data and variance-stabilized expression.
4. **Differential expression:** Used PyDESeq2 with a Crohn's disease vs. Control comparison.
5. **Pathway enrichment:** Performed GO Biological Process, Cellular Component, Molecular Function and KEGG enrichment using GSEApy.
6. **Biological interpretation and visualization:** Investigated key genes, enriched pathways and exploratory therapeutic target associations.
7. **Interactive dashboard development:** Integrated precomputed results into a Streamlit and Plotly application.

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
- Sample correlation analysis.
- Low-count filtering.
- Identification of mitochondrial and rRNA contributions.
- PCA sensitivity analysis after excluding mitochondrial and rRNA genes.
- Investigation of GSM5021305 as a potential QC outlier.

A notable finding was the high mitochondrial and rRNA contribution in GSM5021305. Rather than automatically excluding this sample, I retained it in the primary analysis and performed sensitivity analysis without it.

The PCA and downstream analyses were therefore evaluated under multiple preprocessing conditions.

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

Some of the prominent upregulated genes included:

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

Sensitivity analysis showed that the major inflammatory, cytokine and extracellular matrix findings remained broadly consistent after excluding GSM5021305.

## 9. Exploratory Therapeutic Target Mapping

To connect the biological findings with translational research, I developed an exploratory mapping between significantly enriched pathways, associated genes and selected therapeutic target areas.

The mapping explored:

| Target area | Associated target |
|---|---|
| TNF signalling | TNF |
| IL-23 signalling | IL23A |
| JAK-STAT signalling | JAK2, STAT1, STAT3 |
| Wnt signalling | WNT5A |

The analysis generated 541 target-pathway associations across the mapped significant pathway records.

These associations are exploratory biological connections. They do not establish therapeutic effectiveness, clinical response or drug suitability.

A separate, evidence-based review of FDA-approved and investigational Crohn's disease therapies is an important area for further development.

## 10. Interactive Dashboard Development

Following mentor feedback, I developed a Streamlit-based dashboard using precomputed analytical results.

The application is organized into eight sections:

1. **Project Overview** – Research objective, dataset and project summary.
2. **Quality Control & PCA** – Sample quality metrics and PCA comparisons.
3. **Differential Expression** – DEG summaries, volcano plot, gene searches and filters.
4. **Key Gene Exploration** – Biological interpretation of selected genes.
5. **Pathway Enrichment** – GO and KEGG enrichment results.
6. **Therapeutic Targets** – Exploratory pathway-to-target associations.
7. **AI Research Assistant** – A lightweight assistant that retrieves information from curated project datasets.
8. **Scientific Limitations & Reliability** – Interpretation boundaries and sensitivity-analysis findings.

**Current AI assistant implementation:**

The initial assistant uses exact matching against curated gene, pathway and therapeutic-target datasets. It has been tested with known queries, including CXCL10, TNF signalling and Cytokine-cytokine receptor interaction. Unknown queries return a message indicating that the requested information is not available in the curated dataset.

Gemini API / BYOK integration remains a planned enhancement and should not be confused with the current exact-match implementation.

## 11. Project Activity and Decision Log

This section records the project's development, mentor discussions and the reasoning behind major decisions.

| Stage | Activity and decision | Outcome |
|---|---|---|
| 1. Initial planning | Discussed possible internship project ideas with my mentor. | Selected gene expression analysis and visualization. |
| 2. Dataset selection | Evaluated public GEO datasets and discussed GSE164871 with my mentor. | Selected Crohn's disease colon tissue RNA-seq data. |
| 3. Initial analysis | Downloaded the raw count matrix and performed initial PCA and PyDESeq2 analysis. | Confirmed a basis for downstream analysis. |
| 4. PCA interpretation | Discussed sample separation and clinical heterogeneity with my mentor. | Expanded QC beyond the initial PCA. |
| 5. Normalization | Compared CPM and DESeq2 normalization. | Evaluated the effect of normalization choices on PCA. |
| 6. QC investigation | Examined low-count genes, VST, mitochondrial and rRNA contributions. | Identified GSM5021305 as a sample requiring additional investigation. |
| 7. Sensitivity analysis | Compared results with and without GSM5021305 and investigated PCA sensitivity to gene filtering. | Evaluated the robustness of the findings. |
| 8. Differential expression | Performed final PyDESeq2 analysis and generated DEG tables. | Identified 1,594 significant DEGs. |
| 9. Pathway analysis | Performed GO and KEGG enrichment using GSEApy. | Identified major inflammatory and cytokine-related biological themes. |
| 10. Biological interpretation | Developed gene and pathway interpretation tables. | Connected statistical findings with biological functions. |
| 11. Therapeutic mapping | Explored relationships between altered pathways and selected therapeutic targets. | Generated exploratory target-pathway associations. |
| 12. Dashboard planning | Discussed CABS Track #3 with my mentor. | Expanded the project into an interactive dashboard. |
| 13. Dashboard development | Built the Streamlit application using Plotly and precomputed CSV files. | Implemented eight dashboard sections. |
| 14. Research assistant | Developed and tested a curated-data lookup assistant. | Verified gene, pathway and unknown-query handling. |
| 15. GitHub documentation | Initialized Git, committed the project and uploaded it to a personal repository. | Created a version-controlled project for mentor review. |

## 12. Technology Stack

- **Python:** Main programming language.
- **Pandas and NumPy:** Data manipulation.
- **PyDESeq2:** Differential gene expression analysis.
- **GSEApy:** GO and KEGG pathway enrichment.
- **Matplotlib and Seaborn:** Static scientific visualizations.
- **Plotly:** Interactive visualizations.
- **Streamlit:** Interactive dashboard development.
- **Git and GitHub:** Version control and project documentation.
- **NCBI GEO:** Public RNA-seq dataset source.

## 13. Scientific Limitations

- The dataset contains only eight samples, with four samples per group.
- The small sample size limits statistical power and generalizability.
- Bulk RNA-seq measurements may reflect differences in cell composition as well as changes in gene expression.
- PCA separation does not independently establish disease-specific biological effects.
- Mitochondrial and rRNA contributions require careful interpretation.
- Enrichment results indicate statistical overrepresentation, not direct pathway activation.
- Gene-to-therapeutic-target associations are exploratory and do not demonstrate clinical efficacy.
- Independent validation using larger cohorts and additional experimental evidence is needed.

## 14. Project Objective and Learning Outcomes

This internship project combines computational biology, statistical analysis and interactive data science to explore disease-associated gene expression patterns.

Through this work, I aim to develop practical experience in:

- Public biological dataset acquisition and preparation.
- RNA-seq quality control and statistical analysis.
- Differential expression and pathway enrichment.
- Biological interpretation of computational findings.
- Scientific data visualization.
- Interactive dashboard development.
- Building transparent, evidence-grounded AI-assisted research tools.

The project also documents how mentor feedback, iterative experimentation and analytical decisions shaped the final application.

---

**Dataset:** [NCBI GEO GSE164871](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164871)

**Internship:** Chinese American Biopharmaceutical Society (CABS) 


