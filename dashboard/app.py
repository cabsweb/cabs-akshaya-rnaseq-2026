
from pathlib import Path
import math
import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

# ==========================================
# CROHN'S DISEASE RNA-SEQ DASHBOARD
# ==========================================

BASE_DIR = Path(__file__).resolve().parent
ROOT = BASE_DIR.parent
DATA_DIR = BASE_DIR / "data"
QC_DIR = ROOT / "results" / "quality_control"
DEG_DIR = ROOT / "results" / "differential_expression"

DEG_FILE = DEG_DIR / "final_DESeq2_all_genes_annotated.csv"
def format_pvalue(value):
    if pd.isna(value):
        return "NA"
    if value < 0.001:
        return f"{value:.2e}"
    return f"{value:.4f}"


def format_fold_change(value):
    if pd.isna(value):
        return "NA"
    return f"{value:+.2f}"


def format_number(value):
    if pd.isna(value):
        return "NA"
    return f"{value:,.0f}"

st.set_page_config(
    page_title="Crohn's Disease RNA-seq Explorer",
    page_icon="🧬",
    layout="wide"
)


# ==========================================
# CUSTOM DASHBOARD DESIGN
# ==========================================


st.markdown("""
<style>
    /* Main application */
    .stApp {
        background-color: #BFEFFF;
        color: #172B4D;
    }

    /* Main content text */
    .stApp p,
    .stApp li,
    .stApp label,
    .stApp .stMarkdown {
        color: #26364A;
    }

    /* Headings */
    h1, h2, h3, h4 {
        color: #142D4E !important;
        font-weight: 700 !important;
    }

    /* Sidebar */
    [data-testid="stSidebar"] {
        background-color: #17365D;
    }

    [data-testid="stSidebar"] * {
        color: #FFFFFF !important;
    }

    [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {
        color: #FFFFFF !important;
    }

    /* Metric cards */
    [data-testid="stMetric"] {
        background-color: #FFFFFF;
        border: 1px solid #CBD5E1;
        border-radius: 12px;
        padding: 18px;
        box-shadow: 0 2px 6px rgba(15, 23, 42, 0.06);
    }

    [data-testid="stMetricLabel"] {
        color: #334155 !important;
        font-weight: 600 !important;
    }

    [data-testid="stMetricValue"] {
        color: #123B63 !important;
        font-weight: 750 !important;
    }

    /* Dataframes and tables */
    [data-testid="stDataFrame"] {
        border: 1px solid #CBD5E1;
        border-radius: 8px;
        background-color: #FFFFFF;
    }

    /* Input fields */
    .stTextInput input,
    .stNumberInput input,
    .stSelectbox div[data-baseweb="select"] {
        background-color: #FFFFFF;
        color: #172B4D !important;
        border-color: #94A3B8;
    }

    /* Buttons */
    .stButton > button {
    background-color: #123B63 !important;
    color: #FFFFFF !important;
    border: 1px solid #123B63 !important;
    font-weight: 600 !important;
    }

    .stButton > button p,
    .stButton > button span {
    color: #FFFFFF !important;
    }

    .stButton > button:hover {
    background-color: #1D5685 !important;
    color: #FFFFFF !important;
    border-color: #1D5685 !important;
    }

    /* Informational messages */
    [data-testid="stAlert"] {
        border-radius: 8px;
    }

    /* Dividers */
    hr {
        border-color: #CBD5E1;
    }

    /* Captions */
    .stCaption,
    [data-testid="stCaptionContainer"] {
        color: #475569 !important;
    }

    /* Better spacing for charts */
    [data-testid="stPlotlyChart"] {
        width: 100%;
        overflow: visible;
    }

/* Improve table readability */
[data-testid="stDataFrame"] {
    background-color: #FFFFFF !important;
    border: 1px solid #94A3B8 !important;
    border-radius: 10px;
}

/* Improve dataframe text visibility */
[data-testid="stDataFrame"] * {
    color: #172B4D;
}

/* Improve dataframe toolbar visibility */
[data-testid="stDataFrame"] button {
    color: #172B4D !important;
}

/* Improve dataframe container spacing */
[data-testid="stDataFrame"] {
    padding: 4px;
}

/* Improve chart readability */
[data-testid="stPlotlyChart"] {
    margin-top: 12px;
    margin-bottom: 20px;
}

</style>
""", unsafe_allow_html=True)

# Consistent Plotly chart styling
px.defaults.template = "plotly_white"
px.defaults.width = None



# ==========================================
# DATA LOADING
# ==========================================

@st.cache_data
def load_data():

    # Load dashboard data
    genes = pd.read_csv(DATA_DIR / "key_genes.csv")
    pathways = pd.read_csv(DATA_DIR / "significant_pathways.csv")
    targets = pd.read_csv(DATA_DIR / "therapeutic_targets.csv")

    # Load filtered raw gene expression counts
    ROOT_DIR = Path(__file__).resolve().parent.parent

    expression_file = (
    ROOT_DIR
    / "results"
    / "differential_expression"
    / "deseq2_normalized_counts.csv"
    )

    expression_data = pd.read_csv(expression_file)
    
    # Define sample groups
    control_samples = [
        "GSM5021302",
        "GSM5021303",
        "GSM5021304",
        "GSM5021305"
    ]

    crohns_samples = [
        "GSM5021306",
        "GSM5021307",
        "GSM5021308",
        "GSM5021309"
    ]

    # Load quality control data
    qc = pd.read_csv(
        QC_DIR / "sample_qc_report.csv",
        index_col=0
    )

    pca = pd.read_csv(
        QC_DIR / "normalized_pca_coordinates.csv",
        index_col=0
    )

    mito = pd.read_csv(
        QC_DIR / "mitochondrial_rRNA_QC.csv"
    )

    sensitivity = pd.read_csv(
        QC_DIR / "PCA_sensitivity" / "PCA_sensitivity_summary.csv"
    )

    # Load differential expression results
    deg = pd.read_csv(DEG_FILE)

    # Return all loaded data
    return (
        genes,
        pathways,
        targets,
        qc,
        pca,
        mito,
        sensitivity,
        deg,
        expression_data,
        control_samples,
        crohns_samples
    )


# ==========================================
# LOAD DATA INTO DASHBOARD
# ==========================================

try:
    (
        genes,
        pathways,
        targets,
        qc,
        pca,
        mito,
        sensitivity,
        deg,
        expression_data,
        control_samples,
        crohns_samples
    ) = load_data()

except Exception as error:
    st.error(f"Could not load dashboard data: {error}")
    st.stop()


# ==========================================
# PREPARE DIFFERENTIAL EXPRESSION DATA
# ==========================================

required_deg_columns = [
    "GeneID",
    "Symbol",
    "Description",
    "log2FoldChange",
    "padj",
    "baseMean"
]

missing_columns = [
    column for column in required_deg_columns
    if column not in deg.columns
]

if missing_columns:
    st.error(f"Missing DEG columns: {missing_columns}")
    st.stop()


deg["log2FoldChange"] = pd.to_numeric(
    deg["log2FoldChange"],
    errors="coerce"
)

deg["padj"] = pd.to_numeric(
    deg["padj"],
    errors="coerce"
)

deg["baseMean"] = pd.to_numeric(
    deg["baseMean"],
    errors="coerce"
)

deg = deg.dropna(
    subset=["log2FoldChange", "padj"]
).copy()

deg["padj"] = deg["padj"].clip(
    lower=1e-300,
    upper=1.0
)

deg["-log10(padj)"] = -np.log10(deg["padj"])

deg["Expression Status"] = np.select(
    [
        (deg["padj"] < 0.05) & (deg["log2FoldChange"] > 0),
        (deg["padj"] < 0.05) & (deg["log2FoldChange"] < 0)
    ],
    [
        "Upregulated",
        "Downregulated"
    ],
    default="Not significant"
)

# ==========================================
# SIDEBAR
# ==========================================

st.sidebar.title("🧬 RNA-seq: Crohn's disease")

page = st.sidebar.radio(
    "Navigation",
    [
        "Project Overview",
        "Quality Control & PCA",
        "Differential Expression",
        "Key Gene Exploration",
        "Pathway Enrichment",
        "Therapeutic Targets",
        "Independent Validation",
        "AI Research Assistant",
        "Scientific Limitations & Reliability"
    ]
)

st.sidebar.markdown("---")
st.sidebar.caption("Primary Dataset: GSE164871")
st.sidebar.caption("Independent Validation: GSE221161")
st.sidebar.caption("Crohn's Disease vs Non-IBD")

# ==========================================
# PROJECT OVERVIEW
# ==========================================

if page == "Project Overview":

    st.title("Crohn's Disease Gene Expression Explorer")

    st.markdown(
        "An interactive dashboard exploring "
        "gene expression, enriched biological pathways and "
        "candidate therapeutic target associations."
    )

    col1, col2, col3 = st.columns(3)

    col1.metric("Key Genes", len(genes))
    col2.metric("Significant Pathway Records", len(pathways))
    col3.metric("Target Mapping Records", len(targets))

    st.subheader("Project Information")

    st.write("""
    **Dataset:** GSE164871

    **Organism:** Homo sapiens

    **Tissue:** Colon

    **Comparison:** Crohn's disease vs healthy controls

    **Samples:** 4 Crohn's disease and 4 control samples

    **Analysis:** Quality control, PCA, differential expression,
    pathway enrichment, sensitivity analysis and therapeutic
    target mapping.
    """)

    st.info(
        "This dashboard presents computational findings. "
        "Associations do not establish causal mechanisms or "
        "clinical treatment effectiveness."
    )

# ==========================================
# QUALITY CONTROL & PCA
# ==========================================

elif page == "Quality Control & PCA":

    st.title("Quality Control & PCA")
    st.write("Explore sample quality and principal component analysis.")

    st.subheader("Sample Quality Metrics")

    qc_display = qc.copy()
    qc_display.index.name = "Sample"

    st.dataframe(qc_display, width="stretch")

    qc_chart = qc.reset_index()
    qc_chart = qc_chart.rename(
        columns={qc_chart.columns[0]: "Sample"}
    )

    col1, col2 = st.columns(2)

    with col1:
        fig = px.bar(
            qc_chart,
            x="Sample",
            y="total_counts",
            color="condition",
            title="Library Size by Sample",
            labels={
                "total_counts": "Total Read Counts",
                "condition": "Group"
            }
        )
        st.plotly_chart(fig, width="stretch")

    with col2:
        fig = px.bar(
            qc_chart,
            x="Sample",
            y="detected_genes",
            color="condition",
            title="Detected Genes by Sample",
            labels={
                "detected_genes": "Detected Genes",
                "condition": "Group"
            }
        )
        st.plotly_chart(fig, width="stretch")
            # ==================================
    # SAMPLE CORRELATION HEATMAP
    # ==================================

    st.subheader("Sample-to-Sample Correlation Heatmap")

    st.write(
        "Pearson correlation between samples based on "
        "their gene-expression profiles."
    )

    correlation_file = (
        Path(__file__).resolve().parent.parent
        / "results"
        / "quality_control"
        / "sample_correlation_heatmap.png"
    )

    if correlation_file.exists():
        st.image(
            str(correlation_file),
            caption="Sample-to-sample Pearson correlation heatmap",
            width="stretch"
        )
    else:
        st.warning("Sample correlation heatmap image was not found.")
    st.divider()

    
    # ==================================
    # INTERACTIVE PCA COMPARISON
    # ==================================

    st.subheader("Interactive PCA Comparison")

    pca_options = {
        "CPM": {
            "file": "CPM_PCA_coordinates.csv",
            "sample_col": "Unnamed: 0",
            "pc1": 53.969,
            "pc2": 16.136
        },
        "DESeq2 Normalized": {
            "file": "DESeq2_PCA_coordinates.csv",
            "sample_col": "sample",
            "pc1": 46.598,
            "pc2": 15.985
        },
        "Filtered Log-Normalized": {
            "file": "Filtered_DESeq2_LogNormalized_PCA_coordinates.csv",
            "sample_col": "sample",
            "pc1": 46.961,
            "pc2": 18.088
        },
        "Filtered VST": {
            "file": "Filtered_DESeq2_VST_PCA_coordinates.csv",
            "sample_col": "sample",
            "pc1": 52.301,
            "pc2": 12.947
        }
    }

    selected_pca = st.selectbox(
        "Select PCA normalization method",
        list(pca_options.keys())
    )

    pca_config = pca_options[selected_pca]

    pca_file = (
        Path(__file__).resolve().parent.parent
        / "results"
        / "quality_control"
        / pca_config["file"]
    )

    selected_pca_data = pd.read_csv(pca_file)

    selected_pca_data = selected_pca_data.rename(
        columns={
            pca_config["sample_col"]: "Sample"
        }
    )

    fig = px.scatter(
        selected_pca_data,
        x="PC1",
        y="PC2",
        color="condition",
        text="Sample",
        title=f"PCA: {selected_pca}",
        labels={
            "PC1": f"PC1 ({pca_config['pc1']:.2f}%)",
            "PC2": f"PC2 ({pca_config['pc2']:.2f}%)",
            "condition": "Group"
        }
    )

    fig.update_traces(
        textposition="top center",
        marker=dict(size=12)
    )

    fig.update_layout(
        template="plotly_white",
        xaxis_title=f"PC1 ({pca_config['pc1']:.2f}%)",
        yaxis_title=f"PC2 ({pca_config['pc2']:.2f}%)",
        legend_title="Sample Group"
    )

    st.plotly_chart(
        fig,
        width="stretch"
    )

    total_variance = (
        pca_config["pc1"] + pca_config["pc2"]
    )

    st.caption(
        f"{selected_pca}: PC1 and PC2 explain "
        f"{total_variance:.2f}% of total variance."
    )
        # ==================================
    # MITOCHONDRIAL AND rRNA QC
    # ==================================

    st.divider()

    st.subheader("Mitochondrial and rRNA Quality Assessment")

    mito_display = mito.copy()

    st.write(
        "Proportion of mitochondrial and ribosomal RNA reads "
        "across the eight samples."
    )

    st.dataframe(
        mito_display[
            [
                "Sample",
                "condition",
                "Mitochondrial_percentage",
                "rRNA_percentage"
            ]
        ].style.format({
            "Mitochondrial_percentage": "{:.2f}%",
            "rRNA_percentage": "{:.2f}%"
        }),
        width="stretch"
    )

    col1, col2 = st.columns(2)

    with col1:
        fig = px.bar(
            mito,
            x="Sample",
            y="Mitochondrial_percentage",
            color="condition",
            title="Mitochondrial Reads by Sample",
            labels={
                "Mitochondrial_percentage": "Mitochondrial Reads (%)",
                "condition": "Group"
            }
        )

        st.plotly_chart(fig, width="stretch")

    with col2:
        fig = px.bar(
            mito,
            x="Sample",
            y="rRNA_percentage",
            color="condition",
            title="rRNA Reads by Sample",
            labels={
                "rRNA_percentage": "rRNA Reads (%)",
                "condition": "Group"
            }
        )

        st.plotly_chart(fig, width="stretch")

    st.info(
        "QC observation: GSM5021305 shows a notably higher "
        "mitochondrial read proportion (77.99%) and rRNA read "
        "proportion (16.57%). This sample was retained in the "
        "primary analysis and evaluated separately through "
        "sensitivity analysis."
    )
        # ==================================
    # PCA SENSITIVITY ANALYSIS
    # ==================================

    st.divider()

    st.subheader("PCA Sensitivity Analysis")

    st.write(
        "Comparison of PCA variance explained after excluding "
        "mitochondrial and/or rRNA genes."
    )

    sensitivity_display = sensitivity.copy()

    st.dataframe(
        sensitivity_display.style.format({
            "PC1_variance": "{:.2f}%",
            "PC2_variance": "{:.2f}%",
            "Total_variance": "{:.2f}%"
        }),
        width="stretch"
    )

    fig = px.bar(
        sensitivity_display,
        x="Analysis",
        y="Total_variance",
        color="Analysis",
        title="Total Variance Explained Across QC Sensitivity Analyses",
        labels={
            "Analysis": "Analysis Type",
            "Total_variance": "PC1 + PC2 Variance (%)"
        },
        text_auto=".2f"
    )

    fig.update_layout(
        template="plotly_white",
        showlegend=False,
        xaxis_title="Analysis",
        yaxis_title="Total Variance Explained (%)"
    )

    st.plotly_chart(fig, width="stretch")

    st.caption(
        "Removing mitochondrial and rRNA genes produces only "
        "a modest change in the variance explained by PC1 and PC2. "
        "The overall PCA structure is therefore relatively robust "
        "to these gene exclusions."
    )

# ==========================================
# DIFFERENTIAL EXPRESSION EXPLORER
# ==========================================

elif page == "Differential Expression":

    st.title("Differential Expression Explorer")

    st.write(
        "Explore genes differentially expressed between "
        "Crohn's disease and healthy control samples."
    )

    # Summary counts
    significant = deg[deg["padj"] < 0.05]

    upregulated = significant[
        significant["log2FoldChange"] > 0
    ]

    downregulated = significant[
        significant["log2FoldChange"] < 0
    ]

    not_significant = deg[deg["padj"] >= 0.05]

    col1, col2, col3, col4 = st.columns(4)

    col1.metric("Total Genes", f"{len(deg):,}")
    col2.metric("Significant DEGs", f"{len(significant):,}")
    col3.metric("Upregulated", f"{len(upregulated):,}")
    col4.metric("Downregulated", f"{len(downregulated):,}")

    st.caption(
        "Significance is defined as adjusted p-value (padj) < 0.05. "
        "Direction is based on the sign of log2 fold change."
    )

    st.divider()

    # Volcano plot
    st.subheader("Interactive Volcano Plot")

    volcano = deg.copy()

    fig = px.scatter(
        volcano,
        x="log2FoldChange",
        y="-log10(padj)",
        color="Expression Status",
        color_discrete_map={
            "Upregulated": "#E45756",
            "Downregulated": "#4C78A8",
            "Not significant": "#B8B8B8"
        },
        hover_name="Symbol",
        hover_data={
            "GeneID": True,
            "Description": True,
            "log2FoldChange": ":.3f",
            "padj": ":.3e",
            "baseMean": ":.2f",
            "Expression Status": True
        },
        opacity=0.7,
        title="Differential Expression: Crohn's Disease vs Control",
        labels={
            "log2FoldChange": "Log2 Fold Change",
            "-log10(padj)": "-Log10 Adjusted P-value"
        }
    )

    fig.add_hline(
        y=-math.log10(0.05),
        line_dash="dash",
        line_color="black",
        annotation_text="padj = 0.05"
    )

    fig.add_vline(
        x=0,
        line_dash="dash",
        line_color="black"
    )

    fig.update_layout(
        height=600,
        legend_title="Expression Status"
    )

    st.plotly_chart(fig, width="stretch")

    st.divider()

    # Gene filtering
    st.subheader("Search and Filter Genes")

    col1, col2, col3 = st.columns(3)

    with col1:
        padj_limit = st.slider(
            "Maximum adjusted p-value",
            min_value=0.001,
            max_value=1.0,
            value=0.05,
            step=0.001,
            format="%.3f"
        )

    with col2:
        lfc_limit = st.slider(
            "Minimum absolute log2 fold change",
            min_value=0.0,
            max_value=5.0,
            value=0.0,
            step=0.1
        )

    with col3:
        direction = st.selectbox(
            "Expression direction",
            [
                "All",
                "Upregulated",
                "Downregulated",
                "Not significant"
            ]
        )

    search_gene = st.text_input(
        "Search by gene symbol, description or Gene ID",
        placeholder="Example: CXCL10"
    )

    filtered_deg = deg[
        (deg["padj"] <= padj_limit) &
        (deg["log2FoldChange"].abs() >= lfc_limit)
    ].copy()

    if direction != "All":
        filtered_deg = filtered_deg[
            filtered_deg["Expression Status"] == direction
        ]

    if search_gene.strip():
        search_text = search_gene.strip()

        search_mask = (
            filtered_deg["Symbol"].fillna("").astype(str).str.contains(
                search_text, case=False
            )
            |
            filtered_deg["Description"].fillna("").astype(str).str.contains(
                search_text, case=False
            )
            |
            filtered_deg["GeneID"].astype(str).str.contains(
                search_text, case=False
            )
        )

        filtered_deg = filtered_deg[search_mask]

    filtered_deg = filtered_deg.sort_values("padj")

    st.write(f"**Matching genes: {len(filtered_deg):,}**")

    display_columns = [
        "GeneID",
        "Symbol",
        "Description",
        "baseMean",
        "log2FoldChange",
        "padj",
        "Expression Status"
    ]

    display_deg = filtered_deg[display_columns].copy()

    display_deg["baseMean"] = display_deg["baseMean"].map(format_number)
    display_deg["log2FoldChange"] = display_deg["log2FoldChange"].map(format_fold_change)
    display_deg["padj"] = display_deg["padj"].map(format_pvalue)
    st.dataframe(
        display_deg,
        width="stretch",
        hide_index=True,
        height=450
    )

    # Download filtered results
    csv_data = filtered_deg.to_csv(index=False).encode("utf-8")

    st.download_button(
        label="Download Filtered Gene Results",
        data=csv_data,
        file_name="crohns_filtered_DEGs.csv",
        mime="text/csv"
    )

    # Download complete results
    full_csv = deg.to_csv(index=False).encode("utf-8")

    st.download_button(
        label="Download Complete Differential Expression Results",
        data=full_csv,
        file_name="crohns_all_differential_expression_results.csv",
        mime="text/csv"
    )

    st.info(
        "The volcano plot uses adjusted p-value < 0.05 to identify "
        "statistically significant genes. Fold-change filters in "
        "the table are interactive exploration settings."
    )


# ==========================================
# KEY GENE EXPLORATION
# ==========================================

elif page == "Key Gene Exploration":

    st.title("Key Gene Exploration")

    st.write(
        "Explore selected genes, their differential expression "
        "and biological interpretations."
    )

    if "Symbol" in genes.columns:

        # Gene selection
        gene_options = sorted(
            genes["Symbol"].dropna().unique().tolist()
        )

        selected_gene = st.selectbox(
            "Select a gene",
            gene_options
        )

        gene = genes[
            genes["Symbol"] == selected_gene
        ].iloc[0]

        st.subheader(f"Gene: {selected_gene}")

        # ==================================
        # DIFFERENTIAL EXPRESSION METRICS
        # ==================================

        col1, col2 = st.columns(2)

        col1.metric(
            "Log2 Fold Change",
            format_fold_change(gene["log2FoldChange"])
        )

        col2.metric(
            "Adjusted p-value",
            format_pvalue(gene["padj"])
        )

        # ==================================
        # BIOLOGICAL INTERPRETATION
        # ==================================

        st.subheader("Biological Interpretation")

        for column in [
            "Gene_Function",
            "Crohns_Relevance",
            "Therapeutic_Relevance",
            "Biological_Category"
        ]:

            if column in genes.columns:

                st.markdown(
                    f"**{column.replace('_', ' ')}**"
                )

                st.write(gene[column])

        # ==================================
        # SAMPLE-LEVEL NORMALIZED EXPRESSION
        # ==================================

        st.subheader("Sample-Level Expression")

        gene_id_match = deg.loc[
            deg["Symbol"] == selected_gene,
            "GeneID"
        ]

        if not gene_id_match.empty:

            selected_gene_id = int(gene_id_match.iloc[0])

            matching_expression = expression_data[
                expression_data["GeneID"] == selected_gene_id
            ]

        else:
            matching_expression = pd.DataFrame()

        if not matching_expression.empty:

            expression_values = matching_expression.iloc[0]

            sample_data = []

            for sample in control_samples:
                sample_data.append({
                    "Sample": sample,
                    "Group": "Control",
                    "Normalized Count": expression_values[sample]
                })

            for sample in crohns_samples:
                sample_data.append({
                    "Sample": sample,
                    "Group": "Crohn's",
                    "Normalized Count": expression_values[sample]
                })

            expression_df = pd.DataFrame(sample_data)

            expression_df["Log2(Normalized Count + 1)"] = np.log2(
                expression_df["Normalized Count"] + 1
            )

            fig_expression = px.bar(
                expression_df,
                x="Sample",
                y="Log2(Normalized Count + 1)",
                color="Group",
                title=f"{selected_gene}: Normalized Expression Across Samples",
                hover_data=["Normalized Count"],
                barmode="group"
            )

            fig_expression.update_layout(
                xaxis_title="Sample",
                yaxis_title="Log2(Normalized Count + 1)",
                template="plotly_white",
                legend_title="Sample Group"
            )

            st.plotly_chart(
                fig_expression,
                width="stretch"
            )

            st.caption(
                "Values represent log2-transformed DESeq2 size-factor-normalized "
                "counts. These values support exploratory comparison of "
                "expression across samples."
            )

        else:
            st.warning(
                f"No expression data found for {selected_gene}."
            )

    else:
        st.error(
            "The Symbol column is missing from key_genes.csv."
        )

    # ==========================================
    # ALL SELECTED GENES
    # ==========================================

    st.subheader("All Selected Genes")

    st.dataframe(
        genes,
        width="stretch"
    )

    # ==========================================
    # LOG2 FOLD CHANGE VISUALIZATION
    # ==========================================

    if "Symbol" in genes.columns:

        fig = px.bar(
            genes.sort_values("log2FoldChange"),
            x="log2FoldChange",
            y="Symbol",
            orientation="h",
            title="Log2 Fold Change of Selected Genes",
            color="log2FoldChange",
            color_continuous_scale="RdBu_r"
        )

        fig.update_layout(
            xaxis_title="Log2 Fold Change",
            yaxis_title="Gene",
            template="plotly_white"
        )

        st.plotly_chart(
            fig,
            width="stretch"
        )


# ==========================================
# PATHWAY ENRICHMENT
# ==========================================


elif page == "Pathway Enrichment":

    st.title("Pathway Enrichment Explorer")

    st.write(
        "Explore significantly enriched biological pathways "
        "across different enrichment categories."
    )

    categories = sorted(
        pathways["Analysis_Category"].dropna().unique()
    )

    selected_category = st.selectbox(
        "Select enrichment category",
        categories
    )

    filtered = pathways[
        pathways["Analysis_Category"] == selected_category
    ].copy()

    filtered["Adjusted_P_value"] = pd.to_numeric(
        filtered["Adjusted_P_value"],
        errors="coerce"
    )

    filtered = filtered.dropna(
        subset=["Adjusted_P_value"]
    )

    # ==================================
    # PATHWAY TABLE
    # ==================================

    st.subheader("Enriched Pathway Results")

    pathway_display = filtered.sort_values(
        "Adjusted_P_value"
    ).copy()

    pathway_display["Adjusted_P_value"] = (
        pathway_display["Adjusted_P_value"].map(format_pvalue)
    )

    st.dataframe(
        pathway_display,
        width="stretch",
        hide_index=True,
        height=450
    )

    if not filtered.empty:

        chart_data = filtered.nsmallest(
            15,
            "Adjusted_P_value"
        ).copy()

        chart_data["-log10 adjusted p-value"] = [
            -math.log10(max(value, 1e-300))
            for value in chart_data["Adjusted_P_value"]
        ]

        # ==================================
        # BAR CHART
        # ==================================

        st.subheader("Top Enriched Pathways")

        fig = px.bar(
            chart_data.sort_values("Adjusted_P_value"),
            x="-log10 adjusted p-value",
            y="Term",
            orientation="h",
            title="Top 15 Enriched Pathway Records",
            hover_data=["Adjusted_P_value"]
        )

        fig.update_layout(
            template="plotly_white",
            xaxis_title="-log10 Adjusted P-value",
            yaxis_title="Pathway"
        )

        st.plotly_chart(
            fig,
            width="stretch"
        )

        # ==================================
        # INTERACTIVE PATHWAY DOT PLOT
        # ==================================

        st.subheader("Pathway Significance Dot Plot")

        if "Genes" in chart_data.columns:

            chart_data["Gene_Count"] = (
                chart_data["Genes"]
                .fillna("")
                .apply(
                    lambda x: len([
                        gene.strip()
                        for gene in str(x).split(";")
                        if gene.strip()
                    ])
                )
            )

            fig_dot = px.scatter(
                chart_data,
                x="-log10 adjusted p-value",
                y="Term",
                size="Gene_Count",
                color="-log10 adjusted p-value",
                hover_data={
                    "Genes": True,
                    "Gene_Count": True,
                    "Adjusted_P_value": True
                },
                title="Pathway Significance and Gene Count",
                size_max=30,
                color_continuous_scale="Viridis"
            )

            fig_dot.update_layout(
                template="plotly_white",
                xaxis_title="-log10 Adjusted P-value",
                yaxis_title="Pathway",
                height=650
            )

            st.plotly_chart(
                fig_dot,
                width="stretch"
            )

        else:
            st.warning(
                "The Genes column is unavailable."
            )


# ==========================================
# THERAPEUTIC TARGET EXPLORATION
# ==========================================

elif page == "Therapeutic Targets":

    st.title("Candidate Signalling Pathway Exploration")

    st.write(
        "Explore candidate connections between enriched pathways "
        "and selected therapeutic signalling pathways."
    )

    target_options = sorted(
        targets["Candidate_Signalling_Pathway"].dropna().unique()
    )
    if "Wnt signalling" not in target_options:
        st.info(
        "Wnt signalling: No significant Wnt-specific enrichment "
        "was identified in this analysis. WNT5A was therefore "
        "excluded from the candidate pathway mapping."
    )

    selected_target = st.selectbox(
        "Select therapeutic pathway",
        target_options
    )

    pathway_explanations = {
        "IL-23 signalling": (
            "IL-23 is involved in immune signalling and the "
            "maintenance of inflammatory responses."
        ),
        "JAK-STAT signalling": (
            "JAK-STAT proteins transmit signals from cytokine "
            "receptors and regulate immune-related gene expression."
        ),
        "TNF signalling": (
            "TNF is an inflammatory cytokine involved in immune "
            "responses and intestinal inflammation."
        )
    }

    st.subheader(selected_target)

    st.info(
        pathway_explanations.get(
            selected_target,
            "This pathway has a potential biological association "
            "with the selected gene-expression results. Further "
            "validation is required."
        )
    )

    filtered_targets = targets[
        targets["Candidate_Signalling_Pathway"] == selected_target
    ]

    st.metric("Matching records", len(filtered_targets))

    st.dataframe(
        filtered_targets,
        width="stretch"
    )

    st.warning(
         "These are exploratory candidate biological associations based on "
         "gene overlap. They do not establish pathway activation, therapeutic "
         "effectiveness, or treatment recommendations."
    )
    st.divider()

    st.subheader("Crohn's Disease Therapy Overview")

    st.write(
        "Overview of medicines approved for Crohn's disease "
        "in the United States."
    )

    therapy_file = DATA_DIR / "crohns_therapy_overview.csv"

    if therapy_file.exists():
        therapy_data = pd.read_csv(therapy_file)

        if not therapy_data.empty:
            st.dataframe(
                therapy_data,
                width="stretch",
                hide_index=True
            )
        else:
            st.info("No therapy information is currently available.")
    else:
        st.warning("The Crohn's therapy overview file was not found.")


# ==========================================
# AI RESEARCH ASSISTANT
# ==========================================


elif page == "AI Research Assistant":

    st.title("🧠 Crohn's RNA-seq Research Assistant")

    st.write(
        "Explore genes, pathways and candidate therapeutic "
        "associations identified in this project."
    )

    st.info(
        "The assistant uses the project's curated CSV knowledge base. "
        "Gemini can provide explanations grounded in retrieved project data."
    )

    st.subheader("Optional Gemini AI")

    api_key = st.text_input(
        "Enter your Google Gemini API key",
        type="password",
        help="Optional. Your key is used for this session and is not saved in the project."
    )

    st.caption(
        "Without an API key, the curated knowledge-base search "
        "continues to work normally."
    )

    question = st.text_input(
        "Ask a research question",
        placeholder="Example: What is the biological role of CXCL10?"
    )

    if st.button("Search Knowledge Base", type="primary"):

        if not question.strip():
            st.warning("Please enter a question.")

        else:

            query = question.lower().strip()
            found = False
            context_parts = []

            # SEARCH KEY GENES
            gene_matches = genes[
                genes["Symbol"].fillna("").str.lower().apply(
                    lambda value: bool(value) and value in query
                )
            ]

            if not gene_matches.empty:

                found = True
                st.subheader("Gene Information")

                for _, gene in gene_matches.iterrows():

                    st.markdown(f"### {gene['Symbol']}")

                    col1, col2 = st.columns(2)

                    col1.metric(
                        "Log2 Fold Change",
                        f"{gene['log2FoldChange']:.3f}"
                    )

                    col2.metric(
                        "Adjusted p-value",
                        f"{gene['padj']:.3e}"
                    )

                    st.write("**Biological function:**", gene["Gene_Function"])
                    st.write("**Crohn's relevance:**", gene["Crohns_Relevance"])
                    st.write("**Therapeutic relevance:**", gene["Therapeutic_Relevance"])

                    context_parts.append(
                        f"Gene: {gene['Symbol']}\n"
                        f"Log2 fold change: {gene['log2FoldChange']}\n"
                        f"Adjusted p-value: {gene['padj']}\n"
                        f"Biological function: {gene['Gene_Function']}\n"
                        f"Crohn's relevance: {gene['Crohns_Relevance']}\n"
                        f"Therapeutic relevance: {gene['Therapeutic_Relevance']}"
                    )

                    st.divider()

            # SEARCH PATHWAYS
            pathway_matches = pathways[
                pathways["Term"].fillna("").str.lower().apply(
                    lambda value: bool(value) and value in query
                )
            ]

            if not pathway_matches.empty:

                found = True
                st.subheader("Pathway Information")

                for _, pathway in pathway_matches.head(10).iterrows():

                    st.markdown(f"### {pathway['Term']}")

                    st.write("**Category:**", pathway["Analysis_Category"])
                    st.write(
                        "**Adjusted p-value:**",
                        f"{pathway['Adjusted_P_value']:.3e}"
                    )
                    st.write("**Biological meaning:**", pathway["Biological_Meaning"])
                    st.write("**Crohn's relevance:**", pathway["Crohns_Relevance"])
                    st.write("**Associated genes:**", pathway["Genes"])

                    context_parts.append(
                        f"Pathway: {pathway['Term']}\n"
                        f"Category: {pathway['Analysis_Category']}\n"
                        f"Adjusted p-value: {pathway['Adjusted_P_value']}\n"
                        f"Biological meaning: {pathway['Biological_Meaning']}\n"
                        f"Crohn's relevance: {pathway['Crohns_Relevance']}\n"
                        f"Associated genes: {pathway['Genes']}"
                    )

                    st.divider()

            # SEARCH THERAPEUTIC TARGETS
            target_matches = targets[
                targets["Candidate_Signalling_Pathway"].fillna("").str.lower().apply(
                    lambda value: bool(value) and value in query
                )
                |
                targets["Matched_Genes"].fillna("").str.lower().apply(
                    lambda value: bool(value) and value in query
                )
            ]

            if not target_matches.empty:

                found = True
                st.subheader("Candidate Therapeutic Associations")

                st.dataframe(
                    target_matches[
                        [
                            "Enrichment_Term",
                            "Candidate_Signalling_Pathway",
                            "Matched_Genes",
                            "Interpretation"
                        ]
                    ],
                    width="stretch",
                    hide_index=True
                )

                for _, target in target_matches.iterrows():

                    context_parts.append(
                        f"Enrichment term: {target['Enrichment_Term']}\n"
                        f"Therapeutic pathway: {target['Candidate_Signalling_Pathway']}\n"
                        f"Matched genes: {target['Matched_Genes']}\n"
                        f"Interpretation: {target['Interpretation']}"
                    )

            # GEMINI-POWERED EXPLANATION
            if found and api_key.strip():

                st.subheader("Gemini AI Explanation")

                try:

                    from google import genai

                    client = genai.Client(api_key=api_key.strip())

                    project_context = "\n\n".join(context_parts)

                    prompt = f"""
                    You are a scientific research assistant.

                    Answer the user's question using ONLY the project
                    information supplied below.

                    Do not invent genes, results, pathways, statistics,
                    clinical conclusions or references.

                    Clearly distinguish statistical associations from
                    causal biological mechanisms.

                    Do not claim that a candidate therapeutic target
                    proves treatment effectiveness.

                    If the supplied information does not answer part
                    of the question, clearly state that limitation.

                    PROJECT INFORMATION:
                    {project_context}

                    USER QUESTION:
                    {question}
                    """

                    response = client.models.generate_content(
                        model="gemini-3.5-flash-lite",
                        contents=prompt
                    )

                    st.markdown(response.text)

                except Exception as error:

                    st.error(
                        "Gemini could not generate an explanation. "
                        "The knowledge-base results above are still available."
                    )

                    st.caption(f"Technical detail: {error}")

            elif found:

                st.info(
                    "Enter a Gemini API key to receive an AI-generated "
                    "explanation. Your curated search results are available above."
                )

            # FALLBACK
            if not found:

                st.warning(
                    "No exact gene, pathway or therapeutic-target "
                    "match was found in the knowledge base."
                )

                st.write(
                    "Try a gene such as CXCL10, a pathway such as "
                    "Cytokine-cytokine receptor interaction, or a target "
                    "such as TNF signalling."
                )

            st.caption(
                "Scientific note: RNA-seq measures transcript abundance. "
                "It does not directly establish protein abundance, "
                "protein activity or treatment effectiveness."
            )


elif page == "Independent Validation":

    st.title("Independent Validation — GSE221161")

    st.write(
        "This section evaluates whether the candidate genes identified "
        "in the primary GSE164871 analysis are independently supported "
        "by a second Crohn's disease colon RNA-seq dataset."
    )

    # ----------------------------------
    # Load validation data
    # ----------------------------------

    validation_file = DATA_DIR / "validation_gene_comparison.csv"

    if not validation_file.exists():
        st.error("Validation data file was not found.")
        st.stop()

    validation_df = pd.read_csv(validation_file)

    # ----------------------------------
    # Dataset overview
    # ----------------------------------

    st.subheader("1. Independent Dataset Overview")

    col1, col2, col3, col4 = st.columns(4)

    col1.metric("Dataset", "GSE221161")
    col2.metric("Crohn's samples", "56")
    col3.metric("Non-IBD samples", "45")
    col4.metric("Genes tested", "31,267")

    st.caption(
        "Colon tissue only. GSM6846724 was excluded following "
        "the original authors' analysis."
    )

    st.markdown("---")

    # ----------------------------------
    # Validation summary
    # ----------------------------------

    st.subheader("2. Candidate Gene Validation")

    total_genes = len(validation_df)

    detected = (
        validation_df["Gene_detected"].astype(str).str.lower() == "yes"
    ).sum()

    directionally_consistent = (
        validation_df["Direction_agreement"].astype(str).str.lower() == "yes"
    ).sum()

    significant = (
        validation_df["Validation_significance"]
        .astype(str).str.lower() == "significant"
    ).sum()

    col1, col2, col3, col4 = st.columns(4)

    col1.metric("Candidate genes", total_genes)
    col2.metric("Detected", f"{detected}/{total_genes}")
    col3.metric("Same direction", f"{directionally_consistent}/{total_genes}")
    col4.metric("Significant", f"{significant}/{total_genes}")

    st.success(
        "All 15 candidate genes were detected, directionally consistent "
        "and statistically significant in the independent dataset."
    )

    # ----------------------------------
    # Fold-change comparison
    # ----------------------------------

    st.subheader("3. Original vs Validation Log2 Fold Change")

    plot_df = validation_df[
        ["Symbol", "Original_log2FC", "Validation_log2FC"]
    ].melt(
        id_vars="Symbol",
        var_name="Dataset",
        value_name="Log2 Fold Change"
    )

    plot_df["Dataset"] = plot_df["Dataset"].replace({
        "Original_log2FC": "GSE164871",
        "Validation_log2FC": "GSE221161"
    })

    fig = px.bar(
        plot_df,
        x="Symbol",
        y="Log2 Fold Change",
        color="Dataset",
        barmode="group",
        title="Comparison of 15 Candidate Genes Across Datasets",
        template="plotly_white"
    )

    fig.update_layout(
        xaxis_title="Candidate Gene",
        yaxis_title="Log2 Fold Change",
        legend_title="Dataset",
        xaxis_tickangle=-45
    )

    st.plotly_chart(fig, use_container_width=True)

    st.caption(
        "Positive values indicate higher expression in Crohn's disease "
        "relative to non-IBD controls."
    )

    # ----------------------------------
    # Detailed comparison table
    # ----------------------------------

    st.subheader("4. Gene-Level Validation Results")

    display_df = validation_df[
        [
            "Symbol",
            "Original_log2FC",
            "Original_padj",
            "Validation_log2FC",
            "Validation_padj",
            "Direction_agreement",
            "Validation_significance"
        ]
    ].copy()

    display_df = display_df.rename(columns={
        "Symbol": "Gene",
        "Original_log2FC": "GSE164871 log2FC",
        "Original_padj": "GSE164871 adjusted p-value",
        "Validation_log2FC": "GSE221161 log2FC",
        "Validation_padj": "GSE221161 adjusted p-value",
        "Direction_agreement": "Direction consistent",
        "Validation_significance": "Validation significance"
    })

    st.dataframe(
        display_df.style.format({
            "GSE164871 log2FC": "{:.3f}",
            "GSE164871 adjusted p-value": "{:.2e}",
            "GSE221161 log2FC": "{:.3f}",
            "GSE221161 adjusted p-value": "{:.2e}"
        }),
        use_container_width=True,
        hide_index=True
    )

    # ----------------------------------
    # Batch sensitivity
    # ----------------------------------

    st.subheader("5. Batch Sensitivity Analysis")

    col1, col2, col3 = st.columns(3)

    col1.metric("Batch-adjusted DEGs", "14,567")
    col2.metric("Without-batch DEGs", "14,822")
    col3.metric("Candidate genes consistent", "15/15")

    st.info(
        "All 15 candidate genes retained their positive fold-change "
        "direction and adjusted p-value below 0.05 in both the "
        "batch-adjusted (~ batch + sex + status) and no-batch "
        "(~ sex + status) models."
    )

    # ----------------------------------
    # Interpretation and limitations
    # ----------------------------------

    st.subheader("6. Biological Interpretation")

    st.markdown("""
    The independent dataset supports the expression associations
    identified in the primary Crohn's disease analysis.

    The 15 candidate genes showed consistent upregulation across
    both datasets. This provides independent support for the
    candidate-gene signature associated with intestinal inflammation.
    """)

    st.subheader("7. Validation Limitations")

    st.markdown("""
    - The validation cohort has an imbalanced batch distribution,
      including only one Crohn's sample in batch 1.
    - Sex distribution differs between the disease and control groups.
    - The original authors' model included TIN and an RUV-derived
      factor, which were unavailable for this analysis.
    - The Python expression filter approximated edgeR filterByExpr;
      it was not an exact reproduction.
    - Rounded Salmon-derived gene-level estimates were analyzed
      using PyDESeq2.
    - Gene-expression associations do not establish causality,
      protein activity or therapeutic effectiveness.
    """)

    st.success(
        "Conclusion: All 15 candidate genes showed independent "
        "directional and statistical validation in GSE221161, "
        "with consistent findings in the batch sensitivity comparison."
    )

elif page == "Scientific Limitations & Reliability":

    st.title("Scientific Limitations & Reliability")
    st.write(
        "This section summarizes the major limitations of the analysis "
        "and the sensitivity checks used to assess the robustness of findings."
    )

    st.subheader("1. Study Design Limitations")

    st.markdown("""
    - **Small sample size:** The analysis includes 8 samples (4 controls and 4 Crohn's disease samples). Findings should be interpreted cautiously.
    - **Tissue heterogeneity:** Bulk colon tissue contains multiple cell types. Observed expression differences may partly reflect changes in cell composition.
    - **Single dataset:** Results are based on one public GEO dataset and require independent validation.
    - **RNA-level measurements:** Changes in gene expression do not necessarily indicate corresponding changes in protein abundance or biological activity.
    """)

    st.subheader("2. Sample Quality Considerations")

    col1, col2 = st.columns(2)

    col1.metric("Mitochondrial reads", "77.99%", "GSM5021305")
    col2.metric("rRNA reads", "16.57%", "GSM5021305")

    st.warning(
        "GSM5021305 showed an unusually high mitochondrial and ribosomal RNA "
        "contribution. It was retained in the primary analysis, and a "
        "sensitivity analysis was performed after excluding it."
    )

    st.subheader("3. Differential Expression Sensitivity")

    col1, col2, col3 = st.columns(3)

    col1.metric("Primary analysis DEGs", "1,594")
    col2.metric("Sensitivity analysis DEGs", "1,397")
    col3.metric("Shared significant genes", "1,178")

    st.metric("Fold-change correlation", "0.9581")
    st.metric("Direction agreement", "89.5%")

    st.success(
        "The high fold-change correlation and substantial overlap suggest "
        "that many differential expression findings were robust to excluding "
        "the sample with unusual RNA composition."
    )

    st.subheader("4. Pathway Analysis Reliability")

    st.markdown("""
    The sensitivity analysis retained the major biological themes observed
    in the primary analysis:

    - Cytokine and chemokine signalling
    - Inflammatory and immune responses
    - Extracellular matrix organization
    - Cytokine–cytokine receptor interactions

    These recurring themes support the consistency of the major pathway
    findings. Individual pathway significance may still vary between analyses.
    """)

    st.subheader("5. Interpretation and Future Validation")

    st.markdown("""
    - Pathway enrichment identifies statistical associations, not proof of causation.
    - Therapeutic target mappings are exploratory biological associations, not evidence of treatment effectiveness.
    - Independent RNA-seq datasets, experimental validation, and protein-level studies are needed.
    - Larger cohorts and cell-type-specific analyses could improve confidence in the findings.
    """)

    st.info(
        "Overall interpretation: The major inflammatory and cytokine-related "
        "signals were reasonably consistent in the sensitivity analysis, "
        "but the small sample size and sample-quality variation require "
        "cautious interpretation."
    )

# ==========================================
# FOOTER
# ==========================================

st.sidebar.markdown("---")
st.sidebar.caption("Bioinformatics Research Project")
st.sidebar.caption("RNA-seq")
st.sidebar.caption("GSE164871 | Crohn's Disease")
