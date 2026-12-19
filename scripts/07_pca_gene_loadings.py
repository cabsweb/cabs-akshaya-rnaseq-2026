
from pathlib import Path
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet

COUNT_FILE = Path("data/raw/GSE164871_raw_counts.tsv.gz")
METADATA_FILE = Path("data/metadata.csv")

OUT = Path("results/quality_control")
OUT.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(
    COUNT_FILE,
    sep="\t",
    compression="gzip",
    index_col=0
)

metadata = pd.read_csv(
    METADATA_FILE
).set_index("sample")

samples = metadata.index.tolist()
counts = counts[samples].apply(pd.to_numeric, errors="raise")
counts = counts.loc[counts.sum(axis=1) >= 10].astype(int)

dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition",
    n_cpus=2
)

dds.deseq2()

normalized = pd.DataFrame(
    dds.layers["normed_counts"],
    index=samples,
    columns=counts.index
)

log_data = np.log2(normalized + 1)

top_genes = (
    log_data.var(axis=0)
    .nlargest(min(500, log_data.shape[1]))
    .index
)

X = log_data[top_genes]

pca = PCA(n_components=2)
pca.fit(X)

loadings = pd.DataFrame(
    pca.components_.T,
    index=top_genes,
    columns=["PC1_loading", "PC2_loading"]
)

loadings["PC1_absolute"] = loadings["PC1_loading"].abs()
loadings["PC2_absolute"] = loadings["PC2_loading"].abs()

loadings.sort_values(
    "PC1_absolute",
    ascending=False
).to_csv(OUT / "pca_gene_loadings_PC1.csv")

loadings.sort_values(
    "PC2_absolute",
    ascending=False
).to_csv(OUT / "pca_gene_loadings_PC2.csv")

print("\nTop genes contributing to PC1:")
print(loadings.nlargest(15, "PC1_absolute"))

print("\nTop genes contributing to PC2:")
print(loadings.nlargest(15, "PC2_absolute"))

print("\nPCA loading analysis completed.")
