
import pandas as pd

file_path = "data/annotation/Human.GRCh38.p13.annot.tsv.gz"

# Read the compressed annotation file
annotation = pd.read_csv(file_path, sep="\t", compression="gzip")

print("Annotation file shape:", annotation.shape)

print("\nAvailable columns:")
for column in annotation.columns:
    print("-", column)

print("\nFirst five rows:")
print(annotation.head().to_string())

print("\nMissing values:")
print(annotation.isnull().sum())
