
from pathlib import Path
import pandas as pd
import shutil

# Project directories
ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "results" / "biological_interpretation"
DEST = ROOT / "dashboard" / "data"

DEST.mkdir(parents=True, exist_ok=True)

# Source and destination files
files = {
    "integrated_key_genes.csv": "key_genes.csv",
    "integrated_significant_pathways.csv": "significant_pathways.csv",
    "integrated_therapeutic_targets.csv": "therapeutic_targets.csv"
}

print("DASHBOARD DATA PREPARATION")
print("-" * 40)

for source_name, destination_name in files.items():

    source_file = SOURCE / source_name
    destination_file = DEST / destination_name

    if not source_file.exists():
        raise FileNotFoundError(
            f"Missing source file: {source_file}"
        )

    df = pd.read_csv(source_file)

        # Basic validation
    print(f"\nFile: {source_name}")
    print("Rows:", len(df))
    print("Columns:", len(df.columns))
    print("Missing values:", df.isnull().sum().sum())

    if df.empty:
        raise ValueError(f"Source file is empty: {source_file}")

    if len(df.columns) == 0:
        raise ValueError(f"Source file has no columns: {source_file}")

    # Copy validated dataset
    shutil.copy2(source_file, destination_file)

    print("Saved to:", destination_file)

# Create dashboard data summary
summary = {
    "Dataset": [
        "Key genes",
        "Significant pathways",
        "Therapeutic target mappings"
    ],
    "File": [
        "key_genes.csv",
        "significant_pathways.csv",
        "therapeutic_targets.csv"
    ],
    "Description": [
        "Biological interpretation of selected Crohn's disease genes",
        "Significant GO and KEGG enrichment records",
        "Candidate therapeutic pathway associations"
    ]
}

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    DEST / "dashboard_data_summary.csv",
    index=False
)

print("\n" + "=" * 40)
print("DASHBOARD DATA PREPARATION COMPLETED")
print("=" * 40)

print("\nDashboard data files:")
for file in DEST.iterdir():
    print("-", file.name)
