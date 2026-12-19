
import requests
import gzip
from pathlib import Path

url = (
    "https://www.ncbi.nlm.nih.gov/geo/download/"
    "?type=rnaseq_counts"
    "&acc=GSE164871"
    "&format=file"
    "&file=GSE164871_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)

output = Path("data/raw/GSE164871_raw_counts.tsv.gz")

print("Checking NCBI count matrix...")

try:
    response = requests.get(
        url,
        timeout=90,
        headers={"User-Agent": "GEO-analysis-project"}
    )

    print("HTTP status:", response.status_code)
    print("Response size:", len(response.content), "bytes")

    if response.status_code == 200:
        try:
            # Validate gzip format
            content = gzip.decompress(response.content)

            if not content:
                raise ValueError("Empty file")

            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes(response.content)

            print("SUCCESS: Valid gzip file downloaded.")
            print("Saved to:", output)

            print("\nFirst lines:")
            print(content[:500].decode("utf-8", errors="replace"))

        except Exception as error:
            print("The response is not a valid gzip count matrix.")
            print("Details:", error)

    else:
        print("NCBI did not provide this count file.")
        print(response.text[:500])

except requests.RequestException as error:
    print("Download error:", error)
