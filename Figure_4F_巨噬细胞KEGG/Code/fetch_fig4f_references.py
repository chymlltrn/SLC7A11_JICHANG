"""Download mouse BioMart gene mappings and KEGG pathway memberships for Figure 4F."""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ensembl", default="https://www.ensembl.org",
                        help="Ensembl BioMart host. An archive host can pin the release.")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    query = """<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" count="" datasetConfigVersion="0.6">
<Dataset name="mmusculus_gene_ensembl" interface="default"><Attribute name="mgi_symbol"/><Attribute name="entrezgene_id"/></Dataset></Query>"""
    mart = args.ensembl.rstrip("/") + "/biomart/martservice?"
    urls = {
        "biomart_datasets.tsv": mart + urlencode({"type": "datasets", "mart": "ENSEMBL_MART_ENSEMBL"}),
        "mouse_symbol_entrez.tsv": mart + urlencode({"query": query}),
        "kegg_pathways.tsv": "https://rest.kegg.jp/list/pathway/mmu",
        "kegg_membership.tsv": "https://rest.kegg.jp/link/mmu/pathway",
        "kegg_release.txt": "https://rest.kegg.jp/info/kegg",
    }
    records = []
    for filename, url in urls.items():
        data = subprocess.check_output(["curl", "--fail", "--location", "--silent", "--show-error",
                                        "--compressed", "--max-time", "600", "--retry", "2", url])
        if len(data) < 100 or (filename.endswith(".tsv") and b"\t" not in data):
            raise ValueError(f"Unexpected response for {filename}")
        if filename == "biomart_datasets.tsv" and not any(
            b"mmusculus_gene_ensembl" in line and b"GRCm39" in line for line in data.splitlines()
        ):
            raise ValueError("Mus musculus GRCm39 dataset missing")
        if filename == "mouse_symbol_entrez.tsv" and sum(
            len(row.split(b"\t")) == 2 and row.split(b"\t")[1].isdigit() for row in data.splitlines()
        ) < 10000:
            raise ValueError("Incomplete symbol/Entrez mapping")
        if filename == "kegg_membership.tsv" and sum(line.startswith(b"path:mmu") for line in data.splitlines()) < 10000:
            raise ValueError("Incomplete organism-specific KEGG memberships")
        (args.output / filename).write_bytes(data)
        records.append(dict(file=filename, url=url, bytes=len(data), sha256=hashlib.sha256(data).hexdigest(),
                            timestamp_utc=datetime.now(timezone.utc).isoformat()))
    (args.output / "release_manifest.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
