"""Check the downloaded mouse annotation files against the snapshot used in the paper audit."""
import argparse
import csv
import hashlib
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("references", type=Path)
args = parser.parse_args()
manifest = Path(__file__).with_name("reference_sha256.tsv")
with manifest.open(newline="", encoding="utf-8") as f:
    for item in csv.DictReader(f, delimiter="\t"):
        path = args.references / item["file"]
        observed = hashlib.sha256(path.read_bytes()).hexdigest()
        if observed != item["sha256"]:
            raise SystemExit(f"Reference snapshot differs for {path.name}: {observed}")
        print(f"OK {path.name}")
