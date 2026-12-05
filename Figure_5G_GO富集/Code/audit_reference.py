"""Compare the deposited transcript-to-gene IDs with a supplied GENCODE GTF."""
import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


def stable_id(identifier):
    # Preserve the GENCODE pseudoautosomal-region suffix when stripping versions.
    return re.sub(r"\.\d+(?=_PAR_Y$|$)", "", identifier)


def audit(count_table, annotation):
    mapping = defaultdict(set)
    attributes = re.compile(r'(?:^|;\s*)(gene_id|transcript_id) "([^"]+)"')
    opener = gzip.open if annotation.suffix == ".gz" else open
    with opener(annotation, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 9 and fields[2] == "transcript":
                ids = dict(attributes.findall(fields[8]))
                mapping[stable_id(ids["transcript_id"])].add(stable_id(ids["gene_id"]))
    if not mapping:
        raise ValueError("No transcript rows with GENCODE IDs found in the supplied GTF")
    totals = Counter()
    with gzip.open(count_table, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            transcript = stable_id(row["t_name"])
            gene = stable_id(row["gene_id"])
            totals["deposited_transcript_rows"] += 1
            if transcript not in mapping:
                totals["transcript_id_absent_from_gtf"] += 1
            elif gene in mapping[transcript]:
                totals["transcript_and_gene_id_match"] += 1
            else:
                totals["transcript_id_present_gene_id_differs"] += 1
    for label in ("deposited_transcript_rows", "transcript_and_gene_id_match",
                  "transcript_id_present_gene_id_differs", "transcript_id_absent_from_gtf"):
        print(f"{label}\t{totals[label]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf", type=Path, help="GENCODE primary assembly GTF (.gtf or .gtf.gz)")
    parser.add_argument("--count-table", type=Path,
                        default=Path(__file__).resolve().parents[1] /
                        "data/GSE316624_transcripts_fpkm.txt.gz")
    args = parser.parse_args()
    audit(args.count_table, args.gtf)
