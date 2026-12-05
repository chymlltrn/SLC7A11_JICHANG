#!/usr/bin/env python3
"""Verify paired ENA input digests, align/count each library, and compare deposited counts.

按 ENA 校验本地双端文件，逐样本比对、计数，并与 GEO 转录本表汇总值核对。
"""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("manifest", type=Path, help="ENA and GEO run manifest, TSV")
parser.add_argument("fastqs", type=Path, help="Directory containing SRR..._{1,2}.fastq.gz")
parser.add_argument("reference", type=Path, help="HISAT2 genome index, annotation.gtf and splice_sites.tsv")
parser.add_argument("geo_table", type=Path, help="GSE316624_transcripts_fpkm.txt.gz")
parser.add_argument("output", type=Path, help="New working directory with space for trimmed FASTQ and BAM")
parser.add_argument("--threads", type=int, default=6)
args = parser.parse_args()
if args.threads < 1:
    parser.error("--threads must be positive")
scripts = Path(__file__).resolve().parent
with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"geo_title", "run_accession", "fastq_md5", "fastq_bytes"}
    if not rows or not required.issubset(rows[0]):
        parser.error("Read an ENA/GEO run table with columns " + ", ".join(sorted(required)))
runs = [row["run_accession"] for row in rows]
if len(set(runs)) != len(runs) or any(not re.fullmatch(r"SRR[0-9]+", r) for r in runs):
    parser.error("Run accessions must be unique SRR identifiers")
args.output.mkdir(parents=True, exist_ok=False)

for row in rows:
    run = row["run_accession"]
    sample = row["geo_title"].replace("-", "_")
    pair = [args.fastqs / f"{run}_{mate}.fastq.gz" for mate in (1, 2)]
    sizes = list(map(int, row["fastq_bytes"].split(";")))
    hashes = row["fastq_md5"].split(";")
    if len(sizes) != 2 or len(hashes) != 2:
        raise ValueError(f"Missing paired-end manifest fields for {run}")
    for path, size, expected_md5 in zip(pair, sizes, hashes):
        if path.stat().st_size != size:
            raise ValueError(f"Incorrect file size for {path}")
        digest = hashlib.md5()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(4 * 1024**2), b""):
                digest.update(block)
        if digest.hexdigest() != expected_md5:
            raise ValueError(f"Incorrect ENA MD5 for {path}")
    subprocess.run(["bash", scripts / "align_and_count.sh", run, *pair, args.reference,
                    args.output / "align", str(args.threads), "reverse"], check=True)
    subprocess.run(["Rscript", scripts / "compare_gene_counts.R",
                    args.output / "align" / run / "gene_counts.tsv", args.geo_table, sample,
                    args.output / "validation" / run], check=True)
