#!/usr/bin/env python3
"""Check complete GSE316624 FASTQs against ENA and run FastQC 0.12.1."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
from zipfile import ZipFile


@dataclass(frozen=True)
class Fastq:
    gsm: str
    title: str
    run: str
    mate: int
    filename: str
    size: int
    digest: str
    reads: int


def files_from_manifest(manifest):
    files = []
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run = row["run_accession"]
            urls = row["fastq_ftp"].split(";")
            sizes = row["fastq_bytes"].split(";")
            hashes = row["fastq_md5"].split(";")
            if row["library_layout"] != "PAIRED" or [len(urls), len(sizes), len(hashes)] != [2, 2, 2]:
                raise ValueError(f"Expected two mates with sizes and MD5 values for {run}")
            for mate, (url, size, digest) in enumerate(zip(urls, sizes, hashes), 1):
                name = Path(url).name
                if name != f"{run}_{mate}.fastq.gz" or not re.fullmatch("[0-9a-f]{32}", digest):
                    raise ValueError(f"Invalid FASTQ manifest entry for {run}, mate {mate}")
                files.append(Fastq(row["geo_accession"], row["geo_title"], run, mate, name,
                                   int(size), digest, int(row["read_count"])))
    if len(files) != 24 or len({f.filename for f in files}) != 24 or len({f.gsm for f in files}) != 12:
        raise ValueError("GSE316624 needs 12 unique paired libraries and 24 files")
    return files


def md5sum(path):
    result = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def extract_metrics(path, fq):
    with ZipFile(path) as archive:
        reports = [n for n in archive.namelist() if n.endswith("/fastqc_data.txt")]
        if len(reports) != 1:
            raise ValueError(f"Unexpected FastQC ZIP contents for {fq.filename}")
        report = archive.read(reports[0]).decode().splitlines()
        status_lines = archive.read(reports[0].replace("fastqc_data.txt", "summary.txt")).decode().splitlines()
    if report[0].strip() != "##FastQC\t0.12.1":
        raise ValueError(f"Unexpected FastQC version inside {path}")
    start = next(i for i, line in enumerate(report) if line.startswith(">>Basic Statistics\t")) + 1
    end = report.index(">>END_MODULE", start)
    stats = dict(line.split("\t", 1) for line in report[start:end] if not line.startswith("#"))
    if stats["Filename"] != fq.filename or int(stats["Total Sequences"]) != fq.reads:
        raise ValueError(f"FastQC name or full sequence count disagrees with ENA for {fq.filename}: {stats}")
    modules = []
    for line in status_lines:
        status, name, filename = line.split("\t")
        if filename != fq.filename or status not in {"PASS", "WARN", "FAIL"}:
            raise ValueError(f"Unexpected module outcome for {fq.filename}: {line}")
        modules.append({"FASTQ": filename, "module": name, "status": status})
    return stats, modules


def check_file(fq, inputs, output, executable, deadline):
    path = inputs / fq.filename
    while not path.is_file() and time.monotonic() < deadline:
        time.sleep(3)
    if not path.is_file():
        raise FileNotFoundError(path)
    if path.stat().st_size != fq.size:
        raise ValueError(f"Compressed byte count disagrees with ENA for {path}")
    digest = md5sum(path)
    if digest != fq.digest:
        raise ValueError(f"MD5 disagrees with ENA for {path}")
    prefix = fq.filename.removesuffix(".fastq.gz") + "_fastqc"
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        subprocess.run([executable, "--noextract", "--outdir", tmp, str(path)], check=True)
        stats, modules = extract_metrics(Path(tmp) / (prefix + ".zip"), fq)
        for suffix in (".html", ".zip"):
            os.replace(Path(tmp) / (prefix + suffix), output / (prefix + suffix))
    row = {"GSM": fq.gsm, "sample": fq.title, "SRR": fq.run, "mate": fq.mate,
           "FASTQ": fq.filename, "compressed_bytes": fq.size, "ENA_MD5": fq.digest,
           "observed_MD5": digest, "ENA_read_count": fq.reads, "FastQC_total_sequences": stats["Total Sequences"],
           "FastQC_sequence_length": stats["Sequence length"], "FastQC_percent_GC": stats["%GC"],
           "FastQC_version": "0.12.1"}
    print(f"Verified {fq.filename}: {fq.reads:,} sequences, MD5 {digest}", flush=True)
    return row, modules


def write_tsv(path, rows):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False, newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(handle.name, path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path, help="GEO_ENA_runs.tsv from fetch_GSE316624.py")
    p.add_argument("inputs", type=Path, help="Directory of fully downloaded, ENA-named paired FASTQs")
    p.add_argument("output", type=Path, help="Destination directory for HTML, ZIP, and TSV reports")
    p.add_argument("--fastqc", default="fastqc", help="Path to the FastQC 0.12.1 executable")
    p.add_argument("--jobs", type=int, default=2, help="Number of FASTQ files analyzed concurrently")
    p.add_argument("--wait-for-downloads", type=int, default=0,
                   help="Seconds to wait for independently downloaded files (atomic rename on completion)")
    args = p.parse_args()
    if args.jobs < 1 or args.wait_for_downloads < 0:
        p.error("--jobs must be positive and --wait-for-downloads must be nonnegative")
    executable = shutil.which(args.fastqc)
    if not executable:
        p.error(f"FastQC executable cannot be located: {args.fastqc}")
    version = subprocess.check_output([executable, "--version"], text=True).strip()
    if version != "FastQC v0.12.1":
        p.error(f"Expected FastQC v0.12.1, received {version}")
    files = files_from_manifest(args.manifest)
    args.output.mkdir(parents=True, exist_ok=True)
    deadline = time.monotonic() + args.wait_for_downloads
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(check_file, fq, args.inputs.resolve(), args.output.resolve(), executable, deadline)
                 for fq in files]
        checks = [task.result() for task in tasks]
    write_tsv(args.output / "fastq_checks.tsv", [row for row, _ in checks])
    write_tsv(args.output / "fastqc_modules.tsv", [module for _, modules in checks for module in modules])


if __name__ == "__main__":
    main()
