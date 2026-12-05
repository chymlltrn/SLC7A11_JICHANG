#!/usr/bin/env python3
"""Fetch the GSE316624 ENA FASTQs in resumable ranges and verify complete-file MD5 values."""
import argparse
from concurrent.futures import as_completed, ThreadPoolExecutor
import csv
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
from urllib.request import getproxies
import re
import shutil
import subprocess
import time


@dataclass(frozen=True)
class Download:
    url: str
    size: int
    md5: str
    path: Path


def digest(path):
    md = hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            md.update(block)
    return md.hexdigest()


def fetch_part(item, number, segment, curl_environment):
    start = number * segment
    end = min(start + segment, item.size) - 1
    part = item.path.parent / ".parts" / item.path.name / f"{number:05d}"
    size = end - start + 1
    if item.path.is_file() or (part.is_file() and part.stat().st_size == size):
        return 0
    part.parent.mkdir(exist_ok=True, parents=True)
    tmp = part.with_suffix(".partial")
    expected_header = f"content-range: bytes {start}-{end}/{item.size}"
    for attempt in range(20):
        if item.path.is_file() or (part.is_file() and part.stat().st_size == size):
            return 0
        response = subprocess.run(
            ["curl", "--silent", "--show-error", "--fail", "--location", "--max-time", "240",
             "--connect-timeout", "20", "--range", f"{start}-{end}", "--max-filesize", str(size),
             "--dump-header", "-", "--output", str(tmp), item.url],
            capture_output=True, text=True, env=curl_environment)
        headers = [line.strip().lower() for line in response.stdout.splitlines()]
        if response.returncode == 0 and expected_header in headers and tmp.is_file() and tmp.stat().st_size == size:
            os.replace(tmp, part)
            return size
        if item.path.is_file() or (part.is_file() and part.stat().st_size == size):
            return 0
        time.sleep(min(12, 2 + attempt))
    raise OSError(f"Unable to retrieve byte range {start}-{end} from {item.url}: {response.stderr}")


def assemble(item, segment):
    part_dir = item.path.parent / ".parts" / item.path.name
    tmp = item.path.with_name("." + item.path.name + ".assembling")
    md = hashlib.md5()
    with tmp.open("wb") as stream:
        for start in range(0, item.size, segment):
            with (part_dir / f"{start // segment:05d}").open("rb") as part:
                for block in iter(lambda: part.read(4 << 20), b""):
                    stream.write(block)
                    md.update(block)
    if tmp.stat().st_size != item.size or md.hexdigest() != item.md5:
        raise ValueError(f"Original bytes or MD5 differ from ENA: {item.path.name}")
    os.replace(tmp, item.path)
    shutil.rmtree(part_dir)
    print(time.strftime("%F %T"), "MD5-verified", item.path.name, flush=True)


def read_manifest(path, output):
    files = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            urls = row["fastq_ftp"].split(";")
            sizes = row["fastq_bytes"].split(";")
            hashes = row["fastq_md5"].split(";")
            if len(urls) != 2 or len(sizes) != 2 or len(hashes) != 2:
                raise ValueError(f"Two mate files are required for {row['run_accession']}")
            for mate, (url, size, md5) in enumerate(zip(urls, sizes, hashes), 1):
                name = Path(url).name
                if name != f"{row['run_accession']}_{mate}.fastq.gz" or not re.fullmatch("[0-9a-f]{32}", md5):
                    raise ValueError(f"Unexpected file metadata for {url}")
                files.append(Download("https://" + url, int(size), md5, output / name))
    if len(files) != 24 or len(set(f.path for f in files)) != 24:
        raise ValueError("Expected 24 paired-end FASTQ files from 12 libraries")
    return files


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("--workers", type=int, default=8, help="Number of parallel curl requests")
    args = p.parse_args()
    if args.workers < 1 or shutil.which("curl") is None:
        p.error("Provide a positive worker count and install curl")
    args.destination.mkdir(exist_ok=True, parents=True)
    files = read_manifest(args.manifest, args.destination)
    segment = 8 << 20
    curl_environment = os.environ.copy()
    for scheme, proxy in getproxies().items():
        if scheme in {"http", "https"}:
            curl_environment.setdefault(scheme + "_proxy", proxy)
    errors = []
    pending = {}
    futures = {}
    completed = []
    downloaded = 0
    started = last = time.monotonic()
    with ThreadPoolExecutor(args.workers) as pool, ThreadPoolExecutor(2) as assembly:
        for item in files:
            if item.path.exists():
                if item.path.stat().st_size != item.size or digest(item.path) != item.md5:
                    raise ValueError(f"Existing FASTQ differs from ENA: {item.path}")
                continue
            ranges = range((item.size + segment - 1) // segment)
            pending[item] = len(ranges)
            for i in ranges:
                futures[pool.submit(fetch_part, item, i, segment, curl_environment)] = item
        print(time.strftime("%F %T"), len(futures), "requests including existing ranges", flush=True)
        for task in as_completed(futures):
            item = futures[task]
            try:
                downloaded += task.result()
            except OSError as err:
                errors.append((item.path, str(err)))
                print("Download error:", err, flush=True)
                continue
            pending[item] -= 1
            if pending[item] == 0:
                completed.append(assembly.submit(assemble, item, segment))
            now = time.monotonic()
            if now - last >= 30:
                print(time.strftime("%F %T"), f"received {downloaded/2**30:.2f} GiB",
                      f"({downloaded/2**20/(now-started):.2f} MiB/s)", flush=True)
                last = now
        for result in completed:
            result.result()
    if errors:
        raise OSError(f"{len(errors)} ranges still require download. Rerun using the same directory. First error: {errors[0][1]}")
    print("All FASTQs verified against full-file ENA MD5 values.", flush=True)


if __name__ == "__main__":
    main()
