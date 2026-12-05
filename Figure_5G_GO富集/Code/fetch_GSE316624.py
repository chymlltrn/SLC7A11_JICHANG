"""Download the two public bulk inputs and optionally link their samples to ENA runs."""
import argparse
import csv
import gzip
import hashlib
import io
import os
import re
import shutil
import tempfile
from pathlib import Path
from urllib.request import urlopen


GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE316nnn/GSE316624"
FILES = {
    "matrix/GSE316624_series_matrix.txt.gz":
        "75da729ccd579e08b9a90910cfdfc74fe8dd9a6e90ce585db8ffcd60819c4cdb",
    "suppl/GSE316624_transcripts_fpkm.txt.gz":
        "50502e4c1875b9e5436e9dcba824b71d403fb67ed76bd894b4edcc9fc811609f",
}
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?"
       "accession=PRJNA1403489&result=read_run&format=tsv&fields="
       "run_accession,experiment_accession,sample_accession,sample_title,"
       "fastq_ftp,fastq_md5,fastq_bytes,read_count,library_layout")


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def fetch_inputs(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for resource, expected in FILES.items():
        target = folder / Path(resource).name
        if target.exists():
            if sha256(target) != expected:
                raise ValueError(f"Existing file differs from the audited GEO input: {target}")
        else:
            with tempfile.NamedTemporaryFile(dir=folder, delete=False) as tmp:
                temporary = Path(tmp.name)
            try:
                with urlopen(f"{GEO}/{resource}", timeout=180) as remote, temporary.open("wb") as out:
                    shutil.copyfileobj(remote, out)
                if sha256(temporary) != expected:
                    raise ValueError(f"Downloaded GEO input has an unexpected SHA-256: {target.name}")
                os.replace(temporary, target)
            finally:
                temporary.unlink(missing_ok=True)
        print(f"{expected}  {target.name}")


def record_runs(folder, destination):
    matrix = folder / "GSE316624_series_matrix.txt.gz"
    with gzip.open(matrix, "rt", newline="") as stream:
        metadata = [row for row in csv.reader(stream, delimiter="\t") if row]

    def values(key, prefix=""):
        rows = [row[1:] for row in metadata if row[0] == key and
                len(row) > 1 and all(value.startswith(prefix) for value in row[1:])]
        if len(rows) != 1 or len(rows[0]) != 12:
            raise ValueError(f"Ambiguous GEO metadata row: {key} {prefix}")
        return rows[0]

    gsm = values("!Sample_geo_accession")
    titles = values("!Sample_title")
    srx = [v.rsplit("=", 1)[-1] for v in values("!Sample_relation", "SRA: ")]
    biosamples = [v.rsplit("/", 1)[-1] for v in values("!Sample_relation", "BioSample: ")]
    with urlopen(ENA, timeout=90) as remote:
        runs = list(csv.DictReader(io.StringIO(remote.read().decode()), delimiter="\t"))
    by_experiment = {row["experiment_accession"]: row for row in runs}
    if len(runs) != 12 or len(set(srx)) != 12 or set(by_experiment) != set(srx):
        raise ValueError("The public ENA run roster differs from the 12 GEO experiments")
    result = []
    for geo, title, experiment, biosample in zip(gsm, titles, srx, biosamples):
        row = by_experiment[experiment]
        if (row["sample_accession"] != biosample or
                row["sample_title"].replace("-", "_") != title.replace("-", "_") or
                row["library_layout"] != "PAIRED"):
            raise ValueError(f"Sample or library mismatch for {geo}")
        links = row["fastq_ftp"].split(";")
        digests = row["fastq_md5"].split(";")
        sizes = row["fastq_bytes"].split(";")
        if (len(links) != 2 or len(set(links)) != 2 or len(digests) != 2 or len(sizes) != 2
                or not all(re.fullmatch(r"[0-9a-f]{32}", d) for d in digests)
                or not all(int(n) > 0 for n in sizes)):
            raise ValueError(f"Incomplete paired FASTQ metadata for {geo}")
        result.append({"geo_accession": geo, "geo_title": title, **row})
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=destination.parent, newline="",
                                     encoding="utf-8", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with temporary.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(result[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(result)
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"Matched 12 GEO samples to 12 paired-end ENA runs: {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path,
                        default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--run-manifest", type=Path,
                        help="Also export the public GEO/ENA sample crosswalk and FASTQ metadata.")
    args = parser.parse_args()
    fetch_inputs(args.data_dir)
    if args.run_manifest:
        record_runs(args.data_dir, args.run_manifest)
