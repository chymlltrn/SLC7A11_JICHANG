#!/usr/bin/env python3
"""Record the distributable files after intentional edits to this repository."""
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / 'FILE_MANIFEST.tsv'


def package_files():
    if (ROOT / '.git').exists():
        listed = subprocess.check_output(
            ['git', 'ls-files', '--cached', '--others', '--exclude-standard', '-z'], cwd=ROOT)
        paths = [ROOT / name for name in listed.decode('utf-8').split('\0') if name]
    else:
        # A GitHub source ZIP lacks .git. Limit this fallback to package files.
        ignored = {'.git', '.omx', '__pycache__', 'validation_outputs', 'data', 'output'}
        paths = [p for p in ROOT.rglob('*') if not ignored.intersection(p.relative_to(ROOT).parts)]
    for path in sorted(set(paths)):
        if path.is_file() and path != TARGET and path.name != '.DS_Store':
            yield path


def main():
    with TARGET.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['relative_path', 'bytes', 'sha256'])
        for path in package_files():
            writer.writerow([path.relative_to(ROOT).as_posix(), path.stat().st_size,
                             hashlib.sha256(path.read_bytes()).hexdigest()])
    print('Recorded', TARGET)


if __name__ == '__main__':
    main()
