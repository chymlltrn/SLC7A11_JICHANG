#!/usr/bin/env python3
"""Check file hashes and panel entry points. / 检查文件哈希和子图入口。"""
import ast
import csv
import hashlib
import json
import re
from pathlib import Path

from plot_figures import ENTRY_POINTS
from refresh_manifest import ROOT, TARGET, package_files


def main():
    files = {p.relative_to(ROOT).as_posix(): p for p in package_files()}
    with TARGET.open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len(rows) == len({r['relative_path'] for r in rows}), 'Duplicate manifest entries'
    expected = {r['relative_path']: r for r in rows}
    assert set(files) == set(expected), 'File inventory differs from FILE_MANIFEST.tsv'
    prohibited = {'Source_data', 'Matched_figures', 'Reference', 'plots'}
    allowed_suffixes = {'.r', '.py', '.sh', '.md', '.tsv'}
    patterns = [re.compile(r'(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})'),
                re.compile(r'BEGIN (?:OPENSSH |RSA |EC )?PRIVATE KEY')]
    for name, path in files.items():
        row = expected[name]
        assert path.stat().st_size == int(row['bytes']), 'Size mismatch: ' + name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row['sha256'], 'Hash mismatch: ' + name
        assert not path.is_symlink(), 'No symlinks in the public package: ' + name
        assert not any(part in prohibited or part.endswith('_figures') for part in path.relative_to(ROOT).parts), 'Unexpected data directory: ' + name
        assert (path.suffix.lower() in allowed_suffixes or name in {'.gitignore', 'scripts/panels.json', 'Figure_4E_巨噬细胞M1_M2评分/Code/biomart_query.xml'}), 'Unapproved file type: ' + name
        assert path.stat().st_size < 100_000, 'Unexpectedly large public text file: ' + name
        content = path.read_text(encoding='utf-8')
        assert not any(pattern.search(content) for pattern in patterns), 'Credential pattern: ' + name
        if path.suffix == '.py':
            ast.parse(content, filename=name)
    panels = json.loads((ROOT / 'scripts/panels.json').read_text(encoding='utf-8'))
    assert len(panels) == 18 and len({p['panel'] for p in panels}) == 18
    for panel in panels:
        directory = ROOT / panel['directory']
        assert (directory / 'README.md').is_file()
        entry = ENTRY_POINTS[panel['kind']]
        assert (directory / 'Code' / entry).is_file(), panel['panel']
        inputs = [Path(name) for name in panel['required_source_files']]
        assert inputs and len(set(inputs)) == len(inputs)
        assert all(not path.is_absolute() and '..' not in path.parts for path in inputs)
        if panel['kind'] == 'scores':
            assert len({path.parent for path in inputs}) == 1
            assert {path.name for path in inputs} == {'per_cell.csv.gz', 'sample_medians.tsv', 'results.tsv'}
        if panel['kind'] == 'table':
            versions = panel.get('versions', [])
            assert len(set(versions)) == len(versions)
            assert len(inputs) == (len(versions) if versions else 1)
    print(f'PASS: {len(files)} public files; 18 panels; code integrity and data exclusion verified.')
    print('通过：文件清单、代码哈希和面板配置检查。')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
