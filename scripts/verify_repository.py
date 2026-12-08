#!/usr/bin/env python3
"""Verify the public code without private data / 不读取私有数据的公开代码检查。"""
import ast
import csv
import hashlib
import json
import re
from pathlib import Path

from refresh_manifest import ROOT, TARGET, package_files


def main():
    files = {p.relative_to(ROOT).as_posix(): p for p in package_files()}
    with TARGET.open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len(rows) == len({r['relative_path'] for r in rows}), 'Duplicate manifest entries'
    expected = {r['relative_path']: r for r in rows}
    assert set(files) == set(expected), 'File inventory differs from FILE_MANIFEST.tsv'
    prohibited = {'Source_data', 'Matched_figures', 'Reference', 'Reconstructed_figures'}
    allowed_suffixes = {'.r', '.py', '.sh', '.md', '.tsv'}
    patterns = [re.compile(r'(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,})'),
                re.compile(r'BEGIN (?:OPENSSH |RSA |EC )?PRIVATE KEY')]
    for name, path in files.items():
        row = expected[name]
        assert path.stat().st_size == int(row['bytes']), 'Size mismatch: ' + name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row['sha256'], 'Hash mismatch: ' + name
        assert not path.is_symlink(), 'No symlinks in the public package: ' + name
        assert not prohibited.intersection(path.relative_to(ROOT).parts), 'Private directory: ' + name
        assert (path.suffix.lower() in allowed_suffixes or name in {'.gitignore', 'scripts/panels.json', 'Figure_4E_巨噬细胞M1_M2评分/Code/biomart_query.xml'}), 'Unapproved file type: ' + name
        assert path.stat().st_size < 100_000, 'Unexpectedly large public text file: ' + name
        content = path.read_text(encoding='utf-8')
        assert not any(pattern.search(content) for pattern in patterns), 'Credential pattern: ' + name
        if path.suffix == '.py':
            ast.parse(content, filename=name)
    panels = json.loads((ROOT / 'scripts/panels.json').read_text(encoding='utf-8'))
    assert len(panels) == 18 and len({p['panel'] for p in panels}) == 18
    assert {p['panel'] for p in panels if p['kind'] == 'panel_docs'} == {'Figure_4B', 'Figure_4E', 'Figure_4F', 'Figure_5G', 'Figure_5H'}
    for panel in panels:
        directory = ROOT / panel['directory']
        assert (directory / 'README.md').is_file()
        assert panel['kind'] in {'r', 'cellchat', 'velocity', 'panel_docs'}
        entry = ('Replot_from_source.R' if panel['kind'] == 'r' else
                 'Recovery_replot_from_aggregate_networks.R' if panel['kind'] == 'cellchat' else
                 'replot_velocity_from_source.py' if panel['kind'] == 'velocity' else 'README.md')
        assert (directory / 'Code' / entry).is_file(), panel['panel']
        assert bool(panel['required_source_files']) == (panel['kind'] != 'panel_docs')
    with (ROOT / 'CODE_PROVENANCE.tsv').open(encoding='utf-8', newline='') as handle:
        provenance = list(csv.DictReader(handle, delimiter='\t'))
    code_files = {name for name, p in files.items()
                  if p.suffix.lower() in {'.r', '.py', '.sh'}}
    assert len(provenance) == len(code_files)
    assert {r['relative_path'] for r in provenance} == code_files
    for row in provenance:
        assert expected[row['relative_path']]['sha256'] == row['public_sha256']
    print(f'PASS: {len(files)} public files; 18 panels; code integrity and data exclusion verified.')
    print('通过：文件清单、代码哈希和面板配置检查。')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
