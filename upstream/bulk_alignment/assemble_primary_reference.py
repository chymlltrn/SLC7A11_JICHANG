"""Rebuild GRCh38 primary contigs with GENCODE names, order and sequence MD5s.

从本地 FASTA 和 GENCODE 主组装镜像重建全部参考序列，并逐条验证。
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('assembly_report', type=Path)
p.add_argument('gencode_dict', type=Path)
p.add_argument('gencode_fai', type=Path)
p.add_argument('output_dir', type=Path)
p.add_argument('--local-fasta', type=Path, action='append', default=[])
p.add_argument('--threads', type=int, default=6)
args = p.parse_args()
root = args.output_dir
cache = root / 'verified_gencode_contigs'
cache.mkdir(parents=True, exist_ok=True)
aliases = {}
for line in args.assembly_report.read_text().splitlines():
    if line.startswith('#'):
        continue
    f = line.split('\t')
    if f[7] in ('Primary Assembly', 'non-nuclear'):
        name = f[9] if f[1] == 'assembled-molecule' else f[4]
        for accession in (f[4], f[6], f[9], name):
            if accession != 'na':
                aliases[accession] = name
dictionary = {}
for line in args.gencode_dict.read_text().splitlines():
    if line.startswith('@SQ\t'):
        fields = dict(v.split(':', 1) for v in line.split('\t')[1:])
        dictionary[fields['SN']] = (int(fields['LN']), fields['M5'].lower())
assert set(dictionary) == set(aliases.values()) and len(dictionary) == 194
assert sum(length for length, _ in dictionary.values()) == 3099750718
fai = {}
for line in args.gencode_fai.read_text().splitlines():
    n, *numbers = line.split('\t')
    fai[n] = tuple(map(int, numbers[:4]))
assert list(fai) == list(dictionary)
assert all(fai[n][0] == dictionary[n][0] for n in fai)

def ingest(file):
    target, dst = None, None
    def end():
        if dst is not None:
            dst.close()
            if (size, digest.hexdigest()) == dictionary[target]:
                temp.replace(cache / (target + '.fa'))
            else:
                temp.unlink()
    with file.open('rb') as src:
        for line in src:
            if line.startswith(b'>'):
                end()
                target = aliases.get(line[1:].split(None, 1)[0].decode())
                dst = None
                if target and not (cache / (target + '.fa')).exists():
                    temp = cache / (target + '.tmp')
                    dst = temp.open('wb')
                    dst.write(('>' + target + '\n').encode())
                    size, digest = 0, hashlib.md5()
            elif dst is not None:
                bases = line.strip().upper()
                dst.write(bases + b'\n')
                size += len(bases)
                digest.update(bases)
        end()
    print('Total validated contigs after', file, len(list(cache.glob('*.fa'))), flush=True)

for file in args.local_fasta:
    ingest(file)

def fetch(name):
    if (cache / (name + '.fa')).exists():
        return
    length, offset, line_bases, line_bytes = fai[name]
    end = offset + ((length - 1) // line_bases) * line_bytes + (length - 1) % line_bases
    url = 'https://storage.googleapis.com/reusedata/reference_genome/GRCh38.primary_assembly.genome.fa'
    raw = cache / (name + '.range')
    subprocess.run(['curl', '-fsSL', '--retry', '4', '--connect-timeout', '10',
                    '-r', f'{offset}-{end}', url, '-o', str(raw)], check=True)
    if raw.stat().st_size != end - offset + 1:
        raise ValueError(f'Incorrect byte range received for {name}')
    temp = cache / (name + '.tmp')
    digest, size = hashlib.md5(), 0
    with raw.open('rb') as src, temp.open('wb') as out:
        out.write(('>' + name + '\n').encode())
        for line in src:
            bases = line.strip().upper()
            size += len(bases)
            digest.update(bases)
            out.write(bases + b'\n')
    if (size, digest.hexdigest()) != dictionary[name]:
        raise ValueError(f'Sequence verification failed for {name}')
    temp.replace(cache / (name + '.fa'))
    raw.unlink()

with ThreadPoolExecutor(args.threads) as pool:
    list(pool.map(fetch, fai))
temp = root / 'genome.fa.tmp'
with temp.open('wb') as out:
    for name in fai:
        with (cache / (name + '.fa')).open('rb') as src:
            header = src.readline()
            if header.strip() != ('>' + name).encode():
                raise ValueError(f'Incorrect cached sequence identifier for {name}')
            out.write(header)
            length, checksum = 0, hashlib.md5()
            for line in src:
                bases = line.strip().upper()
                length += len(bases)
                checksum.update(bases)
                out.write(bases + b'\n')
            if (length, checksum.hexdigest()) != dictionary[name]:
                raise ValueError(f'Incorrect cached sequence content for {name}')
temp.replace(root / 'genome.fa')
with (root / 'genome.contigs.tsv').open('w') as tab:
    tab.write('gencode_contig\tlength\tsequence_MD5\n')
    for n in fai:
        tab.write(f'{n}\t{dictionary[n][0]}\t{dictionary[n][1]}\n')
print('Validated all 194 GENCODE primary sequences (3,099,750,718 bases).', flush=True)
