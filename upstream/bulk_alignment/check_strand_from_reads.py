#!/usr/bin/env python3
"""Select a fixed random subset of paired raw reads and test counting orientation.

从双端原始读取固定随机抽取同一批片段，进行无链向先验的比对和计数检查。
"""
import argparse
import csv
import gzip
import os
from pathlib import Path
import random
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('r1', type=Path)
parser.add_argument('r2', type=Path)
parser.add_argument('reference', type=Path)
parser.add_argument('out', type=Path)
parser.add_argument('--pairs', type=int, default=50000)
parser.add_argument('--seed', type=int, default=42)
a = parser.parse_args()
if a.pairs < 1:
    parser.error('Sample size must be positive')
a.out.mkdir(parents=True, exist_ok=False)
# Reservoir sampling is uniform over all input pairs regardless of read order.
rng = random.Random(a.seed)
sample = []
total = 0
with gzip.open(a.r1, 'rb') as r1, gzip.open(a.r2, 'rb') as r2:
    while True:
        h1, h2 = r1.readline(), r2.readline()
        if not h1 and not h2:
            break
        reads = [(h, r.readline(), r.readline(), r.readline()) for h, r in ((h1, r1), (h2, r2))]
        if any(not h.startswith(b'@') or not sep.startswith(b'+') or len(seq.strip()) != len(qual.strip())
               for h, seq, sep, qual in reads):
            raise ValueError('Malformed or incomplete FASTQ pair')
        # ENA uses plain read names or /1, /2 mate suffixes.
        names = [read[0].split()[0] for read in reads]
        if names[0] != names[1] and not (names[0].endswith(b'/1') and names[1] == names[0][:-2] + b'/2'):
            raise ValueError('Mismatched mate identifiers')
        total += 1
        if total <= a.pairs:
            sample.append(reads)
        else:
            i = rng.randrange(total)
            if i < a.pairs:
                sample[i] = reads
if len(sample) != a.pairs:
    raise ValueError('Requested more pairs than present')
mates = [a.out / f'sample_R{i}.fq.gz' for i in (1, 2)]
trimmed = [a.out / f'trimmed_R{i}.fq.gz' for i in (1, 2)]
for i, path in enumerate(mates):
    with gzip.open(path, 'wb') as out:
        for reads in sample:
            out.writelines(reads[i])
with (a.out / 'fastp.log').open('wb') as log:
    subprocess.run(['fastp', '-i', mates[0], '-I', mates[1], '-o', trimmed[0], '-O', trimmed[1],
                    '-q', '15', '-u', '40', '-l', '25', '-w', '2', '-j', a.out/'fastp.json',
                    '-h', a.out/'fastp.html'], stderr=log, check=True)
sam, bam = a.out / 'unstranded.sam', a.out / 'unstranded.bam'
with (a.out / 'hisat2.log').open('wb') as log:
    subprocess.run(['hisat2', '-p', '2', '-x', a.reference/'genome',
                    '-1', trimmed[0], '-2', trimmed[1], '--no-mixed', '--no-discordant',
                    '--known-splicesite-infile', a.reference/'splice_sites.tsv', '-S', sam],
                   stderr=log, check=True)
samtools = os.getenv('SAMTOOLS_BIN', 'samtools')
subprocess.run([samtools, 'view', '-b', '-o', bam, sam], check=True)
subprocess.run([samtools, 'quickcheck', '-v', bam], check=True)
with (a.out / 'strand_summary.tsv').open('w', newline='') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['raw_pairs_in_library', 'sampled_pairs', 'seed', 'strand', 'assigned_fragments'])
    for mode in (0, 1, 2):
        counts = a.out / f'strand_{mode}.tsv'
        with (a.out / f'strand_{mode}.log').open('wb') as log:
            subprocess.run(['featureCounts', '-T', '2', '-p', '--countReadPairs', '-s', str(mode),
                            '-t', 'exon', '-g', 'gene_id', '-a', a.reference/'annotation.gtf',
                            '-o', counts, bam], stdout=log, stderr=subprocess.STDOUT, check=True)
        with Path(str(counts) + '.summary').open() as file:
            assigned = next(int(r[1]) for r in csv.reader(file, delimiter='\t') if r[0] == 'Assigned')
        writer.writerow([total, len(sample), a.seed, mode, assigned])
