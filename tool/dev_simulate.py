#!/usr/bin/env python3
"""Optional development-only simulator. Never called by run.sh.

Reads only the reference directory explicitly supplied by the developer and
writes all generated reads and truth into the requested output directory.
"""
import argparse
import gzip
import json
import math
import random
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--refs', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
parser.add_argument('--tech', choices=['illumina', 'hifi', 'ont'], required=True)
parser.add_argument('--coverage', type=float, default=12)
parser.add_argument('--span', type=int, default=0)
parser.add_argument('--max-genomes', type=int, default=0)
parser.add_argument('--longest-only', action='store_true')
parser.add_argument('--seed', type=int, default=24601)
parser.add_argument('--insert', type=int, default=300)
args = parser.parse_args()
rng = random.Random(args.seed)
args.out.mkdir(parents=True, exist_ok=True)
truth = args.out / 'refs'
truth.mkdir(exist_ok=True)
files = sorted(args.refs.glob('*.fna'))
if args.max_genomes:
    files = files[:args.max_genomes]


def fasta(path):
    records = []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            records.append([line[1:], []])
        elif line.strip():
            records[-1][1].append(line.strip().upper())
    return [(name, ''.join(parts)) for name, parts in records]


def revcomp(s):
    return s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


rates = {'illumina': (.001, 0., 0.),
         'hifi': (.003, .0003, .0003),
         'ont': (.018, .01, .01)}
sub, deletion, insertion = rates[args.tech]
rate = sub + deletion + insertion
log_survival = math.log1p(-rate)


def mutate(s):
    chunks = []
    last = 0
    p = -1
    while True:
        p += int(math.log1p(-rng.random()) / log_survival) + 1
        if p >= len(s):
            break
        chunks.append(s[last:p])
        kind = rng.random() * rate
        if kind < sub:
            chunks.append(rng.choice([x for x in 'ACGT' if x != s[p]]))
        elif kind >= sub + deletion:
            chunks.append(rng.choice('ACGT') + s[p])
        last = p + 1
    chunks.append(s[last:])
    return ''.join(chunks)


paths = [args.out / 'reads_1.fastq.gz', args.out / 'reads_2.fastq.gz'] if args.tech == 'illumina' else [args.out / 'reads.fastq.gz']
handles = [gzip.open(p, 'wt', compresslevel=1) for p in paths]
segments = []
count = bases = ref_bases = 0
for path in files:
    records = fasta(path)
    if args.longest_only:
        records = [max(records, key=lambda r: len(r[1]))]
    for index, (_, sequence) in enumerate(records):
        if args.span:
            sequence = sequence[:args.span]
        if len(sequence) < 500:
            continue
        name = f'{path.stem}_{index}'
        (truth / f'{name}.fna').write_text(f'>{name}\n{sequence}\n')
        ref_bases += len(sequence)
        average = 300 if args.tech == 'illumina' else min(15000, len(sequence))
        reads = max(1, math.ceil(args.coverage * len(sequence) / average))
        segments.append({'name': name, 'length': len(sequence), 'fragments': reads})
        for _ in range(reads):
            if args.tech == 'illumina':
                length = min(len(sequence), max(150, int(rng.gauss(args.insert, 40))))
                start = rng.randrange(len(sequence) - length + 1)
                fragment = sequence[start:start + length]
                outputs = [mutate(fragment[:150]), mutate(revcomp(fragment[-150:]))]
            else:
                length = min(len(sequence), rng.randrange(10000, 20001))
                start = rng.randrange(len(sequence) - length + 1)
                fragment = mutate(sequence[start:start + length])
                if rng.randrange(2):
                    fragment = revcomp(fragment)
                outputs = [fragment]
            for mate, s in enumerate(outputs):
                handles[mate].write(f'@development_{count}/{mate + 1}\n{s}\n+\n' + ('D' * len(s)) + '\n')
                bases += len(s)
            count += 1
for handle in handles:
    handle.close()
(args.out / 'manifest.tsv').write_text('sample\ttech\tfiles\n' + f'development\t{args.tech}\t' + ','.join(p.name for p in paths) + '\n')
metadata = {'source': str(args.refs), 'technology': args.tech, 'seed': args.seed,
            'coverage_requested': args.coverage, 'reference_bases': ref_bases,
            'read_bases': bases, 'fragments': count, 'segments': segments,
            'error_probabilities': {'substitution': sub, 'deletion': deletion, 'insertion': insertion},
            'quality': 'constant Phred 35; independent of injected errors',
            'note': 'Derived development diagnostic; not a supplied native long-read benchmark.'}
(args.out / 'simulation.json').write_text(json.dumps(metadata, indent=2) + '\n')
print(json.dumps({key: metadata[key] for key in ['technology', 'reference_bases', 'read_bases', 'fragments']}))
