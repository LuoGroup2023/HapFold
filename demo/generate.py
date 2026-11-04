#!/usr/bin/env python3
"""Regenerate the small matched synthetic ONT and Hi-C dataset (seed 104729)."""

import gzip
import random
from pathlib import Path


def write_gzip(path, text):
    with open(path, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as packed:
            packed.write(text.encode('ascii'))


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def main():
    rng = random.Random(104729)
    root = Path(__file__).resolve().parent
    chromosomes = []
    for chrom in range(1, 2):
        maternal = ''.join(rng.choices('ACGT', k=48000))
        paternal = ''.join(rng.choice(''.join(b for b in 'ACGT' if b != base))
                           if (8000 <= index < 16000 or 32000 <= index < 40000)
                           and rng.random() < 0.03 else base
                           for index, base in enumerate(maternal))
        chromosomes.extend([(f'chr{chrom}_MATERNAL', maternal),
                            (f'chr{chrom}_PATERNAL', paternal)])
    write_gzip(root / 'reference.fa.gz', ''.join(
        f'>{name}\n{sequence}\n' for name, sequence in chromosomes))
    (root / 'genome_info.txt').write_text(''.join(
        f'{name} (total length: {len(sequence)} bp)\n' for name, sequence in chromosomes))
    ont = []
    for name, sequence in chromosomes:
        starts = [(0, 8000), (len(sequence) - 8000, 8000)] * 4
        while sum(length for _, length in starts) < len(sequence) * 30:
            length = rng.randint(6000, 10000)
            starts.append((rng.randrange(len(sequence) - length + 1), length))
        for index, (start, length) in enumerate(starts):
            read = []
            for base in sequence[start:start + length]:
                draw = rng.random()
                if draw < 0.001:
                    continue
                if draw < 0.004:
                    base = rng.choice(''.join(b for b in 'ACGT' if b != base))
                read.append(base)
                if rng.random() < 0.001:
                    read.append(rng.choice('ACGT'))
            read = ''.join(read)
            if rng.random() < 0.5:
                read = reverse_complement(read)
            ont.append(f'@ont_{name}_{index}\n{read}\n+\n' + 'I' * len(read) + '\n')
    write_gzip(root / 'ont.fastq.gz', ''.join(ont))
    pairs = [[], []]
    for index in range(1000):
        _, sequence = rng.choice(chromosomes)
        left = rng.randrange(len(sequence) - 150)
        right = rng.randrange(len(sequence) - 150)
        reads = [sequence[left:left + 150], reverse_complement(sequence[right:right + 150])]
        for mate, read in enumerate(reads):
            pairs[mate].append(f'@hic_{index}/{mate + 1}\n{read}\n+\n' + 'I' * 150 + '\n')
    for mate in range(2):
        write_gzip(root / f'hic.R{mate + 1}.fastq.gz', ''.join(pairs[mate]))
    size = sum(p.stat().st_size for p in root.rglob('*') if p.is_file())
    if size >= 1000000:
        raise RuntimeError(f'Demo exceeds 1 MB: {size} bytes')
    print(f'Demo files: {size} bytes (limit: 1,000,000 bytes)')


if __name__ == '__main__':
    main()
