#!/usr/bin/env python3
"""Filter assembly-to-reference PAF alignments and write two TSV tables."""

import argparse
import re
from pathlib import Path

import pandas as pd


PAF_COLUMNS = [
    'Q_Name', 'Q_Len', 'Q_Start', 'Q_End', 'Strand', 'T_Name',
    'T_Len', 'T_Start', 'T_End', 'Matches', 'Block_Len', 'MapQ',
]
SUMMARY_COLUMNS = [
    'Contig', 'Ref_Chrom', 'Mapped_Length', 'Genome_Fraction', 'Is_Primary',
]
DETAIL_COLUMNS = PAF_COLUMNS + ['Ref_Chrom_Base', 'Haplotype']


def get_base_chrom(name):
    return re.sub(r'MATERNAL|PATERNAL|MATERAL|PATERAL', '',
                  name, flags=re.IGNORECASE).strip('_')


def get_haplotype(name):
    upper = name.upper()
    if 'MATERNAL' in upper:
        return 'MAT'
    if 'PATERNAL' in upper:
        return 'PAT'
    return 'UNK'


def parse_genome_info(path):
    lengths = {}
    with open(path, encoding='utf-8') as handle:
        for line in handle:
            match = re.search(r'(\S+)\s+\(total length:\s+(\d+)\s+bp', line)
            if match:
                name, length = match.group(1), int(match.group(2))
                if length <= 0 or (name in lengths and lengths[name] != length):
                    raise ValueError(f'Invalid or conflicting reference length: {name}')
                lengths[name] = length
    if not lengths:
        raise ValueError('No reference lengths found in genome info file')
    return lengths


def evaluate(args):
    lengths = parse_genome_info(args.genome)
    if Path(args.output_detail).resolve() == Path(args.output_summary).resolve():
        raise ValueError('The two output paths must differ')
    inputs = {Path(args.input).resolve(), Path(args.genome).resolve()}
    if any(Path(p).resolve() in inputs for p in
           (args.output_detail, args.output_summary)):
        raise ValueError('Output paths must not overwrite input files')
    try:
        alignments = pd.read_csv(args.input, sep='\t', header=None,
                                 usecols=range(12), names=PAF_COLUMNS)
    except pd.errors.EmptyDataError:
        alignments = pd.DataFrame(columns=PAF_COLUMNS)
    details, summary = [], []
    for contig, group in alignments.groupby('Q_Name'):
        # Preserve the original best-match-first tiling and length filter.
        selected, covered = [], []
        for _, row in group.sort_values('Matches', ascending=False).iterrows():
            start, end = row['Q_Start'], row['Q_End']
            overlap = sum(max(0, min(end, e) - max(start, s)) for s, e in covered)
            if overlap < (end - start) * 0.1:
                selected.append(row)
                covered.append((start, end))
        if not selected:
            continue
        tiled = pd.DataFrame(selected).sort_values('Q_Start')
        tiled = tiled[tiled['Block_Len'] >= args.length].copy()
        if tiled.empty:
            continue
        tiled['Ref_Chrom_Base'] = tiled['T_Name'].map(get_base_chrom)
        tiled['Haplotype'] = tiled['T_Name'].map(get_haplotype)
        details.append(tiled[DETAIL_COLUMNS])
        primary = tiled.groupby('Ref_Chrom_Base')['Block_Len'].sum().idxmax()
        for reference, mapped in tiled.groupby('T_Name')['Block_Len'].sum().items():
            if reference not in lengths:
                raise ValueError(f'Missing reference length: {reference}')
            fraction = mapped / lengths[reference]
            if fraction >= args.threshold:
                summary.append([contig, reference, mapped, round(fraction, 6),
                                get_base_chrom(reference) == primary])
    detail = pd.concat(details) if details else pd.DataFrame(columns=DETAIL_COLUMNS)
    detail.to_csv(args.output_detail, sep='\t', index=False)
    pd.DataFrame(summary, columns=SUMMARY_COLUMNS).to_csv(
        args.output_summary, sep='\t', index=False)
    print(f'[Output] {args.output_detail}: {len(detail)} alignments')
    print(f'[Output] {args.output_summary}: {len(summary)} mappings')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-i', '--input', required=True, help='Input assembly-to-reference PAF')
    parser.add_argument('-g', '--genome', required=True, help='Reference lengths: NAME (total length: N bp)')
    parser.add_argument('-l', '--length', type=int, default=500000, help='Minimum alignment block length [500000]')
    parser.add_argument('-t', '--threshold', type=float, default=0.1, help='Minimum mapped-length/reference-length ratio [0.1]')
    parser.add_argument('-d', '--output_detail', default='detail.tsv')
    parser.add_argument('-s', '--output_summary', default='mapping_summary.tsv')
    args = parser.parse_args()
    if args.length < 0 or args.threshold < 0:
        parser.error('Length and threshold must be nonnegative')
    try:
        evaluate(args)
    except (OSError, ValueError, pd.errors.ParserError) as exc:
        parser.exit(1, f'Error: {exc}\n')


if __name__ == '__main__':
    main()
