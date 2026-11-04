# Small ONT + Hi-C demo

All files in this directory together occupy less than 1,000,000 bytes.
FASTQ and reference inputs are distributed as gzip files; decompressed inputs
are larger. This is a synthetic workflow check, not a biological benchmark.

The fixed seed is 104729. One 48 kb chromosome has maternal and paternal
copies (96 kb total). Two 8 kb regions carry approximately 3% heterozygous
substitutions; the intervening shared sequence allows assembly graph bubbles.
ONT-like
reads are 6–10 kb at approximately 30x coverage per haplotype, with simulated
substitutions, insertions and deletions (approximately 0.5% error). The 1,000
Hi-C pairs have 150 bp mates sampled from the same chromosome and haplotype.
These simplified contacts are not a restriction-enzyme or contact-decay model.
`reference.fa.gz` and `genome_info.txt` are used only for evaluation.

Requirements: the normal HapFold build dependencies, Python 3 with pandas,
and minimap2. Build and run from the repository root:

```bash
make -j4
bash demo/run.sh /tmp/hapfold-demo-result 4
```

Choose a new absolute output directory outside the repository. Small-genome
chain and scaffold thresholds are set by the script, and the large-genome
Bloom filter is disabled with `-f 0`. It runs ONT assembly,
Hi-C mapping, phasing/scaffolding and reference-based evaluation.

Outputs in that directory:

- `logs/`: HapFold stdout/stderr, minimap2 and evaluator logs.
- `asm.hapfold/`: mapping and HapFold assembly products.
- `assembly.fa`: union of final scaffolds and unresolved haplotype contigs.
- `alignment.paf`: assembly-to-reference alignments.
- `evaluation/detail.tsv` and `evaluation/mapping_summary.tsv`: the only two
  evaluator outputs. The demo uses `-l 1000` rather than the 500 kb default.
- `STATUS`: `RUNNING`, `FAILED` or `DONE`.

`Genome_Fraction` is the sum of selected alignment block lengths divided by
reference length, per contig/reference. It is not unique reference coverage
and can exceed one when alignments contain duplication. Summary rows require
a fraction of at least 0.1 by default.

Regenerate the identical compressed input files with `python3 demo/generate.py`.
