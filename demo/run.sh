#!/usr/bin/env bash
set -euo pipefail
demo_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(dirname -- "$demo_dir")
output=${1:?Usage: bash demo/run.sh /absolute/path/to/new-output-directory [threads]}
threads=${2:-4}
[[ "$output" = /* ]] || { echo 'Output directory must be an absolute path' >&2; exit 1; }
[[ ! -e "$output" ]] || { echo 'Use a new output directory' >&2; exit 1; }
case "$output/" in "$repo_dir/"*) echo 'Write results outside the repository' >&2; exit 1;; esac
for tool in minimap2 python3; do command -v "$tool" >/dev/null; done
python3 -c 'import pandas'
[[ -x "$repo_dir/HapFold" ]] || { echo 'Run make in the repository first' >&2; exit 1; }
mkdir -p "$output/logs" "$output/evaluation"
trap 'echo FAILED > "$output/STATUS"' ERR
echo RUNNING > "$output/STATUS"
"$repo_dir/HapFold" run -t "$threads" -n 2 \
  -1 "$demo_dir/hic.R1.fastq.gz" -2 "$demo_dir/hic.R2.fastq.gz" \
  -o "$output/asm" --keep-hifiasm-output \
  --chain_len_thresh 10000 --scaffold_len_thresh 1000 \
  -- --ont -f 0 --hg-size 48k "$demo_dir/ont.fastq.gz" \
  > "$output/logs/hapfold.stdout.log" 2> "$output/logs/hapfold.stderr.log"
cat "$output/asm.hapfold/scaffold.fa" "$output/asm.hapfold/hap_contig.fa" > "$output/assembly.fa"
[[ -s "$output/assembly.fa" && -s "$output/asm.hapfold/mapping.txt" ]]
minimap2 -x asm5 --secondary=no -N 0 -c -t "$threads" \
  "$demo_dir/reference.fa.gz" "$output/assembly.fa" \
  > "$output/alignment.paf" 2> "$output/logs/minimap2.log"
[[ -s "$output/alignment.paf" ]]
python3 "$repo_dir/scripts/eval.py" \
  -i "$output/alignment.paf" -g "$demo_dir/genome_info.txt" -l 1000 \
  -d "$output/evaluation/detail.tsv" -s "$output/evaluation/mapping_summary.tsv" \
  > "$output/logs/eval.log" 2>&1
echo DONE > "$output/STATUS"
echo "Results: $output"
