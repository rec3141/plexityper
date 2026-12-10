#!/bin/bash
# P6-A1: reduce counter outputs to KO-bearing CDSs (p6_saanich_reduce.py), primary and mq20.
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-reduce
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
R=$W/reduced; mkdir -p $R
for v in primary mq20; do
  s=""; [ $v = mq20 ] && s=".mq20"
  M=$R/manifest_$v.tsv; printf 'run\tkind\tpath\n' > $M
  while read -r run; do printf '%s\tDNA\t%s\n' $run $W/counts/dna/$run$s.tsv >> $M; done < $W/dna_runs.txt
  while read -r run _l; do printf '%s\tRNA\t%s\n' $run $W/counts/rna/$run$s.tsv >> $M; done < $W/rna_runs.txt
  [ $(($(wc -l < $M) - 1)) -eq 93 ] || { echo "[ERROR] manifest $v not 93 runs" >&2; exit 1; }
  inenv dana-mag-classify "python3 -I $W/p6_saanich_reduce.py --cds $W/cds/cds_table.tsv --manifest $M --out $R/$v"
done
( cd $R && sha256sum */cds_ko.tsv */counts.tsv */totals.tsv */domain_totals.tsv */provenance.txt manifest_*.tsv > outputs.sha256; cat outputs.sha256 )
