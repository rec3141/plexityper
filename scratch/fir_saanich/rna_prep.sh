#!/bin/bash
# P6-A1 RNA rRNA reference, built once (run spec §2.4: SILVA SSU+LSU, k=31, as in illumina_rna QC).
# Same transformation as danaSeq illumina_rna modules/rrna.nf PREPARE_RRNA_REF: header first token,
# U->T, uppercase, gzip -1. Input: the two SILVA 138.2 NR99 files only (the v132 DADA2 training set in
# the same directory is NOT included).
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-rnaprep
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
D=/home/rec3141/scratch/databases/silva_db
SRC=($D/SILVA_138.2_SSURef_NR99.fasta $D/SILVA_138.2_LSURef_NR99.fasta)
O=$W/ref/rrna; mkdir -p $O
sha256sum "${SRC[@]}" | tee $O/sources.sha256
cat "${SRC[@]}" | awk '/^>/ { print $1; next } { gsub(/[Uu]/, "T"); print toupper($0) }' \
  | gzip -1 > $O/silva_ssu_lsu.fa.gz.tmp
n=$(gzip -dc $O/silva_ssu_lsu.fa.gz.tmp | grep -c '^>')   # no '|| true': a gzip CRC/truncation error must fail (codex 256871695344123904)
exp=$(cat "${SRC[@]}" | grep -c '^>')
[ "$n" -gt 0 ] && [ "$n" -eq "$exp" ] || { echo "[ERROR] rRNA ref has $n seqs, expected $exp" >&2; exit 1; }
mv $O/silva_ssu_lsu.fa.gz.tmp $O/silva_ssu_lsu.fa.gz
echo "silva_ssu_lsu.fa.gz sequences=$n" | tee $O/provenance.txt
sha256sum $O/silva_ssu_lsu.fa.gz | tee -a $O/provenance.txt
