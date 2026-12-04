#!/bin/bash
# P6-A1 viral calls (run spec §2.6 Amendment B; grid chose "Run geNomad" in chat, 2026-12-04).
# Same tool, environment, database and command as danaSeq modules/mge.nf GENOMAD_CLASSIFY:
#   genomad end-to-end --splits <cpus> <assembly> genomad_out <db>   (defaults, no --cleanup)
# on the pooled reference (headers identical to mag/assembly/assembly.fasta, 5,304,344 contigs).
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-genomad
#SBATCH --cpus-per-task=48
#SBATCH --mem=180G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
A=$W/ref/saanich_pooled.fasta
DB=/home/rec3141/scratch/databases/genomad_db
O=$W/genomad; mkdir -p "$O"
( cd "$W/ref" && sha256sum -c saanich_pooled.fasta.sha256 )
cat "$DB/version.txt" | sed 's/^/genomad_db_version /' | tee "$O/provenance.txt"
cd "$O"
inenv dana-mag-quality "genomad --version | tee -a provenance.txt && \
  genomad end-to-end --splits ${SLURM_CPUS_PER_TASK:-48} --threads ${SLURM_CPUS_PER_TASK:-48} $A genomad_out $DB"
S=genomad_out/saanich_pooled_summary
for f in saanich_pooled_virus_summary.tsv saanich_pooled_plasmid_summary.tsv; do
  [ -s "$S/$f" ] || { echo "[ERROR] missing $S/$f" >&2; exit 1; }
done
[ -s genomad_out/saanich_pooled_find_proviruses/saanich_pooled_provirus.tsv ] \
  || echo "[WARNING] no provirus.tsv (no proviruses, or a layout change)"
echo "virus_rows $(($(wc -l < $S/saanich_pooled_virus_summary.tsv) - 1))" | tee -a provenance.txt
echo "plasmid_rows $(($(wc -l < $S/saanich_pooled_plasmid_summary.tsv) - 1))" | tee -a provenance.txt
# required: the two summary TSVs (checked above); optional: provirus.tsv (absent if none found)
HASH=($S/saanich_pooled_virus_summary.tsv $S/saanich_pooled_plasmid_summary.tsv)
P=genomad_out/saanich_pooled_find_proviruses/saanich_pooled_provirus.tsv
if [ -s "$P" ]; then HASH+=("$P"); else echo "provirus_tsv absent" >> provenance.txt; fi
sha256sum "${HASH[@]}" > outputs.sha256; cat outputs.sha256
