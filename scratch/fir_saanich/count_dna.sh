#!/bin/bash
# P6-A1 DNA capacity counts (run spec §2.2 / §2.4 / §5 step 4). Array over dna_runs.txt (1-39).
#   sbatch --array=1-39%10 count_dna.sh
# Per run:
#  1. check_bam_dict.py: BAM @SQ {name: length} == saanich_pooled.fasta.fai exactly
#  2. samtools collate -O -u | samtools view -h -  -> name-grouped SAM (collate emits BAM)
#  3. tee -> two p6_field_count.py counters over the SAME stream: primary (MAPQ>=0) and the
#     pre-registered MAPQ>=20 sensitivity. Each writes <RUN>[.mq20].tsv + .fate.
#  4. Checks: both counters exit 0, and the fates (ok + tie + none + dropped) of each equal the SRA
#     spot count (one fragment per PE pair) from reads/dna/<RUN>.done.
# Outputs go to *.tmp and are renamed only after the checks pass.
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-cntdna
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%A_%a.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $W/dna_runs.txt)
BAM=$W/bam_dna/$RUN.sorted.bam; CDS=$W/cds/cds_table.tsv; FAI=$W/ref/saanich_pooled.fasta.fai
O=$W/counts/dna; mkdir -p $O
T=${SLURM_TMPDIR:-$W/tmp_cnt_$RUN}; mkdir -p "$T"
SPOTS=$(awk '{print $4}' $W/reads/dna/$RUN.done)
echo "[INFO] $(date -Is) $RUN spots=$SPOTS cds_table=$(cut -c1-12 <<<"$(sha256sum $CDS)")"

inenv dana-mag-assembly "samtools view -H $BAM" > $T/hdr.sam
inenv dana-mag-classify "python3 -I $W/check_bam_dict.py $FAI $RUN < $T/hdr.sam"

F1=$T/p.fifo; F2=$T/q.fifo; mkfifo "$F1" "$F2"
inenv dana-mag-classify "python3 -I $W/p6_field_count.py --cds $CDS --out $O/$RUN.tsv.tmp < $F1" & P1=$!
inenv dana-mag-classify "python3 -I $W/p6_field_count.py --cds $CDS --min-mapq 20 --out $O/$RUN.mq20.tsv.tmp < $F2" & P2=$!
inenv dana-mag-assembly "samtools collate -O -u -@ 6 $BAM $T/coll_$RUN | samtools view -h -" | tee "$F1" > "$F2"
r1=0; wait $P1 || r1=$?; r2=0; wait $P2 || r2=$?
[ $r1 -eq 0 ] && [ $r2 -eq 0 ] || { echo "[ERROR] counter exit primary=$r1 mq20=$r2" >&2; exit 1; }

for s in "" .mq20; do
  n=$(awk -F'\t' '{t+=$2} END{print t+0}' $O/$RUN$s.tsv.tmp.fate)
  [ "$n" -eq "$SPOTS" ] || { echo "[ERROR] $RUN$s fragments $n != spots $SPOTS" >&2; exit 1; }
  echo "[CHECK] $RUN$s fragments=$n == spots; fates: $(tr '\t\n' '= ' < $O/$RUN$s.tsv.tmp.fate)"
done
for s in "" .mq20; do
  mv $O/$RUN$s.tsv.tmp.fate $O/$RUN$s.tsv.fate; mv $O/$RUN$s.tsv.tmp $O/$RUN$s.tsv
done
( cd $O && sha256sum $RUN.tsv $RUN.tsv.fate $RUN.mq20.tsv $RUN.mq20.tsv.fate > $RUN.sha256 )
echo "[INFO] $(date -Is) done $RUN"
