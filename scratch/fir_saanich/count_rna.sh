#!/bin/bash
# P6-A1 RNA expression counts (run spec §2.4 / §5 step 4). Array over the 54 RNA runs of
# roster_runinfo.tsv (rna_runs.txt: RUN<tab>LAYOUT).   sbatch --array=1-54%10 count_rna.sh
# Per run, one stream:
#   bbduk (SILVA SSU+LSU, k=31, rieb=t: a pair is removed or kept as a unit; no trimming and no
#   quality operations, so SRA Lite qualities are never used)
#   -> strobealign (SE, or -p interleaved PE) to saanich_pooled.fasta; unmapped reads are kept
#   -> tee -> two p6_field_count.py counters (primary; pre-registered --min-mapq 20 sensitivity)
# Spot accounting, every input spot exactly once (codex-plexi 256870440509030400):
#   f = 1 (SE) or 2 (PE) reads per spot
#   bbduk Input reads   == f * SPOTS
#   bbduk Removed + Result reads == Input reads; under PE both are even (pairs move as units)
#   removed_spots = Removed / f;  kept_spots = Result / f
#   each counter's fate total (ok+tie+none+dropped) == kept_spots
#   SPOTS == kept_spots + removed_spots
# FIFO handling as in count_dna.sh (host-side opens, PIPESTATUS, reaping, per-attempt temp dir).
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-cntrna
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%A_%a.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
read -r RUN LAYOUT < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $W/rna_runs.txt)
D=$W/reads/rna; CDS=$W/cds/cds_table.tsv; REF=$W/ref/saanich_pooled.fasta
SILVA=$W/ref/rrna/silva_ssu_lsu.fa.gz
O=$W/counts/rna; mkdir -p $O
T=$(mktemp -d "${SLURM_TMPDIR:-$W}/cntrna_${RUN}.XXXXXX")
P1=; P2=
cleanup() { [ -n "$P1" ] && kill "$P1" 2>/dev/null; [ -n "$P2" ] && kill "$P2" 2>/dev/null; rm -rf "$T"; }
trap cleanup EXIT
[ -s $D/$RUN.done ] || { echo "[ERROR] $RUN not downloaded" >&2; exit 1; }
read -r _r _k L_DONE SPOTS _t < $D/$RUN.done
# Layout comes from the files fasterq-dump --split-3 wrote, not from SRA's LibraryLayout: 37 Saanich
# RNA runs are declared SINGLE but hold 2 x 150 mates (_1/_2). The frozen rule counts one fragment
# per PE pair. bbduk Input == 2 x spots then confirms that _1 and _2 have equal read counts.
DECL=$LAYOUT
if [ -s $D/${RUN}_1.fastq.gz ] && [ -s $D/${RUN}_2.fastq.gz ] && [ ! -e $D/$RUN.fastq.gz ]; then LAYOUT=PAIRED
elif [ -s $D/$RUN.fastq.gz ] && [ ! -e $D/${RUN}_1.fastq.gz ] && [ ! -e $D/${RUN}_2.fastq.gz ]; then LAYOUT=SINGLE
else echo "[ERROR] $RUN: read files match neither SE nor PE" >&2; exit 1; fi
[ "$LAYOUT" = "$DECL" ] || echo "[WARN] $RUN: SRA declares $DECL, files are $LAYOUT; counted as $LAYOUT"
echo "$RUN declared=$DECL observed=$LAYOUT" > $O/$RUN.layout
case $LAYOUT in
  SINGLE) f=1; IN="in=$D/$RUN.fastq.gz"; SA="" ;;
  PAIRED) f=2; IN="in1=$D/${RUN}_1.fastq.gz in2=$D/${RUN}_2.fastq.gz"; SA="-p" ;;
  *) echo "[ERROR] layout $LAYOUT" >&2; exit 1 ;;
esac
echo "[INFO] $(date -Is) $RUN $LAYOUT spots=$SPOTS cds=$(sha256sum $CDS | cut -c1-12) silva=$(sha256sum $SILVA | cut -c1-12)"

F1=$T/p.fifo; F2=$T/q.fifo; mkfifo "$F1" "$F2"
inenv dana-mag-classify "python3 -I $W/p6_field_count.py --cds $CDS --out $O/$RUN.tsv.tmp" < "$F1" & P1=$!
inenv dana-mag-classify "python3 -I $W/p6_field_count.py --cds $CDS --min-mapq 20 --out $O/$RUN.mq20.tsv.tmp" < "$F2" & P2=$!
set +e
inenv dana-mag-assembly "bbduk.sh -Xmx${BBDUK_XMX:-70g} $IN ref=$SILVA k=31 rieb=t ordered t=4 out=stdout.fq 2> $T/bbduk.log \
  | strobealign -t 12 $SA $REF /dev/stdin" | tee "$F1" > "$F2"
ps=("${PIPESTATUS[@]}")
r1=0; wait "$P1" || r1=$?; P1=
r2=0; wait "$P2" || r2=$?; P2=
set -e
cp $T/bbduk.log $O/$RUN.bbduk.log 2>/dev/null || true
fail() { echo "[ERROR] $RUN $*" >&2
  rm -f $O/$RUN.tsv.tmp $O/$RUN.tsv.tmp.fate $O/$RUN.mq20.tsv.tmp $O/$RUN.mq20.tsv.tmp.fate; exit 1; }
if [ "${ps[0]}" -ne 0 ] || [ "${ps[1]}" -ne 0 ] || [ $r1 -ne 0 ] || [ $r2 -ne 0 ]; then
  fail "producer=${ps[0]} tee=${ps[1]} counter_primary=$r1 counter_mq20=$r2"
fi

# first whitespace token of the field after the label, e.g. 'Total Removed: <TAB>20 reads (0.20%) ...' -> 20
num() { awk -v k="$1" -F'\t' '$1 ~ "^"k":" {split($2, a, " "); print a[1]; exit}' $T/bbduk.log; }
IN_R=$(num Input); RM_R=$(num "Total Removed"); RES_R=$(num Result)
for v in IN_R RM_R RES_R; do [ -n "${!v}" ] || fail "bbduk log missing $v"; done
[ "$IN_R" -eq $((f * SPOTS)) ] || fail "bbduk input reads $IN_R != $f x spots $SPOTS"
[ $((RM_R + RES_R)) -eq "$IN_R" ] || fail "bbduk removed $RM_R + result $RES_R != input $IN_R"
[ $((RM_R % f)) -eq 0 ] && [ $((RES_R % f)) -eq 0 ] || fail "PE removed/result not whole pairs"
RM_S=$((RM_R / f)); KEEP_S=$((RES_R / f))
[ $((KEEP_S + RM_S)) -eq "$SPOTS" ] || fail "kept $KEEP_S + removed $RM_S != spots $SPOTS"
for s in "" .mq20; do
  n=$(awk -F'\t' '{t+=$2} END{print t+0}' $O/$RUN$s.tsv.tmp.fate)
  [ "$n" -eq "$KEEP_S" ] || fail "$s counter fragments $n != kept spots $KEEP_S"
  echo "[CHECK] $RUN$s counter=$n == kept; fates: $(tr '\t\n' '= ' < $O/$RUN$s.tsv.tmp.fate)"
done
printf 'run\tlayout\tspots\tbbduk_in_reads\tremoved_spots\tkept_spots\n%s\t%s\t%s\t%s\t%s\t%s\n' \
  $RUN $LAYOUT $SPOTS $IN_R $RM_S $KEEP_S > $O/$RUN.accounting.tsv
echo "[CHECK] $RUN spots $SPOTS = kept $KEEP_S + rRNA-removed $RM_S"
for s in "" .mq20; do
  mv $O/$RUN$s.tsv.tmp.fate $O/$RUN$s.tsv.fate; mv $O/$RUN$s.tsv.tmp $O/$RUN$s.tsv
done
( cd $O && sha256sum $RUN.tsv $RUN.tsv.fate $RUN.mq20.tsv $RUN.mq20.tsv.fate $RUN.accounting.tsv $RUN.bbduk.log $RUN.layout > $RUN.sha256 )
echo "[INFO] $(date -Is) done $RUN"
