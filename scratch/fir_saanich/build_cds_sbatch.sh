#!/bin/bash
# P6-A1 CDS table (build_cds_table.py). CPU, short.
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-cdstable
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
M=$W/mag; O=$W/cds; mkdir -p $O
inenv dana-mag-classify "python3 -I $W/build_cds_table.py --gff $M/annotation/bakta/basic/annotation.gff3 \
  --faa $M/annotation/bakta/basic/annotation.faa --ko $W/kofam_p6/ko_assign.tsv \
  --bins $M/binning/dastool/contig2bin.tsv --tiara $M/eukaryotic/tiara/tiara_output.tsv \
  --markers $W/p6_markers.txt --out $O/cds_table.tsv"
cd $O && sha256sum cds_table.tsv cds_table.tsv.summary.json $M/annotation/bakta/basic/annotation.gff3 \
  $M/binning/dastool/contig2bin.tsv $M/eukaryotic/tiara/tiara_output.tsv $W/kofam_p6/ko_assign.tsv \
  $W/p6_markers.txt $W/build_cds_table.py > provenance.sha256; cat provenance.sha256
