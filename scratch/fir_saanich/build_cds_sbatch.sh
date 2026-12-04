#!/bin/bash
# P6-A1 CDS table (build_cds_table.py). CPU, short. Runs after genomad.sh.
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-cdstable
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
M=$W/mag; O=$W/cds; mkdir -p $O
V=$W/genomad/genomad_out/saanich_pooled_summary/saanich_pooled_virus_summary.tsv
IN=($M/annotation/bakta/basic/annotation.gff3 $M/annotation/bakta/basic/annotation.faa
    $W/ref/saanich_pooled.fasta.fai $W/kofam_p6/ko_assign.tsv $M/binning/dastool/contig2bin.tsv
    $M/taxonomy/gtdbtk/gtdbtk_taxonomy.tsv $M/eukaryotic/tiara/tiara_output.tsv $V
    $W/p6_markers.txt $W/build_cds_table.py)
sha256sum "${IN[@]}" > $O/inputs.sha256; cat $O/inputs.sha256
inenv dana-mag-classify "python3 -I $W/build_cds_table.py --gff ${IN[0]} --faa ${IN[1]} --fai ${IN[2]} \
  --ko ${IN[3]} --ko_sha256 b569f31176a0 --bins ${IN[4]} --gtdb ${IN[5]} --tiara ${IN[6]} --virus ${IN[7]} \
  --markers ${IN[8]} --out $O/cds_table.tsv --expect_tiara 262573 --expect_bin_contigs 141507 --expect_bins 322"
cd $O && sha256sum cds_table.tsv cds_table.tsv.summary.json > outputs.sha256; cat outputs.sha256
