#!/bin/bash
# P6-A1 KOfam (176-KO screen + full-profile confirmation). CPU only. See kofam_p6_inner.sh.
#   sbatch kofam_p6.sh
#SBATCH --account=def-rec3141
#SBATCH --job-name=plexi-saanich-kofam
#SBATCH --cpus-per-task=48
#SBATCH --mem=120G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/rec3141/scratch/plexityper_saanich/logs/%x-%j.out
set -euo pipefail; source /home/rec3141/scratch/plexityper_saanich/common.sh
T=${SLURM_TMPDIR:-$W/tmp_kofam}; mkdir -p "$T"
KDB=/home/rec3141/scratch/databases/kofam-db.sqsh
mkdir -p "$W/kofam_p6"
echo "kofam_image_sha256 $(sha256sum "$(readlink -f "$KDB")" | cut -c1-64) $(readlink -f "$KDB")" \
  > "$W/kofam_p6/image.sha256"; cat "$W/kofam_p6/image.sha256"
cd "$T"   # no stray ./config.yml from the work dir
apptainer exec $B -B "$KDB:/data/dbimg/kofam_db:image-src=/" "$SIF" bash -c \
  "source /opt/conda/etc/profile.d/conda.sh && conda activate /opt/conda/envs/dana-mag-classify && \
   bash $W/kofam_p6_inner.sh $W $T $DS/mag_analysis/bin ${SLURM_CPUS_PER_TASK:-48}"
