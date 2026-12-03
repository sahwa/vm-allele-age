#!/bin/bash
#SBATCH --job-name=armC
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --array=1-120              # 4 arms x 30 replicates
#SBATCH --output=armC_%A_%a.out
#SBATCH --error=armC_%A_%a.err
#
# Arm C. Task id -> (arm, rep): 1-30 bulk, 31-60 logunif05, 61-90 logunif2, 91-120 lof2.
# Small test first, outside SLURM:
#   slim -d SEED=1 -d SCALE=0.002 -d MIN_N=500 -d L=1e5 -d "S_FILE='simulated_s_001.csv'" \
#        -d "TAIL='agarwal'" -d TAIL_FRAC=0.02 -d "OUT='test'" growth_armC.slim
set -euo pipefail

SLIM_SCRIPT=v5.4_stabilising_selection_heavy_tail.slim
S_FILE=simons_s.csv       # from daikitag/ukb-simulation/resources/
OUT_DIR=/well/visscher-wray/users/uwu199/projects/vm-allele-age/simulations/data/v5.4
REPS=30

ARMS=(bulk logunif05 logunif2 lof2)
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
arm=${ARMS[$(( i / REPS ))]}
rep=$(( i % REPS + 1 ))
out="${OUT_DIR}/${arm}_rep${rep}"

case ${arm} in
  bulk)      ARGS=() ;;                                              # Simons values only
  logunif05) ARGS=(-d "TAIL='logunif'" -d TAIL_FRAC=0.005) ;;        # + 0.5% with s in [0.01, 0.1]
  logunif2)  ARGS=(-d "TAIL='logunif'" -d TAIL_FRAC=0.02) ;;         # + 2%
  lof2)      ARGS=(-d "TAIL='agarwal'" -d TAIL_FRAC=0.02) ;;         # + 2% LoF-like (Agarwal hs)
esac

if [[ -s "${out}.trees" && -s "${out}.birth.tsv" ]]; then
  echo "${out} already done, skipping"; exit 0
fi
echo "arm=${arm} rep=${rep} host=$(hostname) start=$(date)"
slim -d SEED=$(( 1000 * (i / REPS) + rep )) -d "S_FILE='${S_FILE}'" "${ARGS[@]}" \
     -d "OUT='${out}'" "${SLIM_SCRIPT}"
echo "end=$(date)"
