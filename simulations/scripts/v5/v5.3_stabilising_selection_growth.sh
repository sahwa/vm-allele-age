#!/bin/bash
#SBATCH --job-name=v5.3_stabilising_selection_growth
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --array=1-90               # 3 arms x 30 replicates
#SBATCH --output=v5.3_stabilising_selection_growth_%A_%a.out
#SBATCH --error=v5.3_stabilising_selection_growth_%A_%a.err
#
# Growth arm. Task id -> (arm, rep):  1-30 null, 31-60 realistic, 61-90 loud.
# First do a small test outside SLURM:
#   slim -d SEED=1 -d SCALE=0.002 -d MIN_N=500 -d L=1e5 -d "OUT='test'" growth_armB.slim
set -euo pipefail

SLIM_SCRIPT=v5.3_stabilising_selection_growth.slim
OUT_DIR=/well/visscher-wray/users/uwu199/projects/vm-allele-age/simulations/data/v5.3
REPS=30

ARMS=(null realistic loud)
i=$(( SLURM_ARRAY_TASK_ID - 1 ))
arm=${ARMS[$(( i / REPS ))]}
rep=$(( i % REPS + 1 ))
out="${OUT_DIR}/${arm}_rep${rep}"

case ${arm} in
  null)      ARGS=(-d V_S=5.0 -d NEUTRAL=T) ;;
  realistic) ARGS=(-d V_S=5.0) ;;
  loud)      ARGS=(-d V_S=1.0) ;;
esac

if [[ -s "${out}.trees" && -s "${out}.birth.tsv" ]]; then
  echo "${out} already done, skipping"; exit 0
fi

echo "arm=${arm} rep=${rep} host=$(hostname) start=$(date)"
slim -d SEED=$(( 1000 * (i / REPS) + rep )) "${ARGS[@]}" -d "OUT='${out}'" "${SLIM_SCRIPT}"
echo "end=$(date)"


for arm in null realistic loud; do
  python3 -u v5.3_stabilising_selection_growth.py /well/visscher-wray/users/uwu199/projects/vm-allele-age/simulations/data/v5.3 \
      --arm $arm --fractions 0.007,0.07 --boot 2000
done

