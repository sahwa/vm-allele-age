#!/bin/bash
#SBATCH -A visscher-wray.prj
#SBATCH --job-name=test_w_age_armA
#SBATCH --mem=16G
#SBATCH --partition=short
#SBATCH --output=test_w_age_armA_%A_%a.out
#SBATCH --error=test_w_age_armA_%A_%a.err

set -euo pipefail

# Validate w(t,n) for realistic and loud selection.
# Uses existing v5.2 SLiM tree sequences and birth logs.


SCRIPT=v5.2_stabilising_selection_realistic_test_w_age_count.py

echo "=== Starting w validation ==="
DIR=/well/visscher-wray/users/uwu199/projects/vm-allele-age/simulations/data/v5.2/armA_oligo

#!/bin/bash

SCRIPT=${SCRIPT:-w_age_count.py}
DIR=${DIR:-.}
BOOT=${BOOT:-2000}

#      arm         V_S   MEAN_EFFECT  SD_EFFECT  extra
ARMS=(
  "null        5.0   0.00   0.1   --neutral"
  "realistic   5.0   0.00   0.1"
  "loud        1.0   0.00   0.1"
  "veryloud    0.2   0.00   0.1"
  "skewmild    5.0   0.05   0.1"
  "skewstrong  5.0   0.10   0.1"
)

for line in "${ARMS[@]}"; do
  read -r arm vs mean sd extra <<< "$line"
  echo "=== ${arm}: V_S=${vs}, mean=${mean}, sd=${sd} ${extra:-} ==="
  python3 -u "${SCRIPT}" "${DIR}" \
      --arm "${arm}" --vs "${vs}" \
      --mean-effect "${mean}" --sd-effect "${sd}" \
      --boot "${BOOT}" --prefix "w_${arm}" ${extra:-}
done
