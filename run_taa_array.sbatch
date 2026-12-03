#!/bin/bash
#SBATCH --job-name=taa_case
#SBATCH --partition=day
#SBATCH --time=1-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=taa_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
root="$HOME/project_pi_jdh24/cwm49/TAA_analysis"
if [[ "${1:-}" == submit ]]; then
    manifest=$(mktemp "$PWD/taa_cases.XXXXXXXX")
    find "$root" -mindepth 1 -maxdepth 1 -type d -name 'TAA_*' -printf '%f\n' | LC_ALL=C sort > "$manifest"
    count=$(wc -l < "$manifest")
    (( count > 0 )) || { echo "No cases found in $root"; exit 1; }
    duplicates=$(sed -E 's/^TAA_(rerun_|aneurysm_)?//' "$manifest" | sort | uniq -d)
    [[ -z "$duplicates" ]] || { echo "Duplicate apex output IDs: $duplicates"; exit 1; }
    sbatch --array="1-${count}%${2:-8}" "$0" "$manifest"
    exit
fi
case_name=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
[[ -n "$case_name" ]]
echo "Processing $case_name"
# Add your usual analysis Python environment setup here if required.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u batch_original.py --root "$root" --case "$case_name"
