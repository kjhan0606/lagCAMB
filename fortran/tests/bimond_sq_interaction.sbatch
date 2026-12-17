#!/bin/bash
#SBATCH --job-name=rar-bimond-sq
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --array=0-2
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_sq_interaction_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_sq_interaction_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?full Git revision}
runner=fortran/tests/bimond_sq_interaction.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$analysis/bimond_sq_interaction_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
test "$(df -B1 --output=avail "$analysis"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{sq_interaction,trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
  fortran/tests/verify_bimond_sq_interaction.py --geometry "$SLURM_ARRAY_TASK_ID"
sha256sum -c --status source.sha256
sha256sum revision.txt source.sha256 sq_interaction.json > artifacts.sha256
echo BIMOND_SQ_INTERACTION_MEASURED > COMPLETE
