#!/bin/bash
#SBATCH --job-name=rar-bimond-trace
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_trace_interaction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_trace_interaction_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
revision=${1:?full Git revision}
runner=fortran/tests/bimond_trace_interaction.sbatch
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
root=$analysis/bimond_trace_interaction_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$analysis"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
       fortran/tests/verify_bimond_{trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/verify_bimond_trace_interaction.py
sha256sum -c --status source.sha256
sha256sum revision.txt source.sha256 trace_interaction.json > artifacts.sha256
printf 'Checked a second BIMOND interaction invariant on local constrained backgrounds.\n' > COMPLETE
