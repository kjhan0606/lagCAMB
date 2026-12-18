#!/bin/bash
#SBATCH --job-name=rar-bimond-fixed
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_fixed_jet_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_fixed_jet_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?full Git revision}
runner=fortran/tests/bimond_fixed_jet.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$analysis/bimond_fixed_jet_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$analysis"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{fixed_jet,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar -xf -
printf '%s\n' 'Fixed rational jet and free supplementary Hessian feasibility on the same local scalar background fixtures. No simulation snapshots, backups, or claimed physical transfer functions.' > output_policy.txt
sha256sum "${files[@]}" output_policy.txt > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/verify_bimond_fixed_jet.py
sha256sum -c --status source.sha256
sha256sum revision.txt source.sha256 fixed_jet.json > artifacts.sha256
echo BIMOND_FIXED_JET_MEASURED > COMPLETE
