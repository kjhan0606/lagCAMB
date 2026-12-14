#!/bin/bash
#SBATCH --job-name=rar-bimond-coupled
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coupled_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coupled_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?full Git revision}
runner=fortran/tests/run_bimond_coupled_twin.sbatch
test "$#" = 1
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_coupled_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
files=(fortran/tests/bimond_fixed_radiation.py camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/verify_bimond_{scalar_history,scalar_operator,coupled_twin}.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/verify_bimond_coupled_twin.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_fixed_radiation.py
sha256sum -c --status source.sha256
sha256sum revision.txt source.sha256 coupled.json fixed_radiation.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'Coupled basis diagnostics only. No physical transfers.\n' > COMPLETE
