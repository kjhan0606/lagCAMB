#!/bin/bash
#SBATCH --job-name=rar-bimond-varweight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_variable_weight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_variable_weight_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_variable_weight.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_variable_weight_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_symbolic.py "$runner" fortran/tests/verify_bimond_variable_weight.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
echo "$rev" > revision.txt
sha256sum "${files[@]}" revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_variable_weight.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 variable_weight.json > artifacts.sha256
echo BIMOND_VARIABLE_WEIGHT_MEASURED > COMPLETE
