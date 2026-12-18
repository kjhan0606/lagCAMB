#!/bin/bash
#SBATCH --job-name=rar-bimond-vborder
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_bordered_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_bordered_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_vector_bordered.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$base/bimond_vector_bordered_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_vector_evolution.py camb/bimond_history.py camb/tests/bimond_vector_bordered_test.py "$runner")
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
echo "$rev" > revision.txt
sha256sum "${files[@]}" revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    camb/tests/bimond_vector_bordered_test.py -v > unittest.log 2>&1
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 unittest.log > artifacts.sha256
echo BIMOND_VECTOR_BORDERED_TESTED > COMPLETE
