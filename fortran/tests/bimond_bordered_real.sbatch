#!/bin/bash
#SBATCH --job-name=rar-bimond-bordered
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_bordered_real_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_bordered_real_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
shift
runner=fortran/tests/bimond_bordered_real.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$base/bimond_bordered_real_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/verify_bimond_bordered_real.py
    fortran/tests/verify_bimond_{evolving_dust,fixed_spectrum,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    camb/tests/bimond_bordered_test.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_01.json
    fortran/tests/bimond_validation_2026-11-07/bordered_real_1780029/bordered.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_01.json .
cp fortran/tests/bimond_validation_2026-11-07/bordered_real_1780029/bordered.json prior_bordered.json
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_01.json prior_bordered.json revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    camb/tests/bimond_bordered_test.py -v > unittest.log 2>&1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_bordered_real.py "$@"
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 unittest.log bordered.json steps_*.json > artifacts.sha256
echo BIMOND_BORDERED_DIAGNOSTIC_COMPLETE > COMPLETE
