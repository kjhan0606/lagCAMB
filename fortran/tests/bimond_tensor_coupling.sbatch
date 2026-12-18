#!/bin/bash
#SBATCH --job-name=rar-bimond-tcouple
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_tensor_coupling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_tensor_coupling_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_tensor_coupling.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_tensor_coupling_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{tensor_coupling,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json
    fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json
    fortran/tests/bimond_validation_2026-11-07/retuned_precision_1781391/retuned_precision.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json .
cp fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json .
cp fortran/tests/bimond_validation_2026-11-07/retuned_precision_1781391/retuned_precision.json .
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_00.json retuned_background.json retuned_precision.json revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_tensor_coupling.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 tensor_coupling.json > artifacts.sha256
echo BIMOND_TENSOR_COUPLING_MEASURED > COMPLETE
