#!/bin/bash
#SBATCH --job-name=rar-bimond-vrefcheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_history_reference_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_history_reference_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_vector_history_reference.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
prior=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_vector_bordered_real_1780942
(cd "$prior"; grep -Fxq BIMOND_VECTOR_BORDERED_REAL_VERIFIED COMPLETE; sha256sum --strict --status -c source.sha256 artifacts.sha256)
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_vector_history_reference_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(fortran/tests/bimond_vector_reference.py camb/bimond_{history,scalar,symbolic,vector_evolution}.py "$runner" fortran/tests/verify_bimond_vector_history.py
    fortran/tests/verify_bimond_{independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_01.json
    fortran/tests/bimond_validation_2026-11-07/vector_history_refined_1782216/vector_history.json
    fortran/tests/bimond_validation_2026-11-07/vector_history_graded_1782633/vector_history.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_01.json .
echo "$rev" >revision.txt
sha256sum "${files[@]}" case_01.json revision.txt "$prior/artifacts.sha256" >source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_vector_history.py --reference-original
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 vector_reference.json >artifacts.sha256
echo BIMOND_VECTOR_REFERENCE_HISTORY_MEASURED >COMPLETE
