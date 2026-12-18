#!/bin/bash
#SBATCH --job-name=rar-bimond-vwardhist
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_ward_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_ward_history_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_vector_ward_history.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
prior=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_vector_bordered_retuned_1781519
(cd "$prior"; grep -Fxq BIMOND_VECTOR_BORDERED_RETUNED_VERIFIED COMPLETE; sha256sum --strict --status -c source.sha256 artifacts.sha256)
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_vector_ward_history_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/bimond_retuned_fixture.py
    fortran/tests/verify_bimond_vector_ward_history.py
    fortran/tests/verify_bimond_{independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json
    fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json .
cp fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json .
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_00.json retuned_background.json revision.txt "$prior/artifacts.sha256" > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_vector_ward_history.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 vector_ward_history.json > artifacts.sha256
echo BIMOND_VECTOR_WARD_HISTORY_VERIFIED > COMPLETE
