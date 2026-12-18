#!/bin/bash
#SBATCH --job-name=rar-bimond-spec-r
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_spectrum_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_spectrum_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_retuned_spectrum.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_retuned_spectrum_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/bimond_retuned_fixture.py
    fortran/tests/verify_bimond_{retuned_spectrum,fixed_spectrum,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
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
    fortran/tests/verify_bimond_retuned_spectrum.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 retuned_spectrum.json > artifacts.sha256
echo BIMOND_RETUNED_SPECTRUM_MEASURED > COMPLETE
