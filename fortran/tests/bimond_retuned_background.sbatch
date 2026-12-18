#!/bin/bash
#SBATCH --job-name=rar-bimond-retune
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_background_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_background_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_retuned_background.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
prior=$base/bimond_flat_tuning_1781267
(cd "$prior";grep -Fxq BIMOND_FLAT_TUNING_MEASURED COMPLETE;sha256sum --strict --status -c source.sha256 artifacts.sha256)
root=$base/bimond_retuned_background_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/verify_bimond_retuned_background.py
    fortran/tests/verify_bimond_{independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json .
cp "$prior/flat_tuning.json" .
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_0{0,1}.json flat_tuning.json revision.txt "$prior/artifacts.sha256" > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_retuned_background.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 retuned_background.json > artifacts.sha256
echo BIMOND_RETUNED_BACKGROUND_MEASURED > COMPLETE
