#!/bin/bash
#SBATCH --job-name=rar-bimond-orthant
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_orthant_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_orthant_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_retuned_orthant.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
prior=$base/bimond_retuned_background_1781288
(cd "$prior";grep -Fxq BIMOND_RETUNED_BACKGROUND_MEASURED COMPLETE;sha256sum --strict --status -c source.sha256 artifacts.sha256)
root=$base/bimond_retuned_orthant_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=("$runner" fortran/tests/verify_bimond_retuned_orthant.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json .
cp "$prior/retuned_background.json" .
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_0{0,1}.json retuned_background.json revision.txt "$prior/artifacts.sha256" > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_retuned_orthant.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 retuned_orthant.json > artifacts.sha256
echo BIMOND_RETUNED_ORTHANT_MEASURED > COMPLETE
