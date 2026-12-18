#!/bin/bash
#SBATCH --job-name=rar-bimond-vdust
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_matter_retuned_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_matter_retuned_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_vector_matter_retuned.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_vector_matter_retuned_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,symbolic,vector_matter}.py "$runner" fortran/tests/verify_bimond_vector_matter.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json
    fortran/tests/bimond_validation_2026-11-07/vector_retuned_1781365/vector_structure.json
    fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_00.json .
cp fortran/tests/bimond_validation_2026-11-07/vector_retuned_1781365/vector_structure.json reference_vector.json
cp fortran/tests/bimond_validation_2026-11-07/retuned_background_1781288_1781315/retuned_background.json .
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_00.json reference_vector.json retuned_background.json revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_vector_matter.py --retuned
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 vector_matter.json > artifacts.sha256
echo BIMOND_VECTOR_MATTER_RETUNED_MEASURED > COMPLETE
