#!/bin/bash
#SBATCH --job-name=rar-bimond-vector
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_structure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_vector_structure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
candidate=${2:-1}
[[ $candidate == 0 || $candidate == 1 ]]
runner=fortran/tests/bimond_vector_structure.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$base/bimond_vector_structure_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,symbolic}.py "$runner" fortran/tests/verify_bimond_vector_structure.py
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json
    fortran/tests/bimond_validation_2026-11-07/vector_unfixed_1780542/vector_structure.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/case_0{0,1}.json .
cp fortran/tests/bimond_validation_2026-11-07/vector_unfixed_1780542/vector_structure.json reference_vector.json
echo "$rev" > revision.txt
sha256sum "${files[@]}" case_0{0,1}.json reference_vector.json revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_vector_structure.py "$candidate"
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 vector_structure.json > artifacts.sha256
echo BIMOND_VECTOR_STRUCTURE_MEASURED > COMPLETE
