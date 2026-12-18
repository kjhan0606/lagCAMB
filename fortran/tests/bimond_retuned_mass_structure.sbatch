#!/bin/bash
#SBATCH --job-name=rar-bimond-massstruct
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_mass_structure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_mass_structure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?pinned revision}
test "$#" = 1
runner=fortran/tests/bimond_retuned_mass_structure.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_retuned_mass_structure_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{retuned_mass_structure,fixed_jet,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
    fortran/tests/bimond_validation_2026-11-07/vector_counterexample_background_1781961/vector_counterexample_background.json)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp fortran/tests/bimond_validation_2026-11-07/vector_counterexample_background_1781961/vector_counterexample_background.json .
echo "$rev" > revision.txt
sha256sum "${files[@]}" vector_counterexample_background.json revision.txt > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_retuned_mass_structure.py
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 retuned_mass_structure.json > artifacts.sha256
echo BIMOND_RETUNED_MASS_STRUCTURE_MEASURED > COMPLETE
