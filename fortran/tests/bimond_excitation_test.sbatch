#!/bin/bash
#SBATCH --job-name=rar-excite-test
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_excitation_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_excitation_test_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?full Git revision}
runner=fortran/tests/bimond_excitation_test.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$analysis/bimond_excitation_test_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$analysis"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
files=(fortran/tests/test_bimond_excitation.py camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{fixed_spectrum,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/test_bimond_excitation.py > report.txt
grep -Fxq BIMOND_EXCITATION_CONTROLS_PASS report.txt
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 report.txt > artifacts.sha256
echo BIMOND_EXCITATION_TEST_VERIFIED > COMPLETE
