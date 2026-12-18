#!/bin/bash
#SBATCH --job-name=rar-bimond-evol
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_dust_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_dust_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?full Git revision}
runner=fortran/tests/bimond_evolving_dust.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=$analysis/bimond_evolving_dust_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$analysis"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
files=(camb/bimond_{history,scalar,symbolic}.py "$runner"
    fortran/tests/verify_bimond_{evolving_dust,fixed_spectrum,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar -xf -
parent=$analysis/bimond_fixed_jet_1772639
(cd "$parent"; grep -Fxq BIMOND_FIXED_JET_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256 source.sha256)
cp "$parent/fixed_jet.json" .
cmp fixed_jet.json <(git -C "$repo" show "$rev:fortran/tests/bimond_validation_2026-11-07/fixed_jet_1772639/fixed_jet.json")
printf '%s\n' 'Time evolution at k=10000 with zero initial dust rates for the 12 local kinetic candidates. No simulation snapshots, backups, or claimed physical transfer functions.' > output_policy.txt
git -C "$repo" show "$rev:fortran/tests/bimond_validation_2026-11-07/excitation_1779040/spectrum.json" > prior.json
sha256sum "${files[@]}" output_policy.txt fixed_jet.json prior.json > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/verify_bimond_evolving_dust.py
sha256sum -c --status source.sha256
sha256sum revision.txt source.sha256 case_*.json > artifacts.sha256
echo BIMOND_EVOLVING_DUST_MEASURED > COMPLETE
