#!/bin/bash
#SBATCH --job-name=rar-bimond-clock-drift
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_clock_drift_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_clock_drift_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
tests=fortran/tests
cmp "$0" <(git -C "$repo" show "$rev:$tests/bimond_relative_density_budget.sbatch")
out=$base/bimond_clock_drift_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for d in dilation_history_1803348 matched_densities_1803432; do
    src=$base/bimond_$d
    json=${d%_*}.json
    cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:$tests/bimond_validation_2026-11-07/$d/artifacts.sha256")
    (cd "$src"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$src/$json" .
    sha256sum "$json" "$src/artifacts.sha256" >>inputs.sha256
done
git -C "$repo" show "$rev:$tests/bimond_relative_density_budget.py" >measure.py
srun env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IB measure.py dilation_history.json matched_densities.json budget.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt measure.py budget.json inputs.sha256 >artifacts.sha256
echo BIMOND_RELATIVE_DENSITY_BUDGET_VERIFIED >COMPLETE
