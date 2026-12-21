#!/bin/bash
#SBATCH --job-name=rar-bimond-dust-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_clock_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=${1:?source revision}
tests=fortran/tests
archive=$tests/bimond_validation_2026-11-07
out=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_dust_clock_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:$tests/bimond_dust_clock.sbatch")
git -C "$repo" show "$rev:$tests/verify_bimond_dust_clock.py" >verify.py
git -C "$repo" show "$rev:$archive/kinetic_crossing_1779696/case_00.json" >case_00.json
git -C "$repo" show "$rev:$archive/retuned_currents_1802351/currents.json" >currents.json
git -C "$repo" show "$rev:$archive/retuned_growth_1802189/retuned_growth.json" >retuned_growth.json
git -C "$repo" show "$rev:$archive/retuned_growth_1802189/source.sha256" | awk '$2=="case_00.json"' >sources.sha256
for run in retuned_currents_1802351 retuned_growth_1802189; do
    git -C "$repo" show "$rev:$archive/$run/artifacts.sha256" | awk '$2=="currents.json" || $2=="retuned_growth.json"' >>sources.sha256
done
test "$(wc -l <sources.sha256)" = 3
sha256sum --strict --quiet -c sources.sha256
echo "$rev" >revision.txt
python3 -IB verify.py >clocks.json
sha256sum verify.py job.sbatch revision.txt sources.sha256 clocks.json >artifacts.sha256
echo BIMOND_DUST_CLOCK_VERIFIED >COMPLETE
