#!/bin/bash
#SBATCH --job-name=rar-bimond-wave-v
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_wave_v_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_wave_v_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
case "$2" in
 dilation) src=$base/bimond_dilation_history_1803348; table=dilation_history.json; marker=BIMOND_DILATION_HISTORY_VERIFIED ;;
 matched) src=$base/bimond_matched_densities_1803432; table=matched_densities.json; marker=BIMOND_DENSITY_MATCH_VERIFIED ;;
 *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:fortran/tests/bimond_longwave_currents.sbatch")
(cd "$src"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/bimond_wave_currents_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:fortran/tests/bimond_longwave_currents.py" >measure.py
sha256sum "$src/$table" "$src/artifacts.sha256" >inputs.sha256
srun /usr/bin/python3 -I -B measure.py "$src/$table" currents.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch measure.py currents.json >artifacts.sha256
echo BIMOND_INTERVAL_CURRENTS_VERIFIED >COMPLETE
