#!/bin/bash
#SBATCH --job-name=rar-dust-summary
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
root=$base/bimond_dust_summary_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:fortran/tests/bimond_dust_summary.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:fortran/tests/bimond_dust_summary.py" > summarize.py
if [[ $2 == prior ]];then
    parent=$base/bimond_fixed_spectrum_1772709
    cmp "$parent/artifacts.sha256" <(git -C "$repo" show "$1:fortran/tests/bimond_validation_2026-11-07/fixed_spectrum_1772709/artifacts.sha256")
    grep -Fxq BIMOND_FIXED_SPECTRUM_MEASURED "$parent/COMPLETE"
elif [[ $2 =~ ^[0-9]+$ ]];then
    parent=$base/bimond_fixed_dust_$2
    grep -Fxq BIMOND_FIXED_DUST_MEASURED "$parent/COMPLETE"
    cmp "$parent/prior.json" <(git -C "$repo" show "$1:fortran/tests/bimond_validation_2026-11-07/fixed_spectrum_1772709/spectrum.json")
    touch projected
else exit 2;fi
(cd "$parent";sha256sum --strict --status -c artifacts.sha256 source.sha256)
ln -s "$parent/spectrum.json" .
sha256sum "$parent"/{artifacts.sha256,spectrum.json} summarize.py > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB summarize.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.csv report.txt > artifacts.sha256
echo "DUST_SUMMARY_COMPLETE $2" > COMPLETE
