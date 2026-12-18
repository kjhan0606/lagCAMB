#!/bin/bash
#SBATCH --job-name=rar-excite-sum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_excitation_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_excitation_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
root=$base/bimond_excitation_summary_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:fortran/tests/bimond_excitation_summary.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:fortran/tests/bimond_excitation_summary.py" > summarize.py
[[ $2 =~ ^[0-9]+$ ]]
parent=$base/bimond_excitation_$2
grep -Fxq BIMOND_EXCITATION_MEASURED "$parent/COMPLETE"
git -C "$repo" show "$1:fortran/tests/bimond_validation_2026-11-07/fixed_dust_1778979/spectrum.json" > dust.json
(cd "$parent";sha256sum --strict --status -c artifacts.sha256 source.sha256)
ln -s "$parent/spectrum.json" .
sha256sum "$parent"/{artifacts.sha256,spectrum.json} summarize.py dust.json > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB summarize.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.csv report.txt > artifacts.sha256
echo "EXCITATION_SUMMARY_COMPLETE $2" > COMPLETE
