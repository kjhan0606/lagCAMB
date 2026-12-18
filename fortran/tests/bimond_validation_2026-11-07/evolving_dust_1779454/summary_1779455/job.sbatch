#!/bin/bash
#SBATCH --job-name=rar-evol-sum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_summary_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
root=$base/bimond_evolving_summary_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:fortran/tests/bimond_evolving_summary.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:fortran/tests/bimond_evolving_summary.py" > summarize.py
[[ $2 =~ ^[0-9]+$ ]]
parent=$base/bimond_evolving_dust_$2
grep -Fxq BIMOND_EVOLVING_DUST_MEASURED "$parent/COMPLETE"
(cd "$parent";sha256sum --strict --status -c artifacts.sha256 source.sha256)
ln -s "$parent" parent
sha256sum "$parent"/{artifacts.sha256,case_*.json} summarize.py > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB summarize.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.csv report.txt > artifacts.sha256
echo "EVOLVING_SUMMARY_COMPLETE $2" > COMPLETE
