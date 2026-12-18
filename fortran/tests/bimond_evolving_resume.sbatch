#!/bin/bash
#SBATCH --job-name=rar-evol-resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_evolving_resume_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
id=1779147
parent=$base/bimond_evolving_dust_$id
runner=fortran/tests/bimond_evolving_resume.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
case "$2" in
    test) workers=0; label=resume_test ;;
    resume)
        state=$(sacct -X -j "$id" -nP -o State)
        [[ "$state" == TIMEOUT ]] || { echo "Expected TIMEOUT, saw $state";exit 1; }
        workers=$SLURM_CPUS_PER_TASK;label=dust ;;
    *) exit 2 ;;
esac
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
root=$base/bimond_evolving_${label}_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
test "$(cat "$parent/revision.txt")" = c5ec2a55925cbb2a2ae5806e7a380703dd0f36e7
(cd "$parent";sha256sum -c --strict --status source.sha256)
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/bimond_evolving_{summary,resume}.py
    fortran/tests/verify_bimond_{evolving_dust,fixed_spectrum,curvature_nullspace,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
for f in camb/*.py fortran/tests/verify_*.py;do cmp "$f" "$parent/$f";done
cp "$parent"/{fixed_jet.json,prior.json,output_policy.txt} .
cp "$parent/source.sha256" parent.sha256
echo "Source job $id, mode $2. No snapshots or backups." >> output_policy.txt
sha256sum "${files[@]}" fixed_jet.json prior.json parent.sha256 output_policy.txt > source.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH \
    /home/kjhan/miniconda3/bin/python -sB fortran/tests/bimond_evolving_resume.py "$parent" "$workers"
sha256sum -c --strict --status source.sha256
if [[ -s reused.sha256 ]];then sha256sum -c --strict --status reused.sha256;fi
sha256sum revision.txt source.sha256 parent.sha256 reused.sha256 case_*.json > artifacts.sha256
if [[ $2 == test ]];then
    echo RESUME_TEST_VERIFIED > COMPLETE
else
    test "$(ls case_*.json | wc -l)" = 12
    echo BIMOND_EVOLVING_DUST_MEASURED > COMPLETE
fi
