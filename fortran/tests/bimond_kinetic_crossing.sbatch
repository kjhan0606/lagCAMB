#!/bin/bash
#SBATCH --job-name=rar-kin-cross
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_crossing_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_crossing_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
id=1779147
parent=$base/bimond_evolving_dust_$id
runner=fortran/tests/bimond_kinetic_crossing.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
root=$base/bimond_kinetic_crossing_$SLURM_JOB_ID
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
git -C "$repo" show "$rev:fortran/tests/verify_bimond_kinetic_crossing.py" > fortran/tests/verify_bimond_kinetic_crossing.py
cp "$parent"/case_0{0,1}.json .
cmp case_00.json <(git -C "$repo" show "$rev:fortran/tests/bimond_validation_2026-11-07/evolving_resume_test_1779448/case_00.json")
echo "Source job $id, independent scalar kinetic checks. No snapshots or backups." >> output_policy.txt
sha256sum case_*.json fortran/tests/verify_bimond_kinetic_crossing.py "${files[@]}" fixed_jet.json prior.json parent.sha256 output_policy.txt > source.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH \
    /home/kjhan/miniconda3/bin/python -sB fortran/tests/verify_bimond_kinetic_crossing.py
sha256sum -c --strict --status source.sha256
sha256sum revision.txt source.sha256 parent.sha256 case_0{0,1}.json crossing.json > artifacts.sha256
echo KINETIC_CROSSING_VERIFIED > COMPLETE
