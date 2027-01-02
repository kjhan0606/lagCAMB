#!/bin/bash
#SBATCH --job-name=rar-bimond-shared-dust
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_shared_dust_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_shared_dust_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
runner=fortran/tests/bimond_shared_dust.sbatch
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
cmp "$0" <(git -C "$repo" show "$revision:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 16*1024*1024 ))
root=$base/analysis/bimond_shared_dust_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$revision" >revision.txt
echo "Symbolic contraction of the ten scalar equations with two dust fluids. Zero simulation snapshots and backups. Free bytes $free." >policy.txt
sources=($runner camb/bimond_symbolic.py camb/bimond_shared_dust.py camb/bimond_scalar.py fortran/tests/test_bimond_shared_dust.py fortran/tests/verify_bimond_shared_dust.py)
git -C "$repo" archive "$revision" "${sources[@]}" | tar -xf -
lag=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
pin=c82f9ca789f09f567d593880977b413bfc9d45bd
export BIMOND_LAGRAMSES="$root/lagRamses"
mkdir -p "$BIMOND_LAGRAMSES/tests/bimond"
git -C "$lag" show "$pin:tests/bimond/current_units.py" >lagRamses/tests/bimond/current_units.py
printf '%s\n' "$pin" >lagRamses/revision.txt
sha256sum revision.txt policy.txt "${sources[@]}" lagRamses/{revision.txt,tests/bimond/current_units.py} >source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB fortran/tests/test_bimond_shared_dust.py -v >tests.txt 2>&1
grep -Fxq OK tests.txt
srun --ntasks=1 --cpus-per-task=1 /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/verify_bimond_shared_dust.py >constraint.json
sha256sum --strict --status -c source.sha256
sha256sum source.sha256 tests.txt constraint.json >artifacts.sha256
echo BIMOND_SHARED_DUST_VERIFIED >COMPLETE
