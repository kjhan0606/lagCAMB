#!/bin/bash
#SBATCH --job-name=rar-bimond-vector-shared
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coincident_vector_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coincident_vector_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
runner=fortran/tests/bimond_coincident_vector.sbatch
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
cmp "$0" <(git -C "$repo" show "$revision:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 16*1024*1024 ))
root=$base/analysis/bimond_coincident_vector_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$revision" >revision.txt
echo "Symbolic contraction of the full vector action and transverse dust momenta. Zero simulation snapshots and backups. Free bytes $free." >policy.txt
sources=($runner camb/bimond_symbolic.py camb/bimond_coincident.py camb/bimond_vector_matter.py fortran/tests/test_bimond_coincident.py fortran/tests/verify_bimond_coincident_vector.py)
git -C "$repo" archive "$revision" "${sources[@]}" | tar -xf -
sha256sum revision.txt policy.txt "${sources[@]}" >source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB fortran/tests/test_bimond_coincident.py -v >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/verify_bimond_coincident_vector.py >constraint.json
sha256sum --strict --status -c source.sha256
sha256sum source.sha256 tests.txt constraint.json >artifacts.sha256
echo BIMOND_COINCIDENT_VECTOR_VERIFIED >COMPLETE
