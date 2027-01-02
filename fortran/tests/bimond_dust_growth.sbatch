#!/bin/bash
#SBATCH --job-name=rar-bimond-dust-growth
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_growth_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
runner=fortran/tests/bimond_dust_growth.sbatch
parent_id=$2
[[ $# == 2 && $parent_id =~ ^[1-9][0-9]*$ && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
cmp "$0" <(git -C "$repo" show "$revision:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 16*1024*1024 ))
root=$base/analysis/bimond_dust_growth_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$revision" >revision.txt
echo "Symbolic contraction of the leading nonlinear lapse term on the regular dust solution. Zero simulation snapshots and backups. Free bytes $free." >policy.txt
sources=($runner camb/bimond_symbolic.py camb/bimond_dust_growth.py camb/bimond_shared_dust.py fortran/tests/test_bimond_dust_growth.py fortran/tests/verify_bimond_dust_growth.py)
git -C "$repo" archive "$revision" "${sources[@]}" | tar -xf -
prior=$base/analysis/bimond_shared_dust_$parent_id
(
    cd "$prior"
    test ! -e FAILED
    grep -Fxq BIMOND_SHARED_DUST_VERIFIED COMPLETE
    grep -Fxq "$revision" revision.txt
    sha256sum --strict --status -c artifacts.sha256 source.sha256
    cmp camb/bimond_symbolic.py "$root/camb/bimond_symbolic.py"
    cmp camb/bimond_shared_dust.py "$root/camb/bimond_shared_dust.py"
    cmp fortran/tests/verify_bimond_shared_dust.py <(git -C "$repo" show "$revision:fortran/tests/verify_bimond_shared_dust.py")
)
sha256sum "$prior"/{COMPLETE,artifacts.sha256,constraint.json} >parents.sha256
sha256sum parents.sha256 revision.txt policy.txt "${sources[@]}" >source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB fortran/tests/test_bimond_dust_growth.py -v >tests.txt 2>&1
srun --ntasks=1 --cpus-per-task=1 /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/verify_bimond_dust_growth.py >constraint.json
sha256sum --strict --status -c source.sha256 parents.sha256
sha256sum source.sha256 tests.txt constraint.json >artifacts.sha256
echo BIMOND_DUST_GROWTH_VERIFIED >COMPLETE
