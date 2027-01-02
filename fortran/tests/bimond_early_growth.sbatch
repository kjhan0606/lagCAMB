#!/bin/bash
#SBATCH --job-name=rar-bimond-early-growth
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_early_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_early_growth_%j.err
set -Eeuo pipefail
umask 077
module purge
module load gnu13
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
home=/home/kjhan/BackUP/rar
base=/gpfs/kjhan/RAR_QUMOND
repo=$home/code/lagCAMB
lag=$home/build/rar_qumond_amr_history_20261107
rev=$1
pin=fb25aebd4f33ddfb547a1bb0228d632a1dccba68
prior=$base/analysis/bimond_shared_dust_1924782
runner=fortran/tests/bimond_early_growth.sbatch
[[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
cmp "$0" <(git -C "$repo" show "$rev:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(( $(df -B1 --output=avail "$base" | tail -1) > 64*1024*1024 ))
root=$base/analysis/bimond_early_growth_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$rev" "$pin" >revisions.txt
sources=("$runner" camb/bimond_{shared_dust,dust_growth,early_growth}.py fortran/tests/{test,verify}_bimond_early_growth.py)
git -C "$repo" archive "$rev" "${sources[@]}" | tar -xf -
git -C "$lag" show "$pin:patch/lagRamses/bimond_shared.f90" >bimond_shared.f90
(
    cd "$prior"
    test ! -e FAILED
    grep -Fxq BIMOND_SHARED_DUST_VERIFIED COMPLETE
    grep -Fxq a20b7e61815307aa23aeb3df7ed9083653c8a0bc revision.txt
    sha256sum --strict --status -c artifacts.sha256 source.sha256
    cmp camb/bimond_shared_dust.py "$root/camb/bimond_shared_dust.py"
)
sha256sum "$prior"/{COMPLETE,constraint.json,artifacts.sha256} >parents.sha256
sha256sum revisions.txt parents.sha256 bimond_shared.f90 "${sources[@]}" >source.sha256
gfortran --version >compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -fPIC -shared bimond_shared.f90 -o shared.so
"$py" -IsB fortran/tests/test_bimond_early_growth.py -v >tests.txt 2>&1
"$py" -IsB fortran/tests/verify_bimond_early_growth.py >comparison.json
sha256sum --strict --status -c source.sha256 parents.sha256
sha256sum source.sha256 compiler.txt shared.so tests.txt comparison.json >artifacts.sha256
echo BIMOND_EARLY_GROWTH_VERIFIED >COMPLETE
