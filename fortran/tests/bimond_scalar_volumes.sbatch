#!/bin/bash
#SBATCH --job-name=rar-bimond-vol
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_volumes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_volumes_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?Pass full commit hash}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
runner=fortran/tests/bimond_scalar_volumes.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
base=/gpfs/kjhan/RAR_QUMOND
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/bimond_scalar_volumes_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
printf 'two fixed jets, symbolic scalar inertia, no snapshots or backups, free_bytes=%s\n' "$free" > output_policy.txt
verify=fortran/tests/verify_bimond_scalar_volumes.py
files=("$runner" "$verify" camb/bimond_{scalar,symbolic}.py fortran/tests/verify_bimond_scalar_{operator,band}.py fortran/tests/test_bimond_scalar_band.py)
files+=(fortran/tests/bimond_validation_2026-11-07/scalar_constraints.json)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB)
"${python[@]}" -c 'import sys, mpmath, sympy; print(sys.version, mpmath.__version__, sympy.__version__)' > versions.txt
"${python[@]}" -m unittest discover -s fortran/tests -p test_bimond_scalar_band.py -v > tests.log 2>&1
"${python[@]}" "$verify" > progress.log
sha256sum -c source.sha256
sha256sum source.sha256 revision.txt versions.txt output_policy.txt scalar_volumes.json tests.log progress.log > artifacts.sha256
echo BIMOND_SCALAR_VOLUMES_MEASURED > COMPLETE
