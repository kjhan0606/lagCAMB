#!/bin/bash
#SBATCH --job-name=rar-bimond-band
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_band_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_band_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?Pass full commit hash}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
runner=fortran/tests/run_bimond_scalar_band.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
base=/gpfs/kjhan/RAR_QUMOND
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/bimond_scalar_band_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
printf 'two fixed jets, symbolic scalar inertia, no snapshots or backups, free_bytes=%s\n' "$free" > output_policy.txt
verify=fortran/tests/verify_bimond_scalar_band.py
files=("$runner" "$verify" camb/bimond_{scalar,symbolic}.py fortran/tests/verify_bimond_scalar_operator.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
"${python[@]}" -c 'import sys, mpmath, sympy; print(sys.version, mpmath.__version__, sympy.__version__)' > versions.txt
"${python[@]}" "$verify" > band.json
sha256sum -c source.sha256
sha256sum source.sha256 revision.txt versions.txt output_policy.txt band.json > artifacts.sha256
touch COMPLETE
