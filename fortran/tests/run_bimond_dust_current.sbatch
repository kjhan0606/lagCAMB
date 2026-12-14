#!/bin/bash
#SBATCH --job-name=rar-bimond-dust
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_current_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dust_current_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?Pass the reviewed full commit hash}
shift
if (( $# > 1 )) || [[ $# == 1 && $1 != --passive-twin ]]; then
    echo "Expected revision and optional --passive-twin" >&2
    exit 2
fi
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
runner=fortran/tests/run_bimond_dust_current.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_dust_current_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
archive=fortran/tests/bimond_validation_2026-11-07
verify=fortran/tests/verify_bimond_dust_current.py
files=(camb/bimond_test_current.py "$runner" "$verify" fortran/tests/verify_bimond_scalar_history.py
       "$archive"/{scalar_history.json,scalar_history_local_artifacts.sha256})
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
"${python[@]}" -c 'import sys, mpmath, sympy; print(sys.version, mpmath.__version__, sympy.__version__)' > versions.txt
"${python[@]}" "$verify" --output current.json "$@"
sha256sum -c source.sha256
sha256sum source.sha256 revision.txt versions.txt current.json > artifacts.sha256
printf '%s\n' 'Current diagnostic completed. Inspect residuals. No transfer functions.' > COMPLETE
