#!/bin/bash
#SBATCH --job-name=rar-fdm-transfers
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_transfers_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_transfers_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?Pass full lagCAMB revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
runner=fortran/tests/run_fdm_transfers.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
dep=$(git -C "$repo" rev-parse "$revision:forutils")
git -C "$repo/forutils" cat-file -e "$dep^{commit}"
base=/gpfs/kjhan/RAR_QUMOND
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/analysis/fdm_transfers_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf 'lagCAMB %s\nforutils %s\n' "$revision" "$dep" > revisions.txt
printf 'linear transfers only, no snapshots or backups, free_bytes=%s\n' "$free" > output_policy.txt
git -C "$repo" archive "$revision" camb fortran | tar -xf -
mkdir forutils
git -C "$repo/forutils" archive "$dep" | tar -xf - -C forutils
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH
gfortran --version > compiler.txt
make -C fortran -j1 python COMPILER=gfortran F90C=gfortran \
    FFLAGS='-O1 -fcheck=bounds -fPIC -cpp -ffree-line-length-none -fopenmp -MMD' > build.log 2>&1
gfortran -fcheck=all -Ifortran/Releaselib -Iforutils/Releaselib \
    fortran/tests/test_fdm_transfers.f90 fortran/Releaselib/camblib.so -o test_fdm
./test_fdm > native.log
grep -q 'FDM transfer checks passed' native.log
export RAR_FDM_EXPORT="$root"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B -m unittest -v \
    camb.tests.fdm_continuity_test camb.tests.fdm_density_gauge_test camb.tests.fdm_export_test camb.tests.fdm_transfer_test > checks.jsonl 2> tests.log
grep -qx OK tests.log
test "$(grep -c '"checks":' checks.jsonl)" -eq 8
sha256sum revisions.txt output_policy.txt compiler.txt "$runner" camb/camblib.so native.log checks.jsonl tests.log reader_modes.json density_frames.json coordinate_counts.json gravity_sources.json signed_z{99,49,19}.npz > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'FDM_TRANSFER_TESTS_COMPLETE\n' > COMPLETE
