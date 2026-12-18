#!/bin/bash
#SBATCH --job-name=rar-bimond-plane
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_crosscode_plane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_crosscode_plane_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
lagr=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned lagCAMB revision}
lagrev=${2:?pinned lagRamses revision}
test "$#" = 2
runner=fortran/tests/bimond_crosscode_plane.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_crosscode_plane_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
files=("$runner" fortran/tests/verify_bimond_crosscode_plane.py)
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
mkdir lagramses
git -C "$lagr" archive "$lagrev" patch/lagRamses/bimond_rational.f90 | tar xf - -C lagramses
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$lagrev" > lagramses_revision.txt
module purge
module load gnu13
fftw=/home/kjhan/miniconda3
gfortran --version > compiler.txt
sha256sum "${files[@]}" lagramses/patch/lagRamses/bimond_rational.f90 revision.txt lagramses_revision.txt \
    compiler.txt "$fftw/include/fftw3.f03" "$fftw/lib/libfftw3.so" > source.sha256
gfortran -O2 -fcheck=all -fPIC -shared -I"$fftw/include" lagramses/patch/lagRamses/bimond_rational.f90 \
    -L"$fftw/lib" -Wl,-rpath,"$fftw/lib" -lfftw3 -o rational.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE "$fftw/bin/python" -sB \
    fortran/tests/verify_bimond_crosscode_plane.py rational.so
sha256sum --strict --status -c source.sha256
sha256sum revision.txt lagramses_revision.txt source.sha256 rational.so crosscode_plane.json > artifacts.sha256
echo BIMOND_CROSSCODE_PLANE_MEASURED > COMPLETE
