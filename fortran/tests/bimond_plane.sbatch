#!/bin/bash
#SBATCH --job-name=rar-bimond-plane
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_plane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_plane_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.12
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
runner=fortran/tests/bimond_plane.sbatch
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_NODE == 1024 ]]
cmp "$0" <(git -C "$repo" show "$rev:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/bimond_plane_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
archive=fortran/tests/bimond_validation_2026-11-07
files=("$runner" camb/bimond_plane.py camb/tests/bimond_plane_test.py fortran/tests/verify_bimond_plane.py
    "$archive/kinetic_crossing_1779696/case_00.json"
    "$archive/retuned_background_1781288_1781315/retuned_background.json"
    "$archive/static_response_1782042/static_response.json"
    "$archive/crosscode_plane_1782087/crosscode_plane.json")
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp "${files[@]: -4}" .
printf '%s\n' "$rev" >revision.txt
printf '%s\n' 'Periodic static plane responses. No time evolution, snapshots, initial conditions or backups.' >policy.txt
sha256sum --check --strict <<'HASHES'
c782f3d7b242ced2f5b441bd71c4ce4cd68e38faf98d599b155b8d41949fbcdf  case_00.json
c6e9ffc7a4604f4a67e8ffa3beaa3348cf91971edb1311d0cb4ba9da5d46bc09  retuned_background.json
87f6d24fefebc5ef2c049ceec15ac4b836192b1963a219fb538b67c56e20c407  static_response.json
050333a6ec80ae5c11f59e0c0fff34d41a37472385ebbffcd5012059f6930783  crosscode_plane.json
HASHES
sha256sum "${files[@]}" case_00.json retuned_background.json static_response.json crosscode_plane.json \
    revision.txt policy.txt >source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
# Use the same absolute NumPy installation as the archived static controls.
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB -c 'import sys, numpy; print(sys.executable, sys.version, numpy.__version__)' >environment.txt
"$py" -IsB camb/tests/bimond_plane_test.py -v
"$py" -IsB fortran/tests/verify_bimond_plane.py
sha256sum --check --strict --status source.sha256
sha256sum source.sha256 policy.txt environment.txt revision.txt plane.json >artifacts.sha256
echo BIMOND_PLANE_VERIFIED >COMPLETE
