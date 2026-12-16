#!/bin/bash
#SBATCH --job-name=rar-bimond-volume
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_endpoint_volume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_endpoint_volume_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
cmp "$0" <(git -C "$repo" show "$revision:fortran/tests/bimond_endpoint_volume.sbatch")
source=$base/analysis/bimond_coupled_1764167
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 10485760
(cd "$source"; grep -Fxq a3e7c504d5ad9eb402886d6301ae81473836bce0 revision.txt
 sha256sum --strict --status -c artifacts.sha256 source.sha256)
run=$base/analysis/bimond_endpoint_volume_$SLURM_JOB_ID
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
git -C "$repo" archive "$revision" fortran/tests/{bimond_endpoint_volume,bimond_fixed_radiation,verify_bimond_scalar_history}.py | tar xf -
sha256sum "$source"/{artifacts.sha256,coupled.json,coupled_k5.json,two_scales.json} revision.txt job.sbatch fortran/tests/*.py > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_endpoint_volume.py "$source"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 endpoint_volume.csv > artifacts.sha256
echo BIMOND_ENDPOINT_VOLUME_VERIFIED > COMPLETE
