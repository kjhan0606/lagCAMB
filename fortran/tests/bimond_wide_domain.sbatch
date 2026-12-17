#!/bin/bash
#SBATCH --job-name=rar-bimond-range
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_range_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_range_%j.err
set -Eeuo pipefail

script=${1:?Pass the frozen test script}
digest=${2:?Pass the test script SHA256}
build=/gpfs/kjhan/RAR_QUMOND/builds/lagcamb_bimond_1768842
test -f "$build/COMPLETE"
printf '%s  %s\n' "$digest" "$script" | sha256sum -c -
(cd "$build" && sha256sum -c artifacts.sha256)
export PYTHONPATH="$build/source" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$build/source"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 "$script"
