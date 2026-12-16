#!/bin/bash
#SBATCH --job-name=rar-bimond-joint-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_joint_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_joint_force_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:fortran/tests/bimond_joint_force.sbatch")
source=$base/analysis/bimond_coupled_1764167
memory=$base/analysis/bimond_current_memory_1764833
(cd "$source"; grep -Fxq a3e7c504d5ad9eb402886d6301ae81473836bce0 revision.txt
 sha256sum --strict --status -c artifacts.sha256 source.sha256)
(cd "$memory"; grep -Fxq BIMOND_CURRENT_MEMORY_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
run=$base/analysis/bimond_joint_force_$SLURM_JOB_ID
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" fortran/tests/{bimond_joint_force,bimond_chart_step,bimond_current_memory,bimond_fixed_radiation,verify_bimond_scalar_history}.py | tar xf -
sha256sum "$source"/{artifacts.sha256,coupled.json,coupled_k5.json,two_scales.json} \
    "$memory"/{artifacts.sha256,current_memory.csv} revision.txt job.sbatch fortran/tests/*.py > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 --cpus-per-task=1 /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/bimond_joint_force.py "$source" "$memory/current_memory.csv"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 joint_force.csv > artifacts.sha256
echo BIMOND_JOINT_FORCE_VERIFIED > COMPLETE
