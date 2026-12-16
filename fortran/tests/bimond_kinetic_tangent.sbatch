#!/bin/bash
#SBATCH --job-name=rar-bimond-tangent
#SBATCH --partition=normal
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_tangent_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_tangent_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
checkpoint=$analysis/bimond_coupled_1764167
checkpoint_revision=a3e7c504d5ad9eb402886d6301ae81473836bce0
revision=${1:?full Git revision}
runner=fortran/tests/bimond_kinetic_tangent.sbatch
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
test "$(cat "$checkpoint/revision.txt")" = "$checkpoint_revision"
test -f "$checkpoint/COMPLETE"
case_id=${SLURM_ARRAY_TASK_ID:?}
root=$analysis/bimond_kinetic_tangent_${SLURM_ARRAY_JOB_ID:?}_$case_id
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$checkpoint_revision" > checkpoint_revision.txt
printf '%s\n' "$case_id" > case.txt
awk '$2 == "coupled.json" || $2 == "coupled_k5.json"' "$checkpoint/artifacts.sha256" > checkpoint.sha256
test "$(wc -l < checkpoint.sha256)" -eq 2
(cd "$checkpoint" && sha256sum -c "$root/checkpoint.sha256")
inputs=(camb/bimond_{history,scalar,symbolic}.py
    fortran/tests/{bimond_chart_step,bimond_kinetic_band,verify_bimond_coupled_twin}.py
    fortran/tests/verify_bimond_{scalar_history,scalar_operator}.py)
for input in "${inputs[@]}"; do
    test "$(git -C "$repo" rev-parse "$revision:$input")" = "$(git -C "$repo" rev-parse "$checkpoint_revision:$input")"
done
files=("${inputs[@]}" "$runner" fortran/tests/bimond_kinetic_{transport,tangent}.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/bimond_kinetic_tangent.py "$checkpoint" --case "$case_id"
sha256sum -c --status source.sha256
sha256sum revision.txt checkpoint_revision.txt case.txt checkpoint.sha256 source.sha256 kinetic_tangent.json > artifacts.sha256
printf 'Checked tangent initial data on one registered fixture.\n' > COMPLETE
