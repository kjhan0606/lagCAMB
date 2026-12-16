#!/bin/bash
#SBATCH --job-name=rar-bimond-kinetic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_transport_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_kinetic_transport_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
checkpoint=$analysis/bimond_coupled_1764167
checkpoint_revision=a3e7c504d5ad9eb402886d6301ae81473836bce0
revision=${1:?full Git revision}
runner=fortran/tests/bimond_kinetic_transport.sbatch
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
test "$(cat "$checkpoint/revision.txt")" = "$checkpoint_revision"
test -f "$checkpoint/COMPLETE"
root=$analysis/bimond_kinetic_transport_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$checkpoint_revision" > checkpoint_revision.txt
awk '$2 == "coupled.json" || $2 == "coupled_k5.json"' "$checkpoint/artifacts.sha256" > checkpoint.sha256
test "$(wc -l < checkpoint.sha256)" -eq 2
(cd "$checkpoint" && sha256sum -c "$root/checkpoint.sha256")
inputs=(camb/bimond_{history,scalar,symbolic}.py
    fortran/tests/{bimond_chart_step,bimond_kinetic_band,verify_bimond_coupled_twin}.py
    fortran/tests/verify_bimond_{scalar_history,scalar_operator}.py)
for input in "${inputs[@]}"; do
    test "$(git -C "$repo" rev-parse "$revision:$input")" = "$(git -C "$repo" rev-parse "$checkpoint_revision:$input")"
done
files=("${inputs[@]}" "$runner" fortran/tests/bimond_kinetic_transport.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    fortran/tests/bimond_kinetic_transport.py "$checkpoint"
sha256sum -c --status source.sha256
sha256sum revision.txt checkpoint_revision.txt checkpoint.sha256 source.sha256 kinetic_transport.json > artifacts.sha256
printf 'Checked both fixture branches and both archived wavenumbers.\n' > COMPLETE
