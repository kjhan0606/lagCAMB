#!/bin/bash
#SBATCH --job-name=rar-bimond-coupled
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coupled_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_coupled_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
ramses=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
ramses_rev=085332c0a89ee876ac6956699d493600c5c41923
revision=${1:?full Git revision}
runner=fortran/tests/run_bimond_coupled_twin.sbatch
options=()
extra=()
if [[ $# == 2 && $2 == --two-scales ]]; then
    options=(--two-scales)
    extra=(coupled_k5.json two_scales.json)
else
    test "$#" = 1
fi
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_coupled_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
files=(fortran/tests/bimond_{fixed_radiation,mesh_modes,force_memory,kinetic_band,chart_step,two_scales,particle_mix,cic_current,fourier}.py camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/verify_bimond_{scalar_history,scalar_operator,coupled_twin}.py)
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
printf '%s\n' "$ramses_rev" > ramses_revision.txt
mesh=(tests/bimond/{current_units,mesh_replay,chart_replay,compiled_chart,lattice_chart,chart_cells,chart_particles,chart_field_replay,verify_bimond_two_sector,analyze_qumond_spherical_reference}.py patch/lagRamses/bimond_chart{,_fields}.f90)
git -C "$ramses" archive "$ramses_rev" "${mesh[@]}" | tar -xf -
sha256sum "${files[@]}" "${mesh[@]}" > source.sha256
gfortran --version > compiler.txt
gfortran -std=f2008 -O2 -fcheck=all -fPIC -shared patch/lagRamses/bimond_chart{,_fields}.f90 -o chart.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/verify_bimond_coupled_twin.py "${options[@]}"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_fixed_radiation.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B tests/bimond/mesh_replay.py coupled.json > mesh_replay.json
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B tests/bimond/chart_replay.py coupled.json > chart_replay.json
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B tests/bimond/compiled_chart.py coupled.json ./chart.so > compiled_chart.json
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B tests/bimond/lattice_chart.py coupled.json ./chart.so > lattice_chart.json
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B tests/bimond/chart_field_replay.py coupled.json ./chart.so --particles > chart_field_replay.json
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_mesh_modes.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_force_memory.py
if [[ -n "${options[*]}" ]]; then
    srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fortran/tests/bimond_two_scales.py
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - "${options[@]}" <<'PYTHON' > endpoint_status.txt
import json
import sys

paths = ["chart_field_replay.json"]
if sys.argv[1:]:
    paths.append("two_scales.json")
statuses = []
for path in paths:
    with open(path) as stream:
        status = json.load(stream)["endpoint_status"]
    if status not in ("matched", "mismatch", "unresolved"):
        raise ValueError("Unexpected mesh endpoint status")
    statuses.append(status)
print(max(statuses, key=("matched", "unresolved", "mismatch").index))
PYTHON
sha256sum -c --status source.sha256
sha256sum revision.txt ramses_revision.txt source.sha256 compiler.txt chart.so compiled_chart.json lattice_chart.json chart_field_replay.json endpoint_status.txt coupled.json fixed_radiation.json mesh_replay.json chart_replay.json mesh_modes.json force_memory.json "${extra[@]}" > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'Mesh endpoint comparison %s. Coupled basis diagnostics only. No physical transfers.\n' "$(cat endpoint_status.txt)" > COMPLETE
