#!/bin/bash
#SBATCH --job-name=rar-bimond-speeds
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_tensor_speeds_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_tensor_speeds_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
revision=${1:?Pass the reviewed full commit hash}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
runner=fortran/tests/run_bimond_tensor_checkpoints.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
root=/gpfs/kjhan/RAR_QUMOND/analysis/bimond_tensor_speeds_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
archive=fortran/tests/bimond_validation_2026-11-07
verify=fortran/tests/verify_bimond_tensor_vector_checkpoints.py
files=("$runner" "$verify" camb/bimond_history.py fortran/tests/verify_bimond_scalar_history.py
       "$archive"/{scalar_history.json,scalar_history_local_artifacts.sha256,tensor_vector_checkpoints.json})
git -C "$repo" archive "$revision" "${files[@]}" | tar -xf -
sha256sum "${files[@]}" > source.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B)
"${python[@]}" -c 'import sys, mpmath, sympy; print(sys.version, mpmath.__version__, sympy.__version__)' > versions.txt
"${python[@]}" "$verify" --output baseline.json
echo 'b211d3f6dfde4080036a3912e04a136759e1aa9b8479c60cacf3ccc9f3144f47  baseline.json' | sha256sum -c -
cmp baseline.json "$archive/tensor_vector_checkpoints.json"
"${python[@]}" "$verify" --characteristics --output speeds.json
"${python[@]}" - <<'PY'
import json
from decimal import Decimal
from pathlib import Path

result = json.loads(Path("speeds.json").read_text())
for case in result["cases"]:
    for sample in case["samples"]:
        slow, fast = map(Decimal, sample.pop("tensor_speed_squared_ordinary_units"))
        wslow, wfast = map(Decimal, sample.pop("ordinary_tensor_weights"))
        if not wslow > 0 or not wfast > 0:
            raise ValueError("Nonpositive serialized tensor response")
        twin = Decimal(sample.pop("twin_light_speed_squared_ordinary_units"))
        if not 0 < slow < 1 < fast < twin:
            raise ValueError("Serialized characteristic ordering failed")
if result != json.loads(Path("baseline.json").read_text()):
    raise ValueError("Adding characteristics changed the archived diagnostics")
PY
sha256sum -c source.sha256
sha256sum source.sha256 revision.txt versions.txt baseline.json speeds.json > artifacts.sha256
printf '%s\n' 'Local principal coefficients only. No physical transfer functions.' > COMPLETE
