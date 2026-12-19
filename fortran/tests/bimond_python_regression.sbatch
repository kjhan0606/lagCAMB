#!/bin/bash
#SBATCH --job-name=rar-bimond-regress
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_python_regression_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_python_regression_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
old=$base/builds/lagcamb_bimond_1777283
rev=${1:?pinned revision}
runner=fortran/tests/bimond_python_regression.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
git -C "$repo" diff --quiet 896ed9e "$rev" -- fortran ':(exclude)fortran/tests/**' forutils
(cd "$old"; grep -F '  source/camb/camblib.so' artifacts.sha256 | sha256sum --strict --status -c -
    test -f COMPLETE
    grep -Fxq 'lagCAMB 896ed9ed47eca88429947f66f982363a8cbfe7de' source/BIMOND_SOURCE_IDENTITY.txt)
root=$base/analysis/bimond_python_regression_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
git -C "$repo" archive "$rev" camb inifiles "$runner" fortran/HighLExtrapTemplate_lenspotentialCls.dat \
    fortran/tests/{bimond_chart_step,test_bimond_chart_step,test_bimond_characteristics,verify_bimond_scalar_history,verify_bimond_tensor_vector_checkpoints}.py \
    fortran/tests/bimond_validation_2026-11-07/{scalar_history.json,scalar_history_local_artifacts.sha256} \
    fortran/tests/bimond_validation_2026-11-07/kinetic_crossing_1779696/crossing.json | tar xf -
git -C "$repo" show 2b590017e7e9fbca202d9d8b6420739842ea0511:camb/bimond_history.py > old_history.py
cp "$old/source/camb/camblib.so" camb/camblib.so
echo "$rev" > revision.txt
sha256sum camb/camblib.so revision.txt fortran/tests/bimond_python_regression.sbatch \
    camb/{bimond_history,bimond_scalar,bimond_vector_evolution}.py camb/tests/bimond*_test.py old_history.py \
    fortran/tests/{bimond_chart_step,test_bimond_chart_step,test_bimond_characteristics,verify_bimond_scalar_history,verify_bimond_tensor_vector_checkpoints}.py \
    fortran/tests/bimond_validation_2026-11-07/{scalar_history.json,scalar_history_local_artifacts.sha256} > source.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:?}
export BIMOND_TEST_REPORT="$root/bimond_background_report.json"
unset PYTHONOPTIMIZE
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB - > primitive.log <<'PY'
import sys
import mpmath as mp
import old_history
sys.path.insert(0, "camb")
import bimond_history

for precision in (40, 80):
    with mp.workdps(precision):
        for z in map(mp.mpf, ("1e-200", "-1e-200", "1e-60", "-1e-60")):
            before, after = (m.SignedRationalInteraction().jet(z) for m in (old_history, bimond_history))
            assert before[1:] == after[1:]
            print(precision, z, "old M/Z", before[0]/z, "new M/Z", after[0]/z)
            if abs(z) < mp.mpf("1e-190"):
                assert before[0] == 0 and after[0]/z == mp.mpf("0.5")
PY
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB -m unittest discover \
    -s fortran/tests -p test_bimond_characteristics.py -v > characteristics.log 2>&1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB -m unittest discover \
    -s fortran/tests -p test_bimond_chart_step.py -v > chart_step.log 2>&1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB \
    fortran/tests/verify_bimond_tensor_vector_checkpoints.py --characteristics --output tensor_vector.json
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB camb/tests/bimond_long_sum_test.py -v > long_sum.log 2>&1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB camb/tests/bimond_vector_bordered_test.py -v > vector.log 2>&1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB camb/tests/bimond_bordered_test.py -v > bordered.log 2>&1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB camb/tests/bimond_shift_crossing_test.py -v > crossing.log 2>&1
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" env -u LD_LIBRARY_PATH -u PYTHONPATH \
    /home/kjhan/miniconda3/bin/python -sB -m unittest camb.tests.bimond_test > bimond.log 2>&1
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" env -u LD_LIBRARY_PATH -u PYTHONPATH \
    /home/kjhan/miniconda3/bin/python -sB -m unittest camb.tests.camb_test > camb.log 2>&1
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 bordered.log crossing.log bimond.log camb.log bimond_background_report.json \
    primitive.log characteristics.log vector.log long_sum.log chart_step.log tensor_vector.json > artifacts.sha256
echo BIMOND_PYTHON_REGRESSION_VERIFIED > COMPLETE
