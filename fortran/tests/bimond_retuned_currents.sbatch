#!/bin/bash
#SBATCH --job-name=rar-bimond-current4
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_currents_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_currents_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=$1
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/bimond_retuned_growth_1802189
out=$base/bimond_retuned_currents_$SLURM_JOB_ID
tests=fortran/tests
archive=$tests/bimond_validation_2026-11-07/retuned_growth_1802189
cmp "$0" <(git -C "$repo" show "$rev:$tests/bimond_retuned_currents.sbatch")
(cd "$src"; for file in COMPLETE artifacts.sha256 source.sha256; do cmp "$file" <(git -C "$repo" show "$rev:$archive/$file"); done
 sha256sum --strict --status -c artifacts.sha256 source.sha256)
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
mkdir reference
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"; awk '{print $2}' source.sha256 | xargs cp --parents -t "$out/reference"
 cp retuned_growth.json artifacts.sha256 source.sha256 "$out/reference/")
cd reference
sha256sum --strict --status -c artifacts.sha256 source.sha256
git -C "$repo" show "$rev:$tests/verify_bimond_retuned_currents.py" >"$tests/verify_bimond_retuned_currents.py"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB "$tests/verify_bimond_retuned_currents.py"
cd ..
cp reference/currents.json .
sha256sum reference/{artifacts,source}.sha256 reference/$tests/verify_bimond_retuned_currents.py >inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch currents.json >artifacts.sha256
echo BIMOND_RETUNED_CURRENTS_VERIFIED >COMPLETE
