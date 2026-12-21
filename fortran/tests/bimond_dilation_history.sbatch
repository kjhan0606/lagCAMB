#!/bin/bash
#SBATCH --job-name=rar-bimond-dil-evolve
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:59:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dil_evolve_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_dil_evolve_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=$1
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/bimond_retuned_growth_1802189
out=$base/bimond_dilation_history_$SLURM_JOB_ID
tests=fortran/tests
archive=$tests/bimond_validation_2026-11-07/retuned_growth_1802189
cmp "$0" <(git -C "$repo" show "$rev:$tests/bimond_dilation_history.sbatch")
(cd "$src"; for file in COMPLETE artifacts.sha256 source.sha256; do cmp "$file" <(git -C "$repo" show "$rev:$archive/$file"); done
 sha256sum --strict --status -c artifacts.sha256 source.sha256)
parent_id=${2:?verified initial dilation job}
parent_rev=${3:?revision of initial dilation job}
[[ $parent_id =~ ^[0-9]+$ && $parent_rev =~ ^[0-9a-f]{40}$ ]]
parent=$base/bimond_long_dilation_$parent_id
(cd "$parent"
 grep -Fxq BIMOND_LONG_DILATION_VERIFIED COMPLETE
 grep -Fxq "$parent_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$rev:$tests/bimond_long_dilation.sbatch")
 cmp reference/"$tests"/verify_bimond_long_dilation.py <(git -C "$repo" show "$rev:$tests/verify_bimond_long_dilation.py")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
mkdir reference
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"; awk '{print $2}' source.sha256 | xargs cp --parents -t "$out/reference"
 cp retuned_growth.json artifacts.sha256 source.sha256 "$out/reference/")
cp "$parent/long_dilation.json" reference/
cd reference
sha256sum --strict --status -c artifacts.sha256 source.sha256
git -C "$repo" show "$rev:$tests/verify_bimond_dilation_history.py" >"$tests/verify_bimond_dilation_history.py"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB "$tests/verify_bimond_dilation_history.py"
cd ..
cp reference/dilation_history.json .
sha256sum reference/long_dilation.json "$parent/artifacts.sha256" reference/{artifacts,source}.sha256 reference/$tests/verify_bimond_dilation_history.py >inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch dilation_history.json >artifacts.sha256
echo BIMOND_DILATION_HISTORY_VERIFIED >COMPLETE
