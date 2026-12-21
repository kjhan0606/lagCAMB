#!/bin/bash
#SBATCH --job-name=rar-bimond-density-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_density_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_density_ic_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/code/lagCAMB
rev=$1
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/bimond_dilation_history_1803348
out=$base/bimond_matched_densities_$SLURM_JOB_ID
tests=fortran/tests
script=verify_bimond_matched_densities.py
cmp "$0" <(git -C "$repo" show "$rev:$tests/bimond_matched_densities.sbatch")
(cd "$src"; grep -Fxq BIMOND_DILATION_HISTORY_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256
 cmp job.sbatch <(git -C "$repo" show "$rev:$tests/bimond_dilation_history.sbatch")
 cmp "reference/$tests/verify_bimond_dilation_history.py" <(git -C "$repo" show "$rev:$tests/verify_bimond_dilation_history.py"))
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
mkdir reference
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src/reference"; sha256sum --strict --status -c source.sha256
 awk '{print $2}' source.sha256 | xargs cp --parents -t "$out/reference"
 cp source.sha256 "$out/reference/"
 cp "$tests/verify_bimond_dilation_history.py" "$out/reference/$tests/")
cp "$src/dilation_history.json" reference/
cd reference
sha256sum --strict --status -c source.sha256
git -C "$repo" show "$rev:$tests/$script" >"$tests/$script"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB "$tests/$script"
cd ..
cp reference/matched_densities.json .
sha256sum "$src"/{inputs,artifacts}.sha256 reference/{source.sha256,dilation_history.json} reference/$tests/{verify_bimond_dilation_history.py,"$script"} >inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch matched_densities.json >artifacts.sha256
echo BIMOND_DENSITY_MATCH_VERIFIED >COMPLETE
