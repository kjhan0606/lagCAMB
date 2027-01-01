#!/bin/bash
#SBATCH --job-name=rar-bimond-matter-inputs
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=12G
#SBATCH --time=00:45:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_matter_inputs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_retuned_matter_inputs_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
runner=fortran/tests/bimond_retuned_matter_inputs.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
root=$base/analysis/bimond_retuned_matter_inputs_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
fixtures=fortran/tests/bimond_validation_2026-11-07
files=(camb/bimond_{history,scalar,symbolic}.py "$runner" fortran/tests/bimond_retuned_fixture.py
       fortran/tests/verify_bimond_{retuned_matter_inputs,retuned_lapse,independent_curvatures,combined_argument,sq_interaction,trace_interaction,scalar_history,scalar_operator}.py
       "$fixtures/kinetic_crossing_1779696/case_00.json"
       "$fixtures/retuned_background_1781288_1781315/retuned_background.json"
       "$fixtures/retuned_growth_1802189/retuned_growth.json")
git -C "$repo" archive "$rev" "${files[@]}" | tar xf -
cp "${files[@]: -3}" .
echo "$rev" >revision.txt
printf '%s\n' 'Two linear modes on the archived local retuned background. Zero new simulation snapshots or backups.' >policy.txt
sha256sum "${files[@]}" case_00.json retuned_background.json retuned_growth.json revision.txt policy.txt >source.sha256
echo '1da15ae952d644d9e414ab76d729d1183f9f6a89be56d10181ed588154d23b1b  retuned_growth.json' \
    | sha256sum --strict --status -c -
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=2 --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1 --label bash -c '
    case "$SLURM_PROCID" in
        0) k=10000 ;;
        1) k=100000 ;;
        *) exit 2 ;;
    esac
    exec env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB \
        fortran/tests/verify_bimond_retuned_matter_inputs.py "$k"
'
sha256sum --strict --status -c source.sha256
sha256sum revision.txt source.sha256 policy.txt matter_inputs_{10000,100000}.json >artifacts.sha256
echo BIMOND_RETUNED_MATTER_CONSTRAINTS_MEASURED >COMPLETE
