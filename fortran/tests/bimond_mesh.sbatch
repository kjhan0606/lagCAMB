#!/bin/bash
#SBATCH --job-name=rar-bimond-mesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_mesh_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:fortran/tests/bimond_mesh.sbatch")
out=$base/bimond_mesh_$SLURM_JOB_ID
mkdir "$out";cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for id in 1780609 1780860;do
    src=$base/bimond_gauss4_$id
    (cd "$src";grep -Fxq BIMOND_GAUSS4_MEASURED COMPLETE;sha256sum --strict --status -c source.sha256 artifacts.sha256)
    sha256sum "$src"/{artifacts.sha256,source.sha256,gauss4.json,case_01.json} >> inputs.sha256
    ln -s "$src" "$id"
done
cmp 1780609/case_01.json 1780860/case_01.json
/home/kjhan/miniconda3/bin/python -IsB - > comparison.json <<'PY'
import json
from decimal import Decimal as D
from pathlib import Path

def value(x):
    x = D(x)
    assert x.is_finite() and x >= 0
    return x

grid = {}
for job, grading in (("1780609", 1), ("1780860", 3)):
    data = json.loads(Path(job, "gauss4.json").read_text())
    assert (data["candidate"], data["k"], data["stages"], D(data["end"])) == (1, 10000, 4, D("1e-5"))
    assert len(data["measurements"]) == 4
    for count, row in zip((4, 8, 16, 32), data["measurements"], strict=True):
        assert row == json.loads(Path(job, f"refinement_{count}.json").read_text())
        assert row["steps"] == count and row.get("grading", 1) == grading
        if grading == 3:
            assert D(row["first_step"]) == D(data["end"]) / count**3
        assert max(value(row[k]) for k in ("initial_rhs_equations", "initial_rhs_kinematics")) < D("1e-30")
        samples = row["common_grid"]
        times = [D(x["time"]) for x in samples]
        assert len(set(times)) == 20 and times == sorted(times) and times[0] == 0 and times[-1] == D("1e-5")
        if not grid:
            reference = times, data["shift"]
        assert reference == (times, data["shift"])
        record = {key: value(row[key]) for key in ("max_constraint", "max_dense_defect", "max_linear_residual")}
        for key in ("equations", "kinematics"):
            record["initial_" + key] = value(samples[0][key])
            record["max_later_" + key] = max(value(x[key]) for x in samples[1:])
        if count > 4:
            changes = list(map(value, row["changes"]))
            assert len(changes) == 20 and max(changes) == value(row["max_change"])
            assert changes[-1] == value(row["endpoint_change"])
            record.update(max_change=max(changes), endpoint_change=changes[-1])
        grid.setdefault(count, {})[grading] = record
for item in grid.values():
    item["graded_over_uniform"] = {key: val/item[1][key] for key,val in item[3].items() if item[1][key]}
print(json.dumps(grid, indent=2, default=str))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 comparison.json > artifacts.sha256
echo MESH_COMPARISON_VERIFIED > COMPLETE
