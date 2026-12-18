#!/bin/bash
#SBATCH --job-name=rar-gauss4-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_gauss4_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_gauss4_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/code/lagCAMB
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$1:fortran/tests/bimond_gauss4_audit.sbatch")
src=$base/bimond_gauss4_1780352
out=$base/bimond_gauss4_audit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" audit.sbatch
echo "$1" > audit_revision.txt
(cd "$src";sha256sum --strict --status -c source.sha256)
test "$(cat "$src/revision.txt")" = "$(git -C "$repo" rev-parse 17b20fe)"
cp "$src"/{revision.txt,source.sha256,unittest.log,gauss4.json} .
grep -Fxq OK unittest.log
/home/kjhan/miniconda3/bin/python -IsB - > summary.json <<'PY'
import json
from decimal import Decimal as D
from pathlib import Path

data = json.loads(Path("gauss4.json").read_text())
assert data["candidate"] == 1 and int(data["k"]) == 10000 and data["stages"] == 4
assert D(data["end"]) == D("1e-5")
assert len(data["shift"]) == 12 and D(data["shift"][0]) < 0 < D(data["shift"][2])
rows = data["measurements"]
assert [row["steps"] for row in rows] == [1, 2, 4]
summary = []
for row in rows:
    grid = row["common_grid"]
    indices = (0, 1, 2, 3, 5, 9, 13, 17, 21, 25, 29, 32)
    assert [D(x["time"]) for x in grid] == [D("1e-5") * i / 32 for i in indices]
    result = {key: value for key, value in row.items() if key != "common_grid"}
    for key in ("equations", "kinematics"):
        samples = [D(x[key]) for x in grid]
        assert all(x.is_finite() and x >= 0 for x in samples)
        result[key] = str(max(samples))
    assert all(D(v).is_finite() and D(v) >= 0 for v in result.values())
    assert D(result["max_linear_residual"]) <= D("1e-30")
    summary.append(result)
print(json.dumps(summary, indent=2))
PY
cmp gauss4.json "$src/gauss4.json"
sha256sum audit.sbatch audit_revision.txt revision.txt source.sha256 unittest.log gauss4.json summary.json > artifacts.sha256
echo BIMOND_GAUSS4_INDEPENDENT_AUDIT > COMPLETE
