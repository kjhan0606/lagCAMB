#!/bin/bash
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
d=$base/bimond_signs_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
cp "$0" job.sbatch
p=$base/bimond_fixed_jet_1772639
(cd "$p"; sha256sum --strict --status -c artifacts.sha256)
cp "$p/fixed_jet.json" .
/home/kjhan/miniconda3/bin/python3 - <<'PY' | tee signs.txt
import json,collections,decimal
rows=json.load(open("fixed_jet.json"))
print(collections.Counter(r["status"] for r in rows))
totals=collections.Counter()
for r in rows:
    if r["status"]!="candidate": continue
    tests = r["tests"]
    assert set(tests)=={"10","100","1000"}
    def positive(key):
        return all(t["status"]=="regular" and t[key][:2]==[0,0] and decimal.Decimal(t[key][2])>0 for t in tests.values())
    flags=[positive(k) for k in ("scalar_kinetic","tensor_kinetic","tensor_gradient")]
    totals[tuple(flags)]+=1
    print(*(r[k] for k in ("geometry","branch","trace","sq","root")),flags)
print(totals)
PY
sha256sum job.sbatch fixed_jet.json signs.txt > results.sha256
