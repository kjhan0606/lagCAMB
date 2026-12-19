"""Validate stored initial states and compare the two independent spectrum runs."""

import csv
import json
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

getcontext().prec = 60
tol = D("1e-25")


def number(value):
    x = D(value)
    if not x.is_finite():
        raise ValueError("Nonfinite modal data")
    return x


def near(a, b):
    assert abs(a - b) <= tol * max(1, abs(a), abs(b))


def separate(a, b):
    return max(abs(a[0] - b[0]), abs(a[1] - b[1])) / max(1, abs(a[0]), abs(a[1]))


def inspect(row, prior):
    for key in ("geometry", "branch", "trace", "sq", "root"):
        assert row[key] == prior[key]
    names = row["state_fields"]
    assert len(names) == len(set(names)) == 7
    assert [point["k"] for point in row["spectrum"]] == [10, 100, 1000, 10000]
    for point, old in zip(row["spectrum"], prior["spectrum"], strict=True):
        k = point["k"]
        assert k == old["k"]
        modes = [list(map(number, mode)) for mode in point["modes"]]
        previous = [list(map(number, mode)) for mode in old["modes"]]
        assert len(modes) == len(previous) == len(old["projections"]) == 14
        peak = max(m[0] for m in modes)
        assert peak > 0
        unused = set(range(14))
        for i, (m, proj) in enumerate(zip(modes, point["projections"], strict=True)):
            j = min(unused, key=lambda j: separate(m, previous[j]))
            unused.remove(j)
            assert separate(m, previous[j]) < tol and 0 <= m[2] < tol
            if peak - m[0] > D("1e-22") * max(1, peak):
                assert "excitation" not in proj
                continue
            test = proj["excitation"]
            gap = min(separate(m, mode) for ii, mode in enumerate(modes) if i != ii)
            result = dict(
                k=k,
                mode=i,
                real=m[0],
                imag=m[1],
                relative_gap=gap,
                status=test["status"],
                restricted_norm=number(test["restricted_norm"]),
                amplitude=None,
                overlap=None,
                leakage=None,
                left_residual=None,
                ordinary_rate=number(proj["ordinary_density_rate"]),
            )
            if gap < D("1e-18"):
                result["status"] = "cluster"
            else:
                for key, value in old["projections"][j].items():
                    near(number(value), number(proj[key]))
            if result["status"] == "resolved":
                x = list(map(number, test["initial_state"]))
                assert len(x) == 14
                near(sum(z * z for z in x), D(1))
                v = dict(zip(names, x[7:], strict=True))
                near(v["D_twin"], 3 * v["zeta"])
                near(v["D_twin"], 2 * v["zetahat"] + v["ellhat"])
                a = number(test["real_amplitude"])
                norm = result["restricted_norm"]
                assert 0 < a <= norm + tol and norm <= 1 + tol and 2 * a * a >= norm * norm - tol
                overlap = number(test["left_right_overlap"])
                leakage = number(test["leakage"])
                residual = number(test["left_residual"])
                assert 0 <= leakage < tol and 0 <= residual < tol and 0 <= overlap <= 1 + tol
                if min(overlap, a, result["ordinary_rate"]) < D("1e-18"):
                    result["status"] = "small_projection"
                result.update(amplitude=a, overlap=overlap, leakage=leakage, left_residual=residual)
            yield result


new = json.loads(Path("spectrum.json").read_text())
old = json.loads(Path("dust.json").read_text())
assert len(new) == len(old) == 12
rows = [dict(candidate=i, **r) for i, pair in enumerate(zip(new, old, strict=True)) for r in inspect(*pair)]
assert len({(r["candidate"], r["k"]) for r in rows}) == 48
with Path("summary.csv").open("x") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
for k in (10, 100, 1000, 10000):
    selected = [r for r in rows if r["k"] == k]
    resolved = [r for r in selected if r["status"] == "resolved"]
    print(k, "roots", len(selected), "resolved", len(resolved), "cases", len({r["candidate"] for r in resolved}))
    if resolved:
        for key in ("restricted_norm", "amplitude", "relative_gap", "overlap", "leakage", "left_residual"):
            values = [r[key] for r in resolved]
            print(key, float(min(values)), float(max(values)))
