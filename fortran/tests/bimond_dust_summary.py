"""Tabulate all tied fastest modes and the largest normalized ordinary response."""

import csv
import json
from decimal import Decimal
from pathlib import Path


def summarize(data, projected):
    if len(data) != 12:
        raise ValueError("Expected all 12 local candidates")
    for candidate, row in enumerate(data):
        if [point["k"] for point in row["spectrum"]] != [10, 100, 1000, 10000]:
            raise ValueError("Wavenumber set changed")
        for point in row["spectrum"]:
            modes = [[Decimal(x) for x in mode] for mode in point["modes"]]
            assert len(modes) == 14 and all(x.is_finite() for mode in modes for x in mode)
            assert all(0 <= residual <= Decimal("1e-28") for _, _, residual in modes)
            maximum = max(mode[0] for mode in modes)
            assert maximum == Decimal(point["max_real_over_k"])
            tol = Decimal("1e-22") * max(1, abs(maximum))
            growing = [i for i, m in enumerate(modes) if m[0] > tol]
            fastest = [i for i, m in enumerate(modes) if maximum - m[0] <= tol]
            record = dict(
                candidate=candidate,
                k=point["k"],
                growing=len(growing),
                tied=len(fastest),
                max_real_over_k=maximum,
                max_abs_imag_at_peak=max(abs(modes[i][1]) for i in fastest),
            )
            if projected:
                values = [{key: Decimal(x) for key, x in v.items()} for v in point["projections"]]
                assert len(values) == len(modes) and all(x.is_finite() and x >= 0 for v in values for x in v.values())
                for v in values:
                    # Necessary triangle bounds, including for complex modes.
                    a, b = v["ordinary_shift_term"], v["ordinary_volume_term"]
                    d = v["ordinary_density_rate"]
                    eps = Decimal("1e-23") * max(1, a, b, d)
                    assert abs(a - b) - eps <= d <= a + b + eps
                    t = v["twin_count_rate"]
                    assert abs(d - t) - eps <= v["relative_current"] <= d + t + eps
                for key in ("ordinary_density_rate", "twin_proper_rate", "relative_current"):
                    record["peak_min_" + key] = min(values[i][key] for i in fastest)
                    record["peak_max_" + key] = max(values[i][key] for i in fastest)
                if growing:
                    best = max(growing, key=lambda i: values[i]["ordinary_density_rate"])
                    record["largest_ordinary_rate_growing"] = values[best]["ordinary_density_rate"]
                    record["real_over_k_at_largest_response"] = modes[best][0]
                else:
                    record.update(largest_ordinary_rate_growing=None, real_over_k_at_largest_response=None)
            yield record


if __name__ == "__main__":
    rows = list(summarize(json.loads(Path("spectrum.json").read_text()), Path("projected").exists()))
    with Path("summary.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for k in (10, 100, 1000, 10000):
        subset = [r for r in rows if r["k"] == k]
        print(
            k,
            "cases growing",
            sum(r["growing"] > 0 for r in subset),
            "oscillatory peak",
            sum(r["max_abs_imag_at_peak"] > Decimal("1e-20") for r in subset),
        )
        for key in ("growing", "max_real_over_k", "peak_min_ordinary_density_rate", "peak_min_twin_proper_rate"):
            if key in subset[0]:
                samples = [r[key] for r in subset]
                print(key, float(min(samples)), float(max(samples)))
