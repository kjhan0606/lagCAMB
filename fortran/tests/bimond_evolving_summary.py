"""Audit the finite-interval contrast and the resolution of the two time integrations."""

import csv
import json
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

getcontext().prec = 60


def number(value):
    x = D(value)
    if not x.is_finite():
        raise ArithmeticError("Nonfinite value")
    return x


def summarize(case):
    params = case["parameters"]
    assert case["k"] == 10000 and D(case["end_time"]) == D("1e-5")
    assert number(case["initial_leakage"]) < D("1e-38")
    assert number(case["max_energy_residual"]) < D("1e-30")
    assert number(case["max_tadpole_residual"]) < D("1e-30")
    delta = []
    for key in ("coarse", "fine"):
        run = case[key]
        assert number(run["solve_residual"]) < D("1e-30")
        flux, volume, change = map(
            number, (run["integrated_shift"], run["volume_change"], run["ordinary_contrast_change"])
        )
        assert abs(flux - volume - change) <= D("1e-40") * max(1, abs(flux), abs(volume))
        delta.append(change)
    error = number(case["absolute_difference"])
    assert abs(abs(delta[1] - delta[0]) - error) < D("1e-40") * max(1, abs(delta[1]))
    radiation = 3 * number(params["radiation_kappa"]) * number(params["radiation_rate"]) ** 4 / 4
    return dict(
        candidate=case["candidate"],
        coarse=delta[0],
        fine=delta[1],
        change_error=error,
        relative_difference=error / abs(delta[1]) if delta[1] else None,
        final_rate=number(case["fine"]["final_rates"][0]),
        radiation_over_dust=radiation / number(params["dust_density"]),
        final_min_kinetic=number(case["min_kinetic_final"]),
        constraint=number(case["max_energy_residual"]),
        dense_defect=number(case["fine"]["dense_defect"]),
    )


if __name__ == "__main__":
    rows = [summarize(json.loads(p.read_text())) for p in sorted(Path("parent").glob("case_*.json"))]
    assert [r["candidate"] for r in rows] == list(range(12))
    with open("summary.csv", "x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for key in (
        "fine",
        "relative_difference",
        "constraint",
        "final_min_kinetic",
        "radiation_over_dust",
        "dense_defect",
    ):
        values = [abs(r[key]) if key == "fine" else r[key] for r in rows if r[key] is not None]
        print(key, float(min(values)), float(max(values)))
    print(
        "same sign and within one percent",
        sum(r["fine"] * r["coarse"] > 0 and r["relative_difference"] < D(".01") for r in rows),
    )
    print("negative kinetic endpoint", [r["candidate"] for r in rows if r["final_min_kinetic"] < 0])
