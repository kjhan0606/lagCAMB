"""Recover signed interval-mean coordinate currents from long-wave dust number conservation."""

import json
import sys
from decimal import Decimal, localcontext
from pathlib import Path

D = Decimal


def twin_number_change(row):
    return (
        D(row["twin_delta"])
        + 2 * D(row["twin_transverse_curvature_change"])
        + D(row["twin_longitudinal_curvature_change"])
    )


def currents(k, start, end):
    # For a cosine number contrast and a sine coordinate velocity, dN/dtau = -k v.
    width = k * (D(end["tau"]) - D(start["tau"]))
    if width <= 0:
        raise ValueError("Expected a positive wavenumber and elapsed time")
    ordinary = -(D(end["integrated_number_change"]) - D(start.get("integrated_number_change", 0))) / width
    ordinary_from_density = -(D(end["ordinary_number"]) - D(start["ordinary_number"])) / width
    twin = -(twin_number_change(end) - twin_number_change(start)) / width
    return dict(
        ordinary_flux_mean=ordinary,
        ordinary_count_mean=ordinary_from_density,
        twin_count_mean=twin,
        twin_minus_ordinary=twin - ordinary,
        ordinary_closure_in_current_units=abs(ordinary_from_density - ordinary),
    )


def summarize(records):
    result = []
    if [D(item["k"]) for item in records] != [D("0.01"), D("0.001")]:
        raise ValueError("Unexpected set of wavenumbers")
    for item in records:
        start, mid, end = item["rows"]
        k = D(item["k"])
        if [D(row["tau"]) for row in (start, mid, end)] != [0, D("0.002"), D("0.004")]:
            raise ValueError("Unexpected sampling of conformal time")
        for row in (start, mid, end):
            number = D(row["ordinary_delta"]) + 3 * (1 + D(row["ordinary_curvature_change"]))
            if abs(number - D(row["ordinary_number"])) > D("1e-42"):
                raise ValueError("Ordinary coordinate number and curvature conventions disagree")
        full = currents(k, start, end)
        closure = D(end["continuity_error"]) / (k * D(end["tau"]))
        if abs(closure - full["ordinary_closure_in_current_units"]) > D("1e-35"):
            raise ValueError("Flux reconstruction disagrees with archived continuity residual")
        slip = [D(row["twin_minus_ordinary_current"]) for row in (start, mid, end)]
        simpson = (slip[0] + 4 * slip[1] + slip[2]) / 6
        result.append(
            dict(
                k=k,
                halves=[currents(k, start, mid), currents(k, mid, end)],
                full=full,
                relative_current_simpson=simpson,
                relative_current_time_resolution=D(
                    item["absolute_time_resolution_errors"]["twin_minus_ordinary_current"]
                ),
            )
        )
    return result


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 70
        report = summarize(json.loads(Path(sys.argv[1]).read_text()))
        Path(sys.argv[2]).write_text(json.dumps(report, default=str, indent=2) + "\n")
