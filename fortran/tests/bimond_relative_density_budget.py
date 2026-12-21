"""Account for the change in the relative dust density on the ordinary dust slicing."""

import json
import sys
from decimal import Decimal, localcontext
from pathlib import Path

D = Decimal


def background_ratio(row):
    # Read the clock from the independent dilation run, never from the matched target residual.
    return (D(row["twin_delta"]) - D(row["twin_minus_common_density"])) / D(row["ordinary_delta"])


def budget(initial, final, r0, r1):
    o0, o1 = (D(r["ordinary_delta"]) for r in (initial, final))
    t0, t1 = (D(r["twin_delta"]) for r in (initial, final))
    s0, s1 = (D(r["twin_minus_common_density"]) for r in (initial, final))
    # Use the symmetric finite product rule. Either endpoint convention shifts
    # half of the mixed term between the two entries without changing the sum.
    density_change = (t1 - t0) - (r0 + r1) / 2 * (o1 - o0)
    ratio_change = -(r1 - r0) * (o0 + o1) / 2
    total = s1 - s0
    if total == 0 or abs(density_change + ratio_change - total) > D("1e-39") * abs(total):
        raise ValueError("Relative density change does not close against the matched solution")
    return dict(
        tau_start=initial["tau"],
        tau_end=final["tau"],
        ratio_start=r0,
        ratio_end=r1,
        delta_ordinary_change=o1 - o0,
        delta_twin_change=t1 - t0,
        density_change_term=density_change,
        ratio_change_term=ratio_change,
        endpoint_convention_shift=abs((r1 - r0) * (o1 - o0)) / 2,
        observed_relative_density_change=total,
        ratio_change_fraction=ratio_change / total,
    )


def measure(reference, matched):
    ks = [D("0.01"), D("0.001")]
    times = [D("0"), D("0.002"), D("0.004")]
    for records in (reference, matched):
        if [D(s["k"]) for s in records] != ks or any([D(r["tau"]) for r in s["rows"]] != times for s in records):
            raise ValueError("Expected the registered wavenumbers and three common epochs")
    ratios = [background_ratio(r) for r in reference[0]["rows"]]
    if abs(ratios[0] - D("0.5")) > D("1e-43"):
        raise ValueError("Unexpected initial expansion rates")
    report = []
    for ref, target in zip(reference, matched, strict=True):
        for i, (a, b) in enumerate(zip(ref["rows"], target["rows"], strict=True)):
            if a["a"] != b["a"] or a["a"] != reference[0]["rows"][i]["a"]:
                raise ValueError("Initial prescriptions do not share the background scale factors")
            if abs(background_ratio(a) - ratios[i]) > D("1e-43"):
                raise ValueError("Expansion rates inferred from the dilation depend on wavenumber")
            predicted = D(b["twin_delta"]) - ratios[i] * D(b["ordinary_delta"])
            if abs(predicted - D(b["twin_minus_common_density"])) > D("1e-43") * abs(D(b["ordinary_delta"])):
                raise ValueError("Archived density residual disagrees with the other initial prescription")
        rows = target["rows"]
        halves = [budget(rows[i], rows[i + 1], ratios[i], ratios[i + 1]) for i in range(2)]
        full = budget(rows[0], rows[2], ratios[0], ratios[2])
        errors = target["absolute_time_resolution_errors"]
        # Initial matched data are the same at both step sizes.
        full["density_term_time_step_check"] = D(errors["twin_delta"]) + (ratios[0] + ratios[2]) / 2 * D(
            errors["ordinary_delta"]
        )
        full["total_time_step_check"] = D(errors["twin_minus_common_density"])
        report.append(dict(k=target["k"], halves=halves, full=full))
    return report


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 72
        data = [json.loads(Path(path).read_text()) for path in sys.argv[1:3]]
        Path(sys.argv[3]).write_text(json.dumps(measure(*data), default=str, indent=2) + "\n")
