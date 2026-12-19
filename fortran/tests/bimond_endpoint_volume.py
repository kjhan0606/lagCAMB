"""Check which instantaneous density and volume data determine the summed BIMOND acceleration."""

import csv
import json
import sys
from pathlib import Path

import mpmath as mp
from bimond_fixed_radiation import currents, project, row


def audit(report, checked):
    results = []
    if report["physical_transfer_functions"] or report["primordial_initial_modes"]:
        raise ValueError("Expected diagnostic basis histories")
    k = report["k"]
    for case in report["cases"]:
        samples = case["samples"]
        initial = samples[0]
        chart = initial["ordinary_volume_chart"]
        initial_constraints = [mp.eye(12)[index, :] for index in (4, 10)]
        initial_constraints += [
            row(chart[key]) for key in ("proper_minus_count_difference", "proper_minus_count_difference_rate")
        ]
        for epoch, sample in enumerate(samples[1:], 1):
            reference = checked[case["branch"], epoch]["rational_controls"][str(k)]
            if reference["status"] != "evaluated":
                raise ValueError("The simultaneous native mesh endpoint is unverified")
            fields = sample["mesh_acceleration"]
            force = row(fields["ordinary"]) + row(fields["twin"])
            pieces = {key: row(fields[key]) for key in ("ordinary_shift", "twin_shift", "twin_lapse", "twin_clock")}
            if mp.norm(force - sum(pieces.values(), mp.zeros(1, 12))) > mp.mpf("1e-32") * mp.norm(force):
                raise ValueError("The signed force terms do not add to the archived total")
            endpoint = currents(sample)
            for label, extra in (
                ("currents_and_initial_constraints", initial_constraints),
                ("plus_proper_densities", [row(sample["ordinary_delta"]), row(sample["twin_delta"])]),
                (
                    "plus_relative_volume_rate",
                    [row(sample["ordinary_volume_chart"]["proper_minus_count_difference_rate"])],
                ),
                ("plus_twin_lapse", [pieces["twin_lapse"]]),
            ):
                endpoint.extend(extra)
                test = project(sample, endpoint, target=force)
                if label == "currents_and_initial_constraints":
                    previous = reference["tests"]["fixed_initial_radiation_and_volume"]
                    assert previous["status"] == test["status"]
                    assert abs(mp.mpf(previous["fraction"]) - test["fraction"]) < mp.mpf("1e-30")
                result = dict(
                    k=k,
                    branch=case["branch"],
                    epoch=epoch,
                    tau=sample["tau"],
                    data=label,
                    status=test["status"],
                    rank=test.get("rank", ""),
                    fraction=mp.nstr(test.get("fraction", mp.nan), 20),
                )
                terms = dict.fromkeys(pieces, "")
                if "witness" in test:
                    v = mp.matrix(test["witness"])
                    response = (force * v)[0]
                    terms = {key: mp.nstr((value * v)[0] / response, 20) for key, value in pieces.items()}
                results.append(dict(result, **terms))
    return results


def main(source):
    replay = json.loads((source / "two_scales.json").read_text())
    if replay["endpoint_status"] != "matched":
        raise ValueError("The native fields must match both producer histories")
    checked = {(item["branch"], item["epoch"]): item for item in replay["density_closure"]}
    results = []
    with mp.workdps(70):
        for filename, k in (("coupled_k5.json", 5), ("coupled.json", 10)):
            report = json.loads((source / filename).read_text())
            expected_basis = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
            if report["k"] != k or report["basis"] != expected_basis + [f"{key}_dot" for key in expected_basis]:
                raise ValueError("Unexpected basis for the initial radiation constraint")
            results.extend(audit(report, checked))
    assert len(results) == 32
    with Path("endpoint_volume.csv").open("x") as stream:
        writer = csv.DictWriter(stream, list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
