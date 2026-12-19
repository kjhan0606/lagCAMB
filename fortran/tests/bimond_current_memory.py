"""Test if a previous dust-current sample supplies the missing BIMOND force data."""

import csv
import json
import sys
from pathlib import Path

import mpmath as mp
from bimond_fixed_radiation import currents, row


def normalized_matrix(rows):
    if any(mp.norm(value) == 0 for value in rows):
        raise ValueError("A supplied constraint has no response")
    return mp.matrix([list(value / mp.norm(value)) for value in rows])


def fit(mapping, target):
    """Return the force residual and dual sensitivity to row-normalized data."""
    left, values, right = mp.svd_r(mapping)
    results = []
    for threshold in (mp.mpf("1e-20"), mp.mpf("1e-8"), mp.mpf("1e-5")):
        rank = sum(value >= threshold * values[0] for value in values)
        resolved = right[:rank, :]
        fit_target = target * resolved.T
        residual = target - fit_target * resolved
        coeff = mp.matrix([[fit_target[j] / values[j] for j in range(rank)]]) * left[:, :rank].T
        reconstructed = coeff * mapping
        if mp.norm(reconstructed - (target - residual)) > mp.mpf("1e-35"):
            raise ValueError("Invalid reconstruction on the supplied observable rows")
        results.append(
            dict(
                cutoff=mp.nstr(threshold),
                rank=rank,
                minimum_retained_sv=mp.nstr(values[rank - 1], 18),
                relative_residual=mp.nstr(mp.norm(residual), 18),
                normalized_l2_gain=mp.nstr(mp.norm(coeff), 18),
            )
        )
    return results


def audit(report, checked):
    basis = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    if (
        report["basis"] != basis + [name + "_dot" for name in basis]
        or report["physical_transfer_functions"]
        or report["primordial_initial_modes"]
    ):
        raise ValueError("Expected the diagnostic basis, with no primordial mode selection")
    k = report["k"]
    records = []
    for case in report["cases"]:
        samples = case["samples"]
        volume = samples[0]["ordinary_volume_chart"]
        fixed = normalized_matrix(
            [mp.eye(12)[i, :] for i in (4, 10)]
            + [row(volume[key]) for key in ("proper_minus_count_difference", "proper_minus_count_difference_rate")]
        )
        _, values, right = mp.svd_r(fixed)
        if values[len(values) - 1] < mp.mpf("1e-20"):
            raise ValueError("The exact initial constraints lost rank")
        null = mp.eye(12) - right.T * right
        if mp.norm(fixed * null) > mp.mpf("1e-60"):
            raise ValueError("Invalid projector for the exact initial constraints")
        for epoch in (1, 2):
            initial_reference = checked[case["branch"], epoch]["rational_controls"][str(k)]
            if initial_reference["status"] != "evaluated":
                raise ValueError("Missing verified native endpoint")
            sample = samples[epoch]
            previous = samples[epoch - 1]
            fields = sample["mesh_acceleration"]
            force = row(fields["ordinary"]) + row(fields["twin"])
            target = force * null / mp.norm(force)
            now, past = currents(sample), currents(previous)
            for name, extra in (
                ("current_only", []),
                ("add_prior_counts", past[:2]),
                ("add_prior_drifts", past[2:]),
                ("add_all_prior_currents", past),
            ):
                mapping = normalized_matrix(now + extra) * null
                results = fit(mapping, target)
                if name == "current_only":
                    reference = initial_reference["tests"]["fixed_initial_radiation_and_volume"]["fraction"]
                    if abs(mp.mpf(reference) - mp.mpf(results[0]["relative_residual"])) > mp.mpf("1e-16"):
                        raise ValueError("Single-epoch force residual changed")
                for result in results:
                    records.append(
                        dict(
                            k=k,
                            branch=case["branch"],
                            epoch=epoch,
                            tau=sample["tau"],
                            prior_tau=previous["tau"],
                            data=name,
                            **result,
                        )
                    )
    return records


def main(source):
    replay = json.loads((source / "two_scales.json").read_text())
    if replay["endpoint_status"] != "matched":
        raise ValueError("The native force history has not passed the producer comparison")
    checked = {(item["branch"], item["epoch"]): item for item in replay["density_closure"]}
    with mp.workdps(70):
        results = []
        for filename, k in (("coupled_k5.json", 5), ("coupled.json", 10)):
            report = json.loads((source / filename).read_text())
            if report["k"] != k:
                raise ValueError("Unexpected wavenumber")
            results.extend(audit(report, checked))
    if len(results) != 96:
        raise ValueError("Incomplete two-time force test")
    with Path("current_memory.csv").open("x") as stream:
        writer = csv.DictWriter(stream, list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
