"""Count independent linear data missing from the two-sector particle state."""

import json
from pathlib import Path

import mpmath as mp
from bimond_fixed_radiation import currents, follow, row
from verify_bimond_scalar_history import serialized


def normalized(rows):
    result = mp.zeros(len(rows), 12)
    for i, vector in enumerate(rows):
        size = mp.norm(vector)
        if size:
            result[i, :] = vector / size
    return result


def rank(matrix):
    _, values, right = mp.svd_r(matrix)
    if any(mp.mpf("1e-30") < v < mp.mpf("1e-18") for v in values):
        return None, list(values), right
    return sum(v >= mp.mpf("1e-18") for v in values), list(values), right


def missing(inputs, targets):
    """Rank increment for a fixed set of initial constraints and future outputs."""
    a, b = normalized(inputs), normalized(targets)
    base, initial, right = rank(a)
    total, combined, _ = rank(normalized(inputs + targets))
    result = dict(initial_rank=base, combined_rank=total, initial_singular=initial, combined_singular=combined)
    if base is None or total is None:
        return dict(result, status="unresolved_rank")
    residual = b.copy()
    if base:
        span = right[:base, :]
        residual -= b * span.T * span
    count, singular, modes = rank(residual)
    result["projected_singular"] = singular
    if count is None or count != total - base:
        return dict(result, status="unresolved_rank")
    result.update(status="resolved", additional_linear_data=count)
    if count:
        direction = modes[0, :].T
        leakage = mp.norm(a * direction)
        if leakage > mp.mpf("1e-25"):
            return dict(result, status="unresolved_witness", leakage=leakage)
        result.update(
            witness=list(direction), leakage=leakage, force_response=[(vector * direction)[0] for vector in targets]
        )
    return result


def channels(inputs, forces, samples, k):
    """Separate common and differential force information after the initial epoch."""
    pairs = list(zip(forces[::2], forces[1::2], strict=True))
    common = [(a + b) / 2 for a, b in pairs]
    relative = [a - b for a, b in pairs]
    joint = missing(inputs, forces)
    result = {"joint": joint}
    for name, targets in (("common", common), ("relative", relative)):
        # A near cancellation must not become a unit row of numerical noise.
        ratios = [
            mp.norm(t) / max(mp.norm(a), mp.norm(b)) if mp.norm(a) or mp.norm(b) else mp.mpf(0)
            for t, (a, b) in zip(targets, pairs, strict=True)
        ]
        if any(0 < ratio < mp.mpf("1e-18") for ratio in ratios):
            result[name] = dict(status="unresolved_cancellation", ratios=ratios)
            continue
        test = missing(inputs, targets)
        if test["status"] == "resolved" and "witness" in test:
            test = follow(samples, test, k)
            direction = mp.matrix(test["witness"])
            for point, sample in zip(test["evolution"], samples, strict=True):
                volume = row(sample["ordinary_volume_chart"]["proper_minus_count_difference"])
                point["proper_density_gap"] = point["number_gap"] + (volume * direction)[0]
                a, b = (row(sample["mesh_acceleration"][key]) for key in ("ordinary", "twin"))
                point["common_acceleration"] = ((a + b) * direction)[0] / 2
        result[name] = test
    if any(test["status"] != "resolved" for test in result.values()):
        return dict(result, status="unresolved_channels")
    total, plus, minus = (result[name]["additional_linear_data"] for name in ("joint", "common", "relative"))
    if not max(plus, minus) <= total <= plus + minus:
        return dict(result, status="inconsistent_ranks")
    return dict(
        result, status="resolved", shared=plus + minus - total, common_only=total - minus, relative_only=total - plus
    )


def audit(report):
    names = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    if (
        report["basis"] != names + [s + "_dot" for s in names]
        or report["k"] != 10
        or report["physical_transfer_functions"] is not False
        or report["primordial_initial_modes"] is not False
        or [case["branch"] for case in report["cases"]] != [1, -1]
    ):
        raise ValueError("Expected both coupled diagnostic bases")
    output = []
    with mp.workdps(75):
        for case in report["cases"]:
            samples = case["samples"]
            if [mp.mpf(s["tau"]) for s in samples] != [0, mp.mpf(".0005"), mp.mpf(".001")]:
                raise ValueError("Unmatched epochs")
            first = samples[0]
            dust = currents(first)
            initial = dust + [mp.eye(12)[i, :] for i in (4, 10)]
            initial += [
                row(first["ordinary_volume_chart"][key])
                for key in ("proper_minus_count_difference", "proper_minus_count_difference_rate")
            ]
            forces = [row(s["mesh_acceleration"][key]) for s in samples for key in ("ordinary", "twin")]
            delayed = channels(initial + forces[:2], forces[2:], samples, report["k"])
            output.append(
                dict(
                    branch=case["branch"],
                    dust_only=missing(dust, forces),
                    fixed_radiation_volume=missing(initial, forces),
                    fixed_initial_forces=delayed.pop("joint"),
                    delayed_channels=delayed,
                    fixed_two_epochs=missing(initial + forces[:4], forces[4:]),
                )
            )
    return dict(
        basis=report["basis"],
        cases=output,
        physical_transfer_functions=False,
        order="ordinary then twin, chronological, unconstrained epochs only",
    )


if __name__ == "__main__":
    data = audit(json.loads(Path("coupled.json").read_text()))
    with Path("force_memory.json").open("x") as stream:
        json.dump(serialized(data, 35), stream, indent=2, allow_nan=False)
        stream.write("\n")
