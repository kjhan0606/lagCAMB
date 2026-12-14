"""Count independent linear data missing from the two-sector particle state."""

import json
from pathlib import Path

import mpmath as mp
from bimond_fixed_radiation import currents, row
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
        result.update(witness=list(direction), leakage=leakage,
                      force_response=[(vector * direction)[0] for vector in targets])
    return result


def audit(report):
    names = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    if (report["basis"] != names + [s + "_dot" for s in names] or report["k"] != 10
            or report["physical_transfer_functions"] is not False or report["primordial_initial_modes"] is not False
            or [case["branch"] for case in report["cases"]] != [1, -1]):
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
            initial += [row(first["ordinary_volume_chart"][key]) for key in
                        ("proper_minus_count_difference", "proper_minus_count_difference_rate")]
            forces = [row(s["mesh_acceleration"][key]) for s in samples for key in ("ordinary", "twin")]
            output.append(dict(branch=case["branch"], dust_only=missing(dust, forces),
                               fixed_radiation_volume=missing(initial, forces),
                               fixed_initial_forces=missing(initial + forces[:2], forces[2:]),
                               fixed_two_epochs=missing(initial + forces[:4], forces[4:])))
    return dict(basis=report["basis"], cases=output, physical_transfer_functions=False,
                order="ordinary then twin, chronological, unconstrained epochs only")


if __name__ == "__main__":
    data = audit(json.loads(Path("coupled.json").read_text()))
    with Path("force_memory.json").open("x") as stream:
        json.dump(serialized(data, 35), stream, indent=2, allow_nan=False)
        stream.write("\n")
