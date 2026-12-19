"""Project initial current constraints at fixed radiation and follow the same mode."""

import json
from pathlib import Path

import mpmath as mp
from verify_bimond_scalar_history import serialized


def row(values):
    if len(values) != 12:
        raise ValueError("Unexpected coupled basis size")
    result = mp.matrix([[mp.mpf(v) for v in values]])
    if not all(mp.isfinite(v) for v in result):
        raise ValueError("Nonfinite coupled response")
    return result


def currents(sample):
    chart = sample["ordinary_volume_chart"]
    return [row(chart[key]) for key in ("ordinary_count", "twin_count", "ordinary_dz_dtau", "twin_dz_dtau")]


def relative(sample):
    fields = sample["mesh_acceleration"]
    return row(fields["ordinary"]) - row(fields["twin"])


def project(sample, constraints, *, target=None):
    """Find a unit initial perturbation with zero selected inputs and a force response."""
    matrix = mp.zeros(len(constraints), 12)
    for i, r in enumerate(constraints):
        if mp.norm(r):
            matrix[i, :] = r / mp.norm(r)
    _, singular, right = mp.svd_r(matrix)
    if any(mp.mpf("1e-35") < s < mp.mpf("1e-20") for s in singular):
        return dict(status="unresolved_rank", singular=list(singular))
    rank = sum(s >= mp.mpf("1e-20") for s in singular)
    force = relative(sample) if target is None else target
    residual = force.copy()
    if rank:
        span = right[:rank, :]
        residual -= force * span.T * span
    fraction = mp.norm(residual) / mp.norm(force) if mp.norm(force) else mp.mpf(0)
    info = dict(rank=rank, fraction=fraction, singular=list(singular))
    if fraction <= mp.mpf("1e-30"):
        return dict(info, status="consistent_with_span")
    if fraction < mp.mpf("1e-12"):
        return dict(info, status="unresolved_response")
    direction = residual.T / mp.norm(residual)
    leakage = mp.norm(matrix * direction)
    if leakage > mp.mpf("1e-25"):
        raise ValueError("Unresolved initial constraints")
    return dict(info, status="independent_response", witness=list(direction), leakage=leakage)


def rational_controls(initial, sample, k, mesh, cic):
    """Null endpoint particle data while fixing initial radiation and relative volume."""
    with mp.workdps(70):
        names = ("proper_minus_count_difference", "proper_minus_count_difference_rate")
        volume = [row(initial["ordinary_volume_chart"][key]) for key in names]
        constraints = currents(sample)
        radiation = [mp.eye(12)[i, :] for i in (4, 10)]
        forces = [row(sample["mesh_acceleration"][s]) for s in ("ordinary", "twin")]
        total = forces[0] + forces[1]
        scale = max(map(mp.norm, forces))
        a = mp.mpf(sample["scale_factor"])
        if not mp.isfinite(a) or not mp.isfinite(k) or min(a, k) <= 0:
            raise ValueError("Invalid scale factor or wave number")
        if mp.norm(total) <= mp.mpf("1e-10") * scale:
            return dict(status="unresolved_cancellation")
        units = [1, 1, -k * a**2, -k * a**2]
        tests = {}
        for label, extra in (
            ("endpoint_currents", []),
            ("fixed_initial_radiation", radiation),
            ("fixed_initial_radiation_and_volume", volume),
        ):
            constraints.extend(extra)
            test = project(sample, constraints, target=total)
            tests[label] = test
            if "witness" not in test:
                continue
            v = mp.matrix(test["witness"])
            expected = k * a**4 * (total * v)[0]
            test["expected_divergence"] = expected
            for key, data in (("mesh", mesh), ("cic", cic)):
                rows = [row(data[i, j].tolist()) for j in (0, 1) for i in (0, 1)]
                leakage = max(
                    abs((r * v)[0]) / max(mp.norm(src) * abs(factor), mp.mpf("1e-50"))
                    for r, src, factor in zip(rows, constraints[:4], units, strict=True)
                )
                y = row(data[0, 2].tolist()) + row(data[1, 2].tolist())
                measured = (y * v)[0]
                relative_error = abs(measured - expected) / abs(expected)
                test[key] = dict(normalized_current_leakage=leakage, divergence=measured, relative_error=relative_error)
                if leakage > mp.mpf("1e-9") or relative_error > mp.mpf("1e-7"):
                    test["status"] = "unresolved_projection"
        return serialized(dict(status="evaluated", tests=tests), 35)


def follow(samples, test, k):
    if "witness" not in test:
        return test
    direction = mp.matrix(test["witness"])
    track = []
    for sample in samples:
        no, nt, vo, vt = ((r * direction)[0] for r in currents(sample))
        flux = sample["transport"]
        incoming = row(flux["volume_ordinary_count"]["integral"]) - row(flux["volume_twin_count"]["integral"])
        track.append(
            dict(
                tau=sample["tau"],
                number_gap=no - nt,
                drift_gap=vo - vt,
                count_rate=-k * (vo - vt),
                acceleration=(relative(sample) * direction)[0],
                integrated_gap=(incoming * direction)[0],
            )
        )
    for sample in track:
        sample["continuity_error"] = sample["number_gap"] - track[0]["number_gap"] - sample["integrated_gap"]
    return dict(test, evolution=track)


def audit(report):
    names = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    if report["basis"] != names + [name + "_dot" for name in names] or report["k"] != 10:
        raise ValueError("Unexpected initial basis")
    if [case["branch"] for case in report["cases"]] != [1, -1]:
        raise ValueError("Expected both interaction branches")
    output = []
    with mp.workdps(70):
        for case in report["cases"]:
            samples = case["samples"]
            if [mp.mpf(s["tau"]) for s in samples] != [0, mp.mpf("0.0005"), mp.mpf("0.001")]:
                raise ValueError("Unexpected output times")
            initial = samples[0]
            constraints = currents(initial)
            tests = {}
            for label, extra in (
                ("currents", []),
                ("fixed_radiation", [mp.eye(12)[i, :] for i in (4, 10)]),
                (
                    "fixed_radiation_and_twin_volume",
                    [
                        row(initial["ordinary_volume_chart"][key])
                        for key in ("proper_minus_count_difference", "proper_minus_count_difference_rate")
                    ],
                ),
            ):
                constraints.extend(extra)
                tests[label] = follow(samples, project(initial, constraints), report["k"])
            output.append(dict(branch=case["branch"], tests=tests))
    return output


if __name__ == "__main__":
    with Path("coupled.json").open() as source:
        result = audit(json.load(source))
    with Path("fixed_radiation.json").open("x") as stream:
        json.dump(serialized(result, 35), stream, indent=2, allow_nan=False)
        stream.write("\n")
