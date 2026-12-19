"""Compare unit-box replay errors with the relative currents of each fixed initial mode."""

import json
from pathlib import Path

import mpmath as mp
from verify_bimond_scalar_history import serialized


def project(errors, direction):
    """Subtract twin from ordinary before projection. Each column error is binary64."""
    if len(errors) != 2 or any(len(row) != 12 for row in errors):
        raise ValueError("Invalid sector errors")
    return mp.fdot([mp.mpf(a) - mp.mpf(b) for a, b in zip(*errors, strict=True)], direction)


def evaluate(report, controls, replay):
    if report["basis"] != replay["basis"] or replay["dtau_per_code_time"] != "a^2":
        raise ValueError("Mismatched basis or clock")
    if [c["branch"] for c in report["cases"]] != [1, -1]:
        raise ValueError("Expected both branches")
    box = mp.mpf(replay["box_z"])
    if abs(box * report["k"] - 2 * mp.pi) > mp.mpf("1e-14"):
        raise ValueError("Expected one wavelength")
    output = []
    for case, audit, path in zip(report["cases"], controls, replay["cases"], strict=True):
        if case["branch"] != audit["branch"] or case["branch"] != path["branch"]:
            raise ValueError("Mismatched interaction branch")
        tests = {}
        a = mp.mpf(case["samples"][-1]["scale_factor"])
        for label, test in audit["tests"].items():
            result = tests[label] = dict(status=test["status"])
            if test["status"] != "independent_response":
                continue
            direction = list(map(mp.mpf, test["witness"]))
            if len(direction) != 12 or abs(mp.norm(direction) - 1) > mp.mpf("1e-30"):
                raise ValueError("Invalid initial direction")
            first, _, last = test["evolution"]
            # Count error is relative to the change. Drift error is relative to the final rate.
            reference = dict(
                count=mp.mpf(last["number_gap"]) - mp.mpf(first["number_gap"]),
                drift=mp.mpf(last["drift_gap"]) * a**2 / box,
                offset=-mp.mpf(last["integrated_gap"]) / (report["k"] * box),
            )
            result["reference"] = reference
            for step in ("one_step", "two_steps"):
                stats = result[step] = {}
                for name, signal in reference.items():
                    error = project(path[step][name], direction)
                    if not mp.isfinite(error) or not mp.isfinite(signal):
                        raise ValueError("Nonfinite mode comparison")
                    stats[name] = dict(error=error, replay=signal + error, error_below_signal=abs(error) < abs(signal))
        output.append(dict(branch=case["branch"], tests=tests))
    return output


if __name__ == "__main__":
    with mp.workdps(60):
        inputs = [
            json.loads(Path(name + ".json").read_text()) for name in ("coupled", "fixed_radiation", "mesh_replay")
        ]
        with Path("mesh_modes.json").open("x") as stream:
            json.dump(serialized(evaluate(*inputs), 25), stream, indent=2, allow_nan=False)
            stream.write("\n")
