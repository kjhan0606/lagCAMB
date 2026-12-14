"""Check dust-clock current conservation on archived scalar basis responses under Grammar Slurm."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import mpmath as mp

from verify_bimond_scalar_history import serialized

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_test_current import matched_current, response

ARCHIVE = Path("fortran/tests/bimond_validation_2026-11-07")
SOURCE = ARCHIVE / "scalar_history.json"


def integrate(shift, rate, acceleration, half_span):
    """Three symmetric nodes. Endpoint derivatives raise polynomial exactness to degrees five and seven."""
    left, mid, right = shift
    h = half_span
    change = h * (rate[0] - rate[2])
    curvature = h**2 * (acceleration[0] + acceleration[2])
    return {
        "cubic": h * (left + 4 * mid + right) / 3,
        "quintic": h * (7 * (left + right) + 16 * mid + change) / 15,
        "septic": h * (57 * (left + right) + 96 * mid + 12 * change + curvature) / 105,
    }


def current(samples, k):
    """In dust time, dz/dtau = -S sin(kz) and the volume element perturbation is 3 zeta."""
    times = [mp.mpf(sample["tau"]) for sample in samples]
    if len(times) != 3 or not times[0] < times[1] < times[2] or not k > 0:
        raise ValueError("Expected three increasing times and positive k")
    h = (times[2] - times[0]) / 2
    if not mp.almosteq(times[1] - times[0], h):
        raise ValueError("Expected midpoint checkpoint")
    rho = [mp.mpf(sample["dust_density"]) for sample in samples]
    if not all(mp.isfinite(x) and x > 0 for x in rho):
        raise ValueError("Invalid background dust density")

    def basis(key):
        values = [mp.matrix(sample[key]) for sample in samples]
        rows = {"shift": 2, "shift_dot": 2, "shift_ddot": 2, "fundamental_matrix": 10, "dust_density_basis_response": 1}
        if not all(v.rows == rows[key] and v.cols == 10 and all(mp.isfinite(x) for x in v) for v in values):
            raise ValueError("Invalid basis matrix " + key)
        return [v[0, :] for v in values]

    density = basis("dust_density_basis_response")
    zeta = basis("fundamental_matrix")
    contrast = [d / r for d, r in zip(density, rho, strict=True)]
    volume = 3 * (zeta[2] - zeta[0])
    delta = contrast[2] - contrast[0]
    integrals = integrate(basis("shift"), basis("shift_dot"), basis("shift_ddot"), h)
    flux = k * integrals["septic"]
    residual = delta + volume - flux
    scale = max(mp.norm(delta), mp.norm(volume), mp.norm(flux))
    if scale == 0:
        raise ValueError("No resolved current")
    return {
        "density_contrast_change": list(delta),
        "volume_change": list(volume),
        "integrated_inflow": list(flux),
        "residual": list(residual),
        "relative_by_quadrature": {key: mp.norm(delta + volume - k * val) / scale for key, val in integrals.items()},
        "relative_reversed_flow": mp.norm(delta + volume + flux) / scale,
        "relative_omitted_volume": mp.norm(delta - flux) / scale,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--passive-twin", action="store_true", help="Also evolve test dust without metric feedback")
    args = parser.parse_args()
    repo = Path(__file__).resolve().parents[2]
    data = (repo / SOURCE).read_bytes()
    manifest = (repo / ARCHIVE / "scalar_history_local_artifacts.sha256").read_text().splitlines()
    digest = hashlib.sha256(data).hexdigest()
    if digest != {path: key for key, path in (line.split() for line in manifest)}[SOURCE.as_posix()]:
        raise ValueError("History digest mismatch")
    history = json.loads(data)
    if history["time_unit"] != "tau=H_ref*t":
        raise ValueError("Unexpected time coordinate")
    cases = history["cases"]
    if len(cases) != 2 or {case["Z_sign"] for case in cases} != {-1, 1} or history["variable_order"][0] != "zeta":
        raise ValueError("Unexpected branches or scalar convention")
    report = {"physical_transfer_functions": False, "input_sha256": digest, "cases": []}
    with mp.workdps(80):
        for case in cases:
            if case["k"] != 10 or any(s["negative_kinetic_directions"] != 2 for s in case["samples"]):
                raise ValueError("Expected ghost-bearing basis histories at k=10")
            result = current(case["samples"], case["k"])
            if args.passive_twin:
                result["passive_twin"] = response(case["samples"], case["k"], history["variable_order"])
                result["initially_matched_ordinary_minus_twin"] = matched_current(
                    case["samples"], case["k"], history["variable_order"]
                )
            report["cases"].append({"Z_sign": case["Z_sign"], "k": case["k"], **result})
        with args.output.open("x") as stream:
            json.dump(serialized(report, 35), stream, indent=2)
            stream.write("\n")


if __name__ == "__main__":
    main()
