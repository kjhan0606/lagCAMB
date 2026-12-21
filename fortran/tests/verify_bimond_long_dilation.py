"""Probe a shared spatial dilation at finite wavelength on trial background zero."""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_retuned_lapse import reconstruct
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction


def sample(system, values, scale, precision):
    # Parse the decimal at the precision used by both evaluation and reconstruction.
    k = mp.mpf(scale)
    sy = system.symbols
    values = {**values, sy["k"]: k}
    op = system.evaluate(values, dps=precision, tolerance="1e-30", max_condition="1e40")
    # The perturbations are logarithms of transverse and longitudinal spatial scales.
    # D_twin is the coordinate-number contrast. The twin proper contrast starts at zero.
    position = mp.matrix([1, 0, 0, 1, 1, 0, 3])
    velocity = mp.zeros(7, 1)
    rec = op.reconstruct(position, velocity)
    dust = reconstruct(op, list(position) + list(velocity), k)
    ordinary = dust["delta"]
    shift = rec.raw_position[system.auxiliary_indices[0]]
    acceleration = op.acceleration(position, velocity)
    density_difference = -(values[sy["V"]] / values[sy["U"]]) * ordinary
    return {
        "k": k,
        "ordinary_delta": ordinary,
        "twin_delta": position[6] - 2 * position[3] - position[4],
        "relative_density": density_difference,
        "twin_minus_ordinary_current": shift,
        "ordinary_curvature_acceleration": acceleration[0],
        "twin_transverse_curvature_acceleration": acceleration[3],
        "twin_longitudinal_curvature_acceleration": acceleration[4],
        "lapse_residual": dust["lapse_relative"],
        "retained_residual": dust["retained_relative"],
    }


def main():
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    names = list(map(str, system.dynamic_fields))
    if names != ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"] or not algebraic:
        raise ValueError("Unexpected reduced coordinates")
    if list(map(str, system.auxiliary_fields)) != ["S"]:
        raise ValueError("Unknown shift convention")
    params, interaction, _ = retuned_fixture(system)
    sy = system.symbols
    values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
    z = system._evaluate("dilation_z", system.z, values)
    values.update(zip((sy[key] for key in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), interaction.jet(z)))
    rows = []
    for scale in ("0.1", "0.01", "0.001", "0.0001"):
        with mp.workdps(60):
            low = sample(system, values, scale, 60)
        high = sample(system, values, scale, 80)
        for field, val in high.items():
            if not mp.isfinite(val) or abs(low[field] - val) > mp.mpf("1e-28") * max(1, abs(val)):
                raise ValueError(f"Precision disagreement for {field} at {scale}")
        rows.append(high)
        print("DILATION_CHECKED", scale, flush=True)
    Path("long_dilation.json").write_text(json.dumps(serialized(rows, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
