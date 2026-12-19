"""Refit equal-coordinate dust masses after the separate flat-vacuum M0 shift.

This is a local constraint and scalar-kinetic screen at two fixed background
geometries. It does not solve a complete cosmology or establish stability.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_scalar import ScalarReductionError
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def number(value):
    if not mp.isfinite(value):
        raise ValueError("Nonfinite retuned-background diagnostic")
    return mp.nstr(value, 45)


with mp.workdps(80):
    prior = json.loads(Path("flat_tuning.json").read_text())
    if not all(
        prior[key]
        for key in (
            "correction_background_zero",
            "correction_tadpole_zero",
            "full_quadratic_correction_identity",
            "static_correction_zero",
        )
    ):
        raise ValueError("Prior restricted vacuum tuning did not pass")
    action = make_action("scalar", include_matter=True)
    system, algebraic = reduction(action, trace=True)
    if not algebraic:
        raise ValueError("The background common shift is not algebraic")
    print("RETUNED_SCALAR_SYSTEM_READY", flush=True)
    sy = system.symbols
    records = []
    for candidate in (0, 1):
        params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
        values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
        values[sy["k"]] = mp.mpf(10000)
        if values[sy["a"]] != 1:
            raise ValueError("This equal-coordinate-density fixture requires a=1")
        s, q = values[sy["trace_centre"]], values[sy["sq_centre"]]
        hs, hq, hm = (values[sy[name]] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
        recorded = mp.mpf(prior["cases"][candidate]["interaction_constant_shift"])
        if abs(shift - recorded) > mp.mpf("1e-42") * max(1, abs(shift)):
            raise ValueError("Vacuum shift does not match the prior independent calculation")
        z = system._evaluate("retune_Z", system.z, values)

        def set_jet(m0):
            jet = SignedRationalInteraction(m0=mp.nstr(m0, 85)).jet(z)
            values.update(zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), jet))

        set_jet(mp.mpf(0))
        original_energy = system._evaluate("retune_energy", system.energy, values)
        if abs(original_energy) > mp.mpf("1e-30"):
            raise ValueError("Archived candidate does not satisfy its original energy constraint")
        original_density = values[sy["dust_density"]]
        set_jet(shift)
        retuned_old_density_energy = system._evaluate("retune_energy", system.energy, values)
        values[sy["dust_density"]] = values[sy["twin_mass"]] = mp.mpf(0)
        energy_zero = system._evaluate("retune_energy", system.energy, values)
        values[sy["dust_density"]] = values[sy["twin_mass"]] = mp.mpf(1)
        energy_unit = system._evaluate("retune_energy", system.energy, values)
        slope = energy_unit - energy_zero
        if not mp.isfinite(slope) or abs(slope) < mp.mpf("1e-40"):
            raise ValueError("Equal-coordinate-mass energy constraint is singular")
        expected_slope = 1 + values[sy["X"]]
        if abs(slope - expected_slope) > mp.mpf("1e-60") * max(1, abs(expected_slope)):
            raise ValueError("Equal-coordinate-mass energy coefficient is inconsistent")
        density = -energy_zero / slope
        crosscheck = original_density - (retuned_old_density_energy - original_energy) / expected_slope
        if abs(density - crosscheck) > mp.mpf("1e-55") * max(1, abs(density)):
            raise ValueError("Refitted density fails the independent energy-change check")
        values[sy["dust_density"]] = values[sy["twin_mass"]] = density
        energy = system._evaluate("retune_energy", system.energy, values)
        if abs(energy) > mp.mpf("1e-40") * max(1, abs(energy_zero), abs(slope * density)):
            raise ValueError("Refitted background energy constraint failed")
        record = dict(
            candidate=candidate,
            shift=shift,
            original_density=original_density,
            fixed_old_density_energy_change=retuned_old_density_energy - original_energy,
            energy_density_slope=slope,
            refitted_equal_coordinate_density=density,
            refitted_energy=energy,
        )
        if density <= 0:
            record["status"] = "nonpositive_equal_coordinate_dust"
        else:
            try:
                op = system.evaluate(values, dps=80, tolerance="1e-30", max_condition="1e40")
            except ScalarReductionError as exc:
                record.update(status="background_or_reduction_rejected", reason=str(exc))
            else:
                eigenvalues = mp.eigsy(op.kinetic, eigvals_only=True)
                threshold = mp.mpf("1e-35") * max(1, *(abs(x) for x in eigenvalues))
                record.update(
                    status="local_scalar_operator_evaluated",
                    scalar_kinetic_eigenvalues=list(eigenvalues),
                    negative_scalar_directions=sum(x < -threshold for x in eigenvalues),
                    energy_residual=op.diagnostics["energy_residual"],
                    tadpole_residual=op.diagnostics["tadpole_residual"],
                )
        records.append(record)
        print("RETUNED_CANDIDATE", candidate, record["status"], flush=True)
    report = dict(
        records=records,
        scope="Two fixed geometries and lapse rates, positive ordinary and twin dust with equal "
        "coordinate mass. Local screening only; no full retuned background history, "
        "vector/tensor admission, Boltzmann transfer or galaxy formation.",
    )
    Path("retuned_background.json").write_text(json.dumps(report, default=number, indent=2, allow_nan=False) + "\n")
