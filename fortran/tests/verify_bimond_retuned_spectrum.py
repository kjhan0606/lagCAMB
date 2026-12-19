"""Local scalar modes on the separately retuned candidate-0 background.

No frozen-frequency result is a substitute for integration of the full
cosmological matter and radiation hierarchy.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_fixed_spectrum import quiet_subspace, spectrum
from verify_bimond_independent_curvatures import make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction

with mp.workdps(80):
    prior = json.loads(Path("retuned_precision.json").read_text())
    if any(row["inertia_reduced"] != [7, 0, 0] for row in prior["entries"]):
        raise ValueError("Retuned background failed its archived kinetic screen")
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    if not algebraic:
        raise ValueError("Scalar common-shift constraint is not algebraic")
    params, interaction, shift = retuned_fixture(system)
    sy = system.symbols
    values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
    z = system._evaluate("retuned_spectrum_z", system.z, values)
    values.update(
        zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), interaction.jet(z), strict=True)
    )
    results = []
    print("RETUNED_SPECTRUM_SYSTEM_READY", flush=True)
    for precision in (60, 80):
        with mp.workdps(precision):
            for k in (10, 100, 1000, 10000):
                values[sy["k"]] = mp.mpf(k)
                op = system.evaluate(values, dps=precision, tolerance="1e-30", max_condition="1e40")
                result = spectrum(op, k, currents=True, excitation=True)
                # Reconstruct the fastest reduced eigenmode in the original
                # retained fields and differentiate the evolving algebraic
                # shift rather than assuming shift_dot=lambda*shift. The
                # omitted lapse density is not needed for these retained rows.
                n = op.kinetic.rows
                generator = mp.zeros(2 * n)
                generator[:n, n:] = mp.eye(n)
                generator[n:, :n] = -op.kinetic_inverse * op.stiffness / k**2
                generator[n:, n:] = -op.kinetic_inverse * op.damping / k
                roots, vectors = mp.eig(generator, left=False, right=True)
                fastest = max(range(len(roots)), key=lambda i: mp.re(roots[i]))
                mode, rate = vectors[:n, fastest], k * roots[fastest]
                velocity, acceleration = rate * mode, rate**2 * mode
                C, E = op.blocks["C"], op.blocks["E"]
                common = -op.auxiliary_inverse * (C.T * velocity + E.T * mode)
                common_dot = -op.auxiliary_inverse * (
                    op.derivatives["C"].T * velocity
                    + C.T * acceleration
                    + op.derivatives["E"].T * mode
                    + E.T * velocity
                    + op.derivatives["Ay"] * common
                )
                raw_position, raw_velocity, raw_acceleration = (mp.matrix(len(system.fields), 1) for _ in range(3))
                for i, index in enumerate(system.dynamic_indices):
                    raw_position[index], raw_velocity[index], raw_acceleration[index] = (
                        mode[i],
                        velocity[i],
                        acceleration[i],
                    )
                for i, index in enumerate(system.auxiliary_indices):
                    raw_position[index], raw_velocity[index] = common[i], common_dot[i]
                raw_inertia = op.raw["K"] * raw_acceleration
                raw_rate = (op.raw["Kdot"] + op.raw["B"] - op.raw["B"].T) * raw_velocity
                raw_field = (op.raw["Bdot"] - op.raw["D"]) * raw_position
                raw_error = mp.norm(raw_inertia + raw_rate + raw_field) / max(
                    1, mp.norm(raw_inertia), mp.norm(raw_rate), mp.norm(raw_field)
                )
                shift_error = mp.norm(
                    op.blocks["Ay"] * common + op.blocks["C"].T * (rate * mode) + op.blocks["E"].T * mode
                )
                shift_error /= max(
                    1,
                    mp.norm(op.blocks["Ay"]) * mp.norm(common),
                    mp.norm(op.blocks["C"]) * mp.norm(rate * mode),
                    mp.norm(op.blocks["E"]) * mp.norm(mode),
                )
                if max(raw_error, shift_error) > mp.mpf("1e-28"):
                    raise ValueError("Fastest mode does not satisfy the original retained equations")
                result["fastest_retained_el_residual"] = raw_error
                result["fastest_shift_constraint_residual"] = shift_error
                rows, projector = quiet_subspace(op, k)
                gram = rows * rows.T
                singular = mp.svd(rows, compute_uv=False)
                result["quiet_rate_rows_singular_values"] = list(singular)
                result["quiet_rate_gram_condition"] = mp.norm(gram) * mp.norm(gram**-1)
                result["quiet_projector_residual_by_row"] = [
                    mp.norm(rows[i, :] * projector) / max(1, mp.norm(rows[i, :])) for i in range(rows.rows)
                ]
                result["dps"] = precision
                result["min_kinetic"] = min(mp.eigsy(op.kinetic, eigvals_only=True))
                (reference,) = (row for row in prior["entries"] if row["dps"] == 80 and row["k"] == k)
                if abs(result["min_kinetic"] / mp.mpf(reference["min_eigenvalue"]) - 1) > mp.mpf("1e-24"):
                    raise ValueError("Reconstructed kinetic form disagrees with the prior audit")
                result["energy_residual"] = op.diagnostics["energy_residual"]
                result["tadpole_residual"] = op.diagnostics["tadpole_residual"]
                results.append(result)
                print("RETUNED_SPECTRUM", precision, k, mp.nstr(result["max_real_over_k"], 12), flush=True)
    differences = []
    for low, high in zip(results[:4], results[4:], strict=True):
        if low["k"] != high["k"] or len(low["modes"]) != 14 or len(high["modes"]) != 14:
            raise ValueError("Unexpected precision-comparison spectrum shape")
        unmatched = [mp.mpc(row[0], row[1]) for row in high["modes"]]
        errors = []
        for row in low["modes"]:
            mode = mp.mpc(row[0], row[1])
            nearest = min(unmatched, key=lambda other: abs(mode - other))
            errors.append(abs(mode - nearest) / max(1, abs(nearest)))
            unmatched.remove(nearest)
        differences.append(dict(k=low["k"], maximum_scaled_root_difference=max(errors)))
        if max(errors) > mp.mpf("1e-18"):
            raise ValueError("Retuned scalar roots disagree across precision")
    report = dict(
        candidate=0,
        interaction_constant_shift=shift,
        ordinary_dust_density=values[sy["dust_density"]],
        state_fields=list(map(str, system.dynamic_fields)),
        spectrum=results,
        precision_comparison=differences,
        scope="One frozen retuned background and four wavenumbers. The quiet-subspace test "
        "uses three instantaneous dust count/density-rate conditions, not primordial "
        "initial conditions. Radiation vorticity, a Boltzmann hierarchy and full "
        "time evolution are not established.",
    )
    Path("retuned_spectrum.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
