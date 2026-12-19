"""Test whether a vector-principal coefficient example admits a local background.

This is a finite exploratory screen at one chosen geometry and interaction
jet. Passing local positivity tests does not prove a viable action, stable
cosmology, nonlinear QUMOND limit or transfer function.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_scalar import ScalarReductionError
from verify_bimond_combined_argument import initial_values
from verify_bimond_curvature_nullspace import structural_derivatives
from verify_bimond_fixed_jet import NAMES, augmented, complete
from verify_bimond_independent_curvatures import fixture_prepare, make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, operator_signs, reduction, tensor_matrices

with mp.workdps(80):
    family = json.loads(Path("vector_family.json").read_text())
    if not family["symbolic_identities_verified"]:
        raise ValueError("The vector family identities were not verified")
    action = make_action("scalar", include_matter=True)
    system, algebraic = reduction(action, trace=True)
    if not algebraic:
        raise ValueError("The common scalar shift is not algebraic")
    _, derivatives = structural_derivatives(system, action)
    if derivatives is None:
        raise ValueError("The augmented kinetic Hessian is not affine in curvature coefficients")
    tensor = tensor_matrices(combined_argument=True)
    print("COUNTEREXAMPLE_BACKGROUND_SYSTEM_READY", flush=True)
    sy = system.symbols
    rows = []
    for branch in (-1, 1):
        cases, root_status = initial_values(
            system,
            GEOMETRIES[0],
            sp.Rational(1, 10),
            sp.Rational(1, 4),
            branch,
            prepare=fixture_prepare(action, (0, 0, 0)),
        )
        if not cases:
            rows.append(dict(branch=branch, status=root_status))
        for root, values, density in cases:
            row = dict(branch=branch, root=root, original_density=density, root_status=root_status)
            if density <= 0:
                rows.append(
                    dict(
                        row,
                        status="original_equal_dust_nonpositive_not_retuned",
                        note="This branch is not excluded after a different curvature completion and retuning.",
                    )
                )
                continue
            values[sy["k"]] = mp.mpf(10)
            try:
                baseline = system.evaluate(values, dps=70, tolerance="1e-30", max_condition="1e40")
            except ScalarReductionError as exc:
                rows.append(dict(row, status="baseline_rejected", reason=str(exc)))
                continue
            changes = [
                system._evaluate("counterexample_" + name, derivatives[name], baseline.background) for name in NAMES
            ]
            result = complete(augmented(baseline), changes)
            row["completion"] = result
            if result["status"] != "candidate":
                rows.append(dict(row, status="no_completion_from_fixed_jet_method"))
                continue
            updated = dict(values)
            fixture_prepare(action, result["weights"])(system, updated)
            try:
                original = system.evaluate(updated, dps=70, tolerance="1e-30", max_condition="1e40")
            except ScalarReductionError as exc:
                rows.append(dict(row, status="unretuned_completion_rejected", reason=str(exc)))
                continue
            predicted = augmented(baseline)
            for coefficient, change in zip(result["weights"], changes, strict=True):
                predicted += coefficient * change
            mismatch = mp.norm(predicted - augmented(original)) / max(1, mp.norm(predicted))
            if mismatch > mp.mpf("1e-30"):
                raise ValueError("Augmented kinetic Hessian completion did not reconstruct")
            row["completion_matrix_error"] = mismatch
            s, q = updated[sy["trace_centre"]], updated[sy["sq_centre"]]
            hs, hq, hm = (updated[sy[name]] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
            shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
            z = system._evaluate("counterexample_z", system.z, updated)
            jet = SignedRationalInteraction(m0=mp.nstr(shift, 75)).jet(z)
            updated.update(
                zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), jet, strict=True)
            )
            updated[sy["dust_density"]] = updated[sy["twin_mass"]] = mp.mpf(0)
            E0 = system._evaluate("counterexample_retuned_energy", system.energy, updated)
            updated[sy["dust_density"]] = updated[sy["twin_mass"]] = mp.mpf(1)
            E1 = system._evaluate("counterexample_retuned_energy", system.energy, updated)
            slope = E1 - E0
            if abs(slope - (1 + updated[sy["X"]])) > mp.mpf("1e-50"):
                raise ValueError("Unexpected equal-dust constraint slope")
            retuned_density = -E0 / slope
            row.update(interaction_constant_shift=shift, retuned_density=retuned_density)
            if retuned_density <= 0:
                rows.append(dict(row, status="retuned_equal_dust_nonpositive"))
                continue
            updated[sy["dust_density"]] = updated[sy["twin_mass"]] = retuned_density
            r = updated[sy["b"]] / updated[sy["a"]]
            x = updated[sy["X"]]
            sratio, tratio = (r / x) ** 2, r**3 / x
            V = mp.sqrt(x) * r ** mp.mpf("1.5")
            m = V * updated[sy["Mprime"]]
            qeff = V * updated[sy["sq_weight"]] * updated[sy["Mprime"]]
            ell = V * updated[sy["trace_weight"]] * updated[sy["Mprime"]]
            L = 1 + tratio - qeff * (1 - sratio) ** 2
            u, v, d = 1 - m, 1 - qeff * (1 - sratio), (m - 3 * qeff) * (1 - sratio)
            alpha, beta = u - v**2 / L, u - (v - d) ** 2 / L
            gamma = u - v * (v - d) / L
            p4, p2, p0 = ell * beta / 4, ell * gamma / 2 + u * d**2 / (16 * L), ell * alpha / 4
            disc = p2**2 - 4 * p4 * p0
            roots = [(-p2 + sign * mp.sqrt(disc)) / (2 * p4) for sign in (-1, 1)]
            row["vector"] = dict(m=m, q=qeff, l=ell, alpha=alpha, beta=beta, d=d, L=L, squared_rates=roots)
            tests = {}
            for k in (10, 100, 1000):
                updated[sy["k"]] = mp.mpf(k)
                try:
                    op = system.evaluate(updated, dps=70, tolerance="1e-30", max_condition="1e40")
                except ScalarReductionError as exc:
                    tests[k] = dict(status="rejected", reason=str(exc))
                    continue
                if k == 10:
                    # At fixed geometry the retuned twin mass changes the
                    # augmented kinetic form by a positive rank-one dust term.
                    # The earlier Hessian completion was only at the old mass.
                    oldW, newW = augmented(original), augmented(op)
                    twin_index = list(map(str, system.dynamic_fields)).index("D_twin")
                    w = mp.zeros(oldW.rows, 1)
                    w[twin_index], w[oldW.rows - 1] = -mp.mpf(1) / k, mp.mpf(1)
                    predicted_mass_change = (
                        (retuned_density - density) * updated[sy["b"]] ** 2 / (2 * updated[sy["X"]])
                    ) * (w * w.T)
                    mass_error = mp.norm(newW - oldW - predicted_mass_change) / max(
                        1, mp.norm(newW), mp.norm(oldW), mp.norm(predicted_mass_change)
                    )
                    if mass_error > mp.mpf("1e-30"):
                        raise ValueError("Retuned mass change does not match the rank-one dust contribution")
                    row["retuned_augmented_mass_identity_error"] = mass_error
                signs = operator_signs(op, tensor)
                signs.pop("_operator")
                tests[k] = signs
            row["tests"] = tests
            rows.append(dict(row, status="retuned_local_tests_completed"))
            print("COUNTEREXAMPLE_BACKGROUND", branch, root, "density", mp.nstr(retuned_density, 8), flush=True)
    report = dict(
        geometry=0,
        trace_weight="1/10",
        sq_weight="1/4",
        records=rows,
        scope="Fixed geometry, two interaction-sign branches and equal coordinate dust masses. "
        "Branches with nonpositive original density were not retuned or excluded. "
        "Completion is a local Hessian construction; a nonpositive or excluded case does "
        "not rule out other parameters. Positive local tests do not prove stable dynamics, "
        "a global action, cosmological history or transfer functions.",
    )
    Path("vector_counterexample_background.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
