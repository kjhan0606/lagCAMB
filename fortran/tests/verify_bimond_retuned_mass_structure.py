"""Audit how vacuum retuning and twin mass alter the scalar kinetic completion.

This is a fixed-geometry, equal-coordinate-mass diagnostic. It neither solves
a global BIMOND action nor proves a cosmological stability result.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from verify_bimond_combined_argument import initial_values
from verify_bimond_curvature_nullspace import augment, structural_derivatives
from verify_bimond_fixed_jet import NAMES, augmented, complete
from verify_bimond_independent_curvatures import anchor, fixture_prepare, make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction

with mp.workdps(80):
    old = json.loads(Path("vector_counterexample_background.json").read_text())
    action = make_action("scalar", include_matter=True)
    system, ok = reduction(action, trace=True)
    if not ok:
        raise ValueError("The common shift is not algebraic")
    _, derivatives = structural_derivatives(system, action)
    if derivatives is None:
        raise ValueError("The anchored augmented kinetic block is not affine")
    sy = system.symbols
    centers = anchor(action)
    K, C, Ay = (system.blocks[key].subs(centers, simultaneous=True).applyfunc(sp.expand) for key in ("Kd", "C", "Ay"))
    W = augment(K, C, Ay)
    n = K.rows
    index = list(map(str, system.dynamic_fields)).index("D_twin")
    w = sp.zeros(n + Ay.rows, 1)
    w[index], w[n] = -1 / sy["k"], 1
    eta = sy["b"] ** 2 / (2 * sy["X"])
    for name in ("Mbar", "dust_density"):
        if any(sp.expand(item) != 0 for item in W.diff(sy[name])):
            raise ValueError(f"Augmented kinetic block depends on {name}")
    if any(sp.expand(item) != 0 for item in W.diff(sy["twin_mass"]) - eta * (w * w.T)):
        raise ValueError("Twin mass derivative is not the expected rank-one dust form")
    gravity = W - sy["twin_mass"] * eta * (w * w.T)
    if any(sp.expand(gravity[index, j]) != 0 or sp.expand(gravity[j, index]) != 0 for j in range(gravity.rows)):
        raise ValueError("Twin displacement velocity is not isolated in the rank-one dust term")
    for name in ("trace_curvature", "sq_curvature", "mixed_curvature"):
        if any(sp.expand(item) != 0 for item in W.diff(sy[name], sy["twin_mass"])):
            raise ValueError("Unexpected curvature/twin-mass cross term")
        change = W.diff(sy[name])
        if any(sp.expand(change[index, j]) != 0 or sp.expand(change[j, index]) != 0 for j in range(change.rows)):
            raise ValueError("A curvature direction does not annihilate the twin dust axis")
    print("RETUNED_MASS_STRUCTURE_SYMBOLIC_CHECKED", flush=True)
    records = []
    cases, _ = initial_values(
        system, GEOMETRIES[0], sp.Rational(1, 10), sp.Rational(1, 4), -1, prepare=fixture_prepare(action, (0, 0, 0))
    )
    for root, values, density in cases:
        (previous,) = (row for row in old["records"] if row.get("branch") == -1 and row.get("root") == root)
        if density <= 0 or abs(density - mp.mpf(previous["original_density"])) > mp.mpf("1e-40"):
            raise ValueError("Original positive-mass fixture differs from the archived screen")
        values[sy["k"]] = mp.mpf(10)
        op = system.evaluate(values, dps=70, tolerance="1e-30", max_condition="1e40")
        base = augmented(op)
        changes = [system._evaluate("retuned_mass_" + name, derivatives[name], op.background) for name in NAMES]
        first = complete(base, changes)
        if first["status"] != "positive_shift_floor":
            raise ValueError("Archived fixed-mass exclusion was not reconstructed")
        if abs(first["shift_floor"] - mp.mpf(previous["completion"]["shift_floor"])) > mp.mpf("1e-35"):
            raise ValueError("Archived fixed-mass floor was not reproduced")
        wnum = mp.zeros(base.rows, 1)
        wnum[index], wnum[n] = -mp.mpf(1) / 10, 1
        eta_num = values[sy["b"]] ** 2 / (2 * values[sy["X"]])
        floor0 = first["shift_floor"] - eta_num * density
        mass_limit = -floor0 / eta_num
        points = []
        for ratio in ("0.01", "0.05", "0.1", "0.5", "1", "2"):
            mass = density * mp.mpf(ratio)
            trial = base + eta_num * (mass - density) * (wnum * wnum.T)
            result = complete(trial, changes)
            if "shift_floor" not in result:
                raise ValueError("The compressed inertia or shift floor changed unexpectedly")
            predicted = first["shift_floor"] + eta_num * (mass - density)
            error = abs(result["shift_floor"] - predicted) / max(1, abs(predicted))
            if error > mp.mpf("1e-35"):
                raise ValueError("Mass-dependent shift-floor identity failed")
            row = dict(mass=mass, status=result["status"], floor=result["shift_floor"], formula_error=error)
            if result["status"] == "candidate":
                row["fixed_mass_curvatures"] = result["weights"]
                s, q = values[sy["trace_centre"]], values[sy["sq_centre"]]
                hs, hq, hm = result["weights"]
                shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
                volume = mp.sqrt(values[sy["X"]]) * (values[sy["a"]] * values[sy["b"]]) ** mp.mpf("1.5")
                implied_mass = density + values[sy["a0bar"]] ** 2 * volume * shift / (1 + values[sy["X"]])
                row.update(
                    implied_vacuum_offset=shift,
                    implied_equal_mass=implied_mass,
                    mass_self_consistency_error=implied_mass - mass,
                )
            points.append(row)
        records.append(
            dict(
                branch=-1,
                root=root,
                old_mass=density,
                eta=eta_num,
                old_floor=first["shift_floor"],
                zero_mass_floor=floor0,
                necessary_upper_mass=mass_limit,
                points=points,
            )
        )
        print("RETUNED_MASS_STRUCTURE_ROOT", root, "zero_floor", mp.nstr(floor0, 8), flush=True)
    report = dict(
        symbolic_mass_derivatives_verified=True,
        symbolic_dust_axis_separation_verified=True,
        records=records,
        scope="Anchored k=10 kinetic block at one fixed geometry and rational jet. Positive mass "
        "samples vary independently of the vacuum constraint; fixed-mass curvature "
        "completions are candidate constructions, not self-consistent retuned solutions. "
        "The finite samples and local structure do not prove a globally stable action, "
        "cosmological history, scalar propagation or transfer functions.",
    )
    Path("retuned_mass_structure.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
