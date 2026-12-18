"""Verify unreduced finite-k vector equations on an on-shell BIMOND background."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_vector_evolution import vector_routhian
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def numeric(expression, supplied):
    symbols = sorted(expression.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if symbol not in supplied]
    if missing:
        raise ValueError(f"Missing coefficients: {missing}")
    return sp.lambdify(symbols, expression, modules="mpmath", cse=True)(*(supplied[s] for s in symbols))


def matrix_values(rows):
    return mp.matrix([[mp.mpf(value) for value in row] for row in rows])


with mp.workdps(80):
    params = json.loads(Path("case_01.json").read_text())["parameters"]
    reference = json.loads(Path("reference_vector.json").read_text())
    scalar = make_action("scalar", include_matter=True)
    system, algebraic = reduction(scalar, trace=True)
    if not algebraic:
        raise ValueError("The scalar common shift is not algebraic")
    vector = make_action("vector")
    raw = vector_routhian(vector, system)
    accelerations = sp.symbols("Q_ddot S_ddot R_shift_ddot", real=True)
    fields, rates = raw.fields, raw.velocities
    # Independent total derivative of each action momentum, allowing arbitrary
    # time-varying background and canonical source parameters.
    direct = []
    for field, velocity in zip(fields, rates, strict=True):
        momentum = sp.diff(raw.lagrangian, velocity)
        total = system.dt(momentum)
        total += sum(sp.diff(momentum, q) * qd for q, qd in zip(fields, rates, strict=True))
        total += sum(sp.diff(momentum, qd) * qdd for qd, qdd in zip(rates, accelerations, strict=True))
        direct.append(sp.expand(total - sp.diff(raw.lagrangian, field)))
    reconstructed = (raw.kinetic * sp.Matrix(accelerations)
                     + (raw.kinetic_dot + raw.mixed - raw.mixed.T) * sp.Matrix(rates)
                     + (raw.mixed_dot - raw.potential) * sp.Matrix(fields) - raw.source)
    if any(sp.expand(direct[i] - reconstructed[i]) != 0 for i in range(3)):
        raise ValueError("Unreduced vector Euler-Lagrange blocks are inconsistent")
    values = {system.symbols[key]: mp.mpf(value) for key, value in params.items() if key in system.symbols}
    values[system.symbols["k"]] = mp.mpf(10000)
    z = system._evaluate("vector_initial_z", system.z, values)
    for name, val in zip(("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth"),
                         SignedRationalInteraction().jet(z), strict=True):
        values[system.symbols[name]] = val
    operator = system.evaluate(values, dps=80, tolerance="1e-30", max_condition="1e40", reduce=False)
    change = mp.matrix([[1, 0, 0], [0, 1, 0], [0, 1, -1]])
    differences = {}
    for label, expression in (("kinetic", raw.kinetic), ("mixed", raw.mixed), ("potential", raw.potential)):
        measured = numeric(expression, operator.background)
        expected = change.T * matrix_values(reference[label]) * change
        error = mp.norm(measured - expected) / max(1, mp.norm(expected))
        if error > mp.mpf("1e-40"):
            raise ValueError(f"Finite-k vector {label} does not match the independently archived matrix")
        differences[label] = mp.nstr(error, 45)
    kd = numeric(raw.kinetic_dot, operator.background)
    bd = numeric(raw.mixed_dot, operator.background)
    if not all(mp.isfinite(value) for matrix in (kd, bd) for value in matrix):
        raise ValueError("Nonfinite background derivatives")
    report = dict(candidate=1, time="0", k="10000", raw_fields=list(map(str, fields)),
                  canonical_sources=list(map(str, raw.source)), euler_lagrange_identity=True,
                  matrix_reference_relative_errors=differences,
                  kinetic_dot_norm=mp.nstr(mp.norm(kd), 45), mixed_dot_norm=mp.nstr(mp.norm(bd), 45),
                  background_energy_residual=mp.nstr(operator.diagnostics["energy_residual"], 45),
                  background_tadpole_residual=mp.nstr(operator.diagnostics["tadpole_residual"], 45),
                  scope="Exact unreduced local vector action and background derivatives. "
                        "No evolution, primordial mode, radiation vorticity or transfer function.")
    Path("vector_evolution.json").write_text(json.dumps(report, indent=2) + "\n")
