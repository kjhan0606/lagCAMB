"""Inspect gravitational vector constraints for an extended BIMOND fixture.

This diagnostic fixes one common spatial gauge and computes the finite-k
quadratic gravitational matrices. It excludes matter vorticity and does not
classify physical modes or establish stability.
"""

import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_symbolic import quadratic_action


def numeric(expression, supplied):
    symbols = sorted(expression.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if str(symbol) not in supplied]
    if missing:
        raise ValueError(f"Missing vector coefficients: {missing}")
    function = sp.lambdify(symbols, expression, modules="mpmath", cse=True)
    return function(*(supplied[str(symbol)] for symbol in symbols))


def matrix_rows(matrix):
    return [[mp.nstr(matrix[i, j], 45) for j in range(matrix.cols)] for i in range(matrix.rows)]


with mp.workdps(80):
    params = json.loads(Path("case_01.json").read_text())["parameters"]
    values = {key: mp.mpf(value) for key, value in params.items()}
    action = quadratic_action("vector", trace_interaction=True, sq_interaction=True,
                              combined_argument=True, independent_curvatures=True)
    if sp.expand(action.Z1) != 0 or sp.expand(action.lagrangian1) != 0:
        raise ValueError("The transverse first-order action did not vanish")
    z = numeric(action.Z0, values)
    for name, value in zip(("Mbar", "Mprime", "Msecond"), SignedRationalInteraction().jet(z)[:3], strict=True):
        values[name] = value
    values["k"] = mp.mpf(10000)
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    k = sp.Symbol("k", positive=True)
    cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
    fourier = {P: 0, Pd: 0, Pz: 0, Q: Q * cosine, Qd: Qd * cosine, Qz: -k * Q * sine,
               S: S * sine, Sd: Sd * sine, Sz: k * S * cosine,
               T: T * sine, Td: Td * sine, Tz: k * T * cosine}
    unaveraged = sp.expand(action.lagrangian2.subs(fourier, simultaneous=True))
    lagrangian = sp.expand((unaveraged.subs({cosine: 1, sine: 0}) +
                            unaveraged.subs({cosine: 0, sine: 1})) / 2)
    q, dq = (Q, S, T), (Qd, Sd, Td)
    if sp.Poly(lagrangian, *(q + dq)).total_degree() != 2:
        raise ValueError("Vector action is not quadratic in the perturbations")
    kinetic_symbolic = sp.hessian(lagrangian, dq)
    mixed_symbolic = sp.Matrix([[sp.diff(lagrangian, v, x) for x in q] for v in dq])
    potential_symbolic = sp.hessian(lagrangian, q)
    kinetic = numeric(kinetic_symbolic, values)
    mixed = numeric(mixed_symbolic, values)
    potential = numeric(potential_symbolic, values)
    if mp.norm(kinetic - kinetic.T) > mp.mpf("1e-65") * max(1, mp.norm(kinetic)):
        raise ValueError("Vector velocity Hessian is not symmetric")
    singular = mp.svd(kinetic, compute_uv=False)
    scale = max(singular)
    cutoff = max(mp.mpf("1e-65"), scale * mp.mpf("1e-40"))
    eigenvalues = mp.eigsy(kinetic, eigvals_only=True)
    # Change (Q,S,T) to (Q,S,R) with R=S-T. The common shift S is
    # algebraic only if its velocity Hessian row and self-mixed term
    # vanish identically. The latter avoids an uncomputed time derivative.
    change = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 1, -1]])
    k_new = sp.expand(change.T * kinetic_symbolic * change)
    b_new = sp.expand(change.T * mixed_symbolic * change)
    d_new = sp.expand(change.T * potential_symbolic * change)
    common_kinetic_zero = all(sp.expand(k_new[1, i]) == 0 for i in range(3))
    common_mixed_self_zero = sp.expand(b_new[1, 1]) == 0
    if not common_kinetic_zero or not common_mixed_self_zero:
        raise ValueError("The common-shift algebraic assumptions do not hold identically")
    k_eval, b_eval, d_eval = (numeric(expr, values) for expr in (k_new, b_new, d_new))
    dynamic = (0, 2)
    shift_coefficient = d_eval[1, 1]
    if abs(shift_coefficient) <= mp.mpf("1e-65"):
        raise ValueError("The common shift cannot be eliminated on this background")
    coupling = mp.matrix([b_eval[i, 1] - b_eval[1, i] for i in dynamic])
    bare = mp.matrix([[k_eval[i, j] for j in dynamic] for i in dynamic])
    reduced = bare - coupling * coupling.T / shift_coefficient
    reduced_eigenvalues = mp.eigsy(reduced, eigvals_only=True)
    report = dict(candidate=1, time="0", k="10000", z=mp.nstr(z, 45),
                  variables=["Q", "S", "T"], gauge="P=0",
                  kinetic=matrix_rows(kinetic), mixed=matrix_rows(mixed), potential=matrix_rows(potential),
                  kinetic_eigenvalues=[mp.nstr(x, 45) for x in eigenvalues],
                  kinetic_singular_values=[mp.nstr(x, 45) for x in singular],
                  rank_cutoff=mp.nstr(cutoff, 45), numerical_rank=sum(x > cutoff for x in singular),
                  shift_velocity_block=matrix_rows(kinetic[1:, 1:]),
                  common_shift_kinetic_zero=common_kinetic_zero,
                  common_shift_self_mixed_zero=common_mixed_self_zero,
                  shift_coefficient=mp.nstr(shift_coefficient, 45),
                  reduced_variables=["Q", "R=S-T"], reduced_kinetic=matrix_rows(reduced),
                  reduced_kinetic_eigenvalues=[mp.nstr(x, 45) for x in reduced_eigenvalues],
                  scope="Gauge-fixed gravitational action only. Matter vorticity and physical constraint reduction are absent.")
    Path("vector_structure.json").write_text(json.dumps(report, indent=2) + "\n")
