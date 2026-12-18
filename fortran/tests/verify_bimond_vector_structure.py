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
    kinetic = numeric(sp.hessian(lagrangian, dq), values)
    mixed = numeric(sp.Matrix([[sp.diff(lagrangian, v, x) for x in q] for v in dq]), values)
    potential = numeric(sp.hessian(lagrangian, q), values)
    if mp.norm(kinetic - kinetic.T) > mp.mpf("1e-65") * max(1, mp.norm(kinetic)):
        raise ValueError("Vector velocity Hessian is not symmetric")
    singular = mp.svd(kinetic, compute_uv=False)
    scale = max(singular)
    cutoff = max(mp.mpf("1e-65"), scale * mp.mpf("1e-40"))
    eigenvalues = mp.eigsy(kinetic, eigvals_only=True)
    report = dict(candidate=1, time="0", k="10000", z=mp.nstr(z, 45),
                  variables=["Q", "S", "T"], gauge="P=0",
                  kinetic=matrix_rows(kinetic), mixed=matrix_rows(mixed), potential=matrix_rows(potential),
                  kinetic_eigenvalues=[mp.nstr(x, 45) for x in eigenvalues],
                  kinetic_singular_values=[mp.nstr(x, 45) for x in singular],
                  rank_cutoff=mp.nstr(cutoff, 45), numerical_rank=sum(x > cutoff for x in singular),
                  shift_velocity_block=matrix_rows(kinetic[1:, 1:]),
                  scope="Gauge-fixed gravitational action only. Matter vorticity and physical constraint reduction are absent.")
    Path("vector_structure.json").write_text(json.dumps(report, indent=2) + "\n")
