"""Cross-check vector coefficient time derivatives on an evolving background."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_vector_evolution import vector_routhian
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def compile_matrix(expr):
    symbols = sorted(expr.free_symbols, key=str)
    function = sp.lambdify(symbols, expr, modules="mpmath", cse=True)

    def evaluate(values):
        return function(*(values[s] for s in symbols))

    return evaluate


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


with mp.workdps(80):
    params = json.loads(Path("case_01.json").read_text())["parameters"]
    scalar = make_action("scalar", include_matter=True)
    system, algebraic = reduction(scalar, trace=True)
    if not algebraic:
        raise ValueError("Scalar common shift is not algebraic")
    raw = vector_routhian(make_action("vector"), system)
    functions = [
        compile_matrix(expr) for expr in (raw.kinetic, raw.mixed, raw.potential, raw.kinetic_dot, raw.mixed_dot)
    ]
    bg = BackgroundHistory(
        system,
        params,
        k=10000,
        end_time="0.00001",
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
    )
    time = bg.end_time / 2
    step = bg.end_time / 256

    def sample(t):
        return bg.unreduced_operator(t).background

    center = sample(time)
    K, B, D, Kdot, Bdot = (fn(center) for fn in functions)
    errors = []
    for h in (step, step / 2):
        plus, minus = sample(time + h), sample(time - h)
        finite_k = (functions[0](plus) - functions[0](minus)) / (2 * h)
        finite_b = (functions[1](plus) - functions[1](minus)) / (2 * h)
        errors.append((relative(finite_k, Kdot), relative(finite_b, Bdot)))
    if any(
        not mp.isfinite(coarse) or not mp.isfinite(fine) or fine > mp.mpf("1e-5") or fine > coarse * mp.mpf("0.4")
        for coarse, fine in zip(errors[0], errors[1], strict=True)
    ):
        raise ValueError("Vector background derivative did not meet the finite-difference convergence gate")
    shift = D[1, 1]
    shift_relative = abs(shift) / max(1, mp.norm(D))
    if abs(shift) < mp.mpf("1e-50") or shift_relative < mp.mpf("1e-40"):
        raise ValueError("Vector common-shift constraint is unresolved")
    dyn = (0, 2)
    coupling = mp.matrix([B[i, 1] - B[1, i] for i in dyn])
    reduced = mp.matrix([[K[i, j] for j in dyn] for i in dyn]) - coupling * coupling.T / shift
    singular = mp.svd(reduced, compute_uv=False)
    if min(singular) <= 0:
        raise ValueError("Vector reduced kinetic matrix is singular")
    condition = max(singular) / min(singular)
    if not mp.isfinite(condition) or condition > mp.mpf("1e40"):
        raise ValueError("Vector reduced kinetic matrix is unresolved")
    eigenvalues = mp.eigsy(reduced, eigvals_only=True)
    report = dict(
        candidate=1,
        k=10000,
        time=mp.nstr(time, 45),
        difference_steps=[mp.nstr(step, 45), mp.nstr(step / 2, 45)],
        derivative_relative_errors=[[mp.nstr(value, 45) for value in row] for row in errors],
        shift_coefficient=mp.nstr(shift, 45),
        shift_relative_scale=mp.nstr(shift_relative, 45),
        kinetic_condition=mp.nstr(condition, 45),
        kinetic_eigenvalues=[mp.nstr(x, 45) for x in eigenvalues],
        kinetic_positive=bool(min(eigenvalues) > 0),
        max_background_energy_residual=mp.nstr(bg.maximum_constraint, 45),
        max_background_tadpole_residual=mp.nstr(bg.maximum_tadpole, 45),
        scope="One short on-shell trajectory and local finite differences, not a vector integration or transfer function.",
    )
    Path("vector_timecheck.json").write_text(json.dumps(report, indent=2) + "\n")
