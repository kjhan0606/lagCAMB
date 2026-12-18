"""Check the bordered vector equations at an evolving BIMOND background point."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_vector_evolution import bordered_vector_rhs, vector_routhian
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def compiler(expr):
    symbols = sorted(expr.free_symbols, key=str)
    fn = sp.lambdify(symbols, expr, modules="mpmath", cse=True)
    return lambda values: fn(*(values[symbol] for symbol in symbols))


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


with mp.workdps(80):
    if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] != "--retuned"):
        raise ValueError("Expected no arguments or --retuned")
    retuned = len(sys.argv) == 2
    system, ok = reduction(make_action("scalar", include_matter=True), trace=True)
    if not ok:
        raise ValueError("Scalar background has an invalid auxiliary constraint")
    if retuned:
        from bimond_retuned_fixture import retuned_fixture
        params, interaction, interaction_shift = retuned_fixture(system)
    else:
        params = json.loads(Path("case_01.json").read_text())["parameters"]
        interaction, interaction_shift = None, mp.mpf(0)
    vector = vector_routhian(make_action("vector"), system)
    Bddot, Ddot = vector.bordered_derivatives(system)
    expressions = (vector.kinetic, vector.mixed, vector.potential, vector.kinetic_dot,
                   vector.mixed_dot, Bddot, Ddot)
    functions = [compiler(expr) for expr in expressions]
    background = BackgroundHistory(system, params, k=10000, end_time="0.00001", dps=80, degree=24,
                                   background_tolerance="1e-52", on_shell_tolerance="1e-30", max_condition="1e40",
                                   interaction=interaction)
    time = background.end_time / 2
    step = background.end_time / 256
    center = background.unreduced_operator(time).background
    K, B, D, Kd, Bd, Bdd, Dd = [function(center) for function in functions]
    errors = []
    for h in (step, step / 2):
        plus = background.unreduced_operator(time + h).background
        minus = background.unreduced_operator(time - h).background
        differences = ((functions[4](plus) - functions[4](minus)) / (2 * h),
                       (functions[2](plus) - functions[2](minus)) / (2 * h))
        errors.append((relative(differences[0], Bdd), relative(differences[1], Dd)))
    if any(not mp.isfinite(coarse) or not mp.isfinite(fine) or fine > mp.mpf("1e-5")
           or fine > coarse * mp.mpf("0.4") for coarse, fine in zip(errors[0], errors[1], strict=True)):
        raise ValueError("Bordered derivative finite differences did not converge")
    H, G, Gd = Kd + B - B.T, Bd - D, Bdd - Dd
    dynamics = (0, 2)
    pos, vel = mp.matrix([mp.mpf("0.0002"), mp.mpf("-0.0001")]), mp.matrix([mp.mpf("0.0004"), mp.mpf("0.0003")])
    source = mp.matrix([0, mp.mpf("0.000001"), mp.mpf("0.000002")])
    coefficient = G[1, 1]
    if abs(coefficient) < mp.mpf("1e-40") * max(1, mp.norm(G)):
        raise ValueError("Initial common shift cannot be constructed by ordinary elimination")
    shift = (source[1] - sum(H[1, j] * vel[i] + G[1, j] * pos[i] for i, j in enumerate(dynamics))) / coefficient
    state = mp.matrix([pos[0], pos[1], vel[0], vel[1], shift])
    rhs, diagnostics = bordered_vector_rhs(K, B, D, Kd, Bd, Bdd, Dd, state, source,
                                            tolerance="1e-30", max_condition="1e40")
    position = mp.matrix([pos[0], shift, pos[1]])
    velocity = mp.matrix([vel[0], rhs[4], vel[1]])
    acceleration = mp.matrix([rhs[2], 0, rhs[3]])
    equations = K * acceleration + H * velocity + G * position - source
    equation_error = mp.norm(equations) / max(1, mp.norm(K) * mp.norm(acceleration),
                                              mp.norm(H) * mp.norm(velocity), mp.norm(G) * mp.norm(position))
    Cdot = Bd - Bd.T
    constraint_derivative = (sum(H[1, j] * acceleration[j] + Cdot[1, j] * velocity[j]
                                 + G[1, j] * velocity[j] + Gd[1, j] * position[j] for j in range(3)))
    if equation_error > mp.mpf("1e-30") or abs(constraint_derivative) > mp.mpf("1e-30"):
        raise ValueError("Bordered state failed original equations or differentiated constraint")
    # Independently difference the original shift constraint on the evolving
    # background. State Taylor values have the same local first derivatives;
    # their higher derivatives do not affect the centered derivative's limit.
    constraint_scales = [abs(H[1, j] * acceleration[j]) + abs(Cdot[1, j] * velocity[j])
                         + abs(G[1, j] * velocity[j]) + abs(Gd[1, j] * position[j]) for j in range(3)]
    constraint_scale = max(1, sum(constraint_scales))
    constraint_differences = []
    for h in (step, step / 2):
        sampled = []
        for sign in (-1, 1):
            offset = sign * h
            local = background.unreduced_operator(time + offset).background
            local_B, local_D, local_Kd, local_Bd = [functions[i](local) for i in (1, 2, 3, 4)]
            local_H, local_G = local_Kd + local_B - local_B.T, local_Bd - local_D
            q = position + offset * velocity + offset**2 * acceleration / 2
            qd = velocity + offset * acceleration
            sampled.append((local_H * qd + local_G * q - source)[1])
        derivative = (sampled[1] - sampled[0]) / (2 * h)
        constraint_differences.append(abs(derivative - constraint_derivative) / constraint_scale)
    if (not all(mp.isfinite(value) for value in constraint_differences)
            or constraint_differences[1] > mp.mpf("1e-5")
            or constraint_differences[1] > constraint_differences[0] * mp.mpf("0.4")):
        raise ValueError("Original shift-constraint finite difference did not converge")
    report = dict(candidate=0 if retuned else 1, retuned=retuned,
                  interaction_constant_shift=mp.nstr(interaction_shift,45),
                  initial_common_shift=mp.nstr(shift,45),
                  time=mp.nstr(time, 45), k=10000,
                  difference_steps=[mp.nstr(step, 45), mp.nstr(step / 2, 45)],
                  derivative_errors=[[mp.nstr(v, 45) for v in row] for row in errors],
                  equation_residual=mp.nstr(equation_error, 45),
                  constraint_derivative_residual=mp.nstr(constraint_derivative, 45),
                  constraint_difference_errors=[mp.nstr(value, 45) for value in constraint_differences],
                  diagnostics={name: mp.nstr(value, 45) for name, value in diagnostics.items()},
                  scope="One instantaneous constrained state; no numerical vector integration or transfer function.")
    Path("vector_bordered_real.json").write_text(json.dumps(report, indent=2) + "\n")
