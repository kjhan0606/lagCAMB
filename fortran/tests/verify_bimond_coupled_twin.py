"""Two positive-EH BIMOND scalar histories with equal comoving dust masses. Grammar only."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import established_fixture

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
import bimond_history as history
from bimond_scalar import constrained_scalar_system
from bimond_symbolic import quadratic_action


def equal_mass_seed(system, sign):
    values = established_fixture(system, sign)
    sy = system.symbols
    # The fixture solves the energy equation for ordinary density as a function of twin mass.
    rho, mass = sy["dust_density"], sy["twin_mass"]
    roots = sp.solve(values[sy["a"]] ** 3 * values[rho] - mass, mass)
    if len(roots) != 1 or not roots[0].evalf(60) > 0:
        raise ValueError("No unique positive equal-count mass solution")
    values[mass] = roots[0]
    values[rho] = values[rho].subs(mass, roots[0])
    return {str(k): v for k, v in values.items() if not str(k).startswith("M")}


def check_geodesic(operator, basis):
    sy = operator.system.symbols
    bg = operator.background
    b, lapse, v, w, k = (bg[sy[name]] for name in ("b", "X", "V", "W", "k"))
    shift, rate = history.shift_and_rate(operator, basis)
    acc = operator.acceleration(basis[:6, :], basis[6:, :])
    p = b**2 / lapse * (shift[1, :] - basis[11, :] / k)
    pdot = (2 * v - w) * p + b**2 / lapse * (rate[1, :] - acc[5, :] / k)
    drive = k * lapse * basis[1, :]
    return mp.norm(pdot - drive) / max(1, mp.norm(pdot), mp.norm(drive))


def case(system, sign):
    seed = equal_mass_seed(system, sign)
    bg = history.BackgroundHistory(system, seed, k=10, end_time="0.001")
    if bg.branch != sign:
        raise ValueError("Wrong interaction branch")
    coarse, fine = [history.ScalarHistory(bg, steps=count, stages=6) for count in (2, 4)]
    samples = []
    for t in (mp.mpf(0), bg.end_time / 2, bg.end_time):
        op = bg.operator(t)
        matrix, _ = fine.evaluate(t)
        reference, _ = coarse.evaluate(t)
        change = mp.norm(matrix - reference) / max(1, mp.norm(matrix))
        require(change, "1e-12", "Basis refinement")
        residual = check_geodesic(op, matrix)
        require(residual, "1e-40", "Twin geodesic")
        second, error = history.shift_second_derivative(fine, t)
        require(error["step_difference_relative"], "1e-40", "Shift acceleration")
        raw, ordinary = history.reconstruction_residuals(fine, t, second)
        require(max(raw.values()), "1e-40", "Reconstruction")
        eig = list(mp.eigsy(op.kinetic, eigvals_only=True))
        twin = matrix[5, :] - 2 * matrix[2, :] - matrix[3, :]
        ordinary /= op.background[system.symbols["dust_density"]]
        samples.append(dict(tau=t, kinetic=eig, negative_directions=sum(x < 0 for x in eig),
                            geodesic_residual=residual, refinement=change, reconstruction=raw,
                            ordinary_delta=list(ordinary), twin_delta=list(twin),
                            relative_count=list(ordinary + 3 * matrix[0, :] - matrix[5, :])))
    return dict(branch=sign, initial={key: str(value) for key, value in seed.items()}, samples=samples,
                maximum_constraint=bg.maximum_constraint, maximum_tadpole=bg.maximum_tadpole,
                maximum_dense_defect=fine.maximum_dense_defect_relative)


if __name__ == "__main__":
    with mp.workdps(100):
        action = quadratic_action("scalar", include_matter=True)
        system = constrained_scalar_system(action, twin_dust=True)
        fields = list(map(str, system.dynamic_fields))
        if fields != ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]:
            raise ValueError("Unexpected dynamical ordering")
        report = dict(fields=fields, basis=fields + [name + "_dot" for name in fields], k=10,
                      physical_transfer_functions=False, primordial_initial_modes=False,
                      cases=[case(system, sign) for sign in (1, -1)])
        with Path("coupled.json").open("x") as output:
            json.dump(serialized(report, 45), output, indent=2, allow_nan=False)
            output.write("\n")
