"""Symbolically classify a restricted frozen BIMOND vector principal family.

The family has positive Einstein-Hilbert signs, anchored supplementary
curvatures and one transverse polarization. Background and matter equations,
scalar stability and full cosmological evolution are not imposed.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_symbolic import principal_part
from verify_bimond_independent_curvatures import anchor, make_action


def simp(expr):
    return sp.factor(sp.powsimp(sp.cancel(expr), force=True))


def require_zero(expr, label):
    value = simp(expr)
    if value != 0:
        raise ValueError(f"{label} failed: {value}")


action = make_action("vector")
sy = action.symbols
r, x, m, trace_coeff, q = sp.symbols("r x m l q", positive=True)
# q may have either sign, unlike the positive scales and kinetic parameters.
q = sp.Symbol("q", real=True)
volume = sp.sqrt(x) * r ** sp.Rational(3, 2)
background = {sy["a"]: 1, sy["b"]: r, sy["X"]: x, sy["alpha"]: 1, sy["beta"]: 1}
weights = {sy["Mprime"]: m / volume, sy["trace_weight"]: trace_coeff / m, sy["sq_weight"]: q / m}
principal = principal_part(action).subs(anchor(action), simultaneous=True)
principal = sp.expand(principal.subs(background, simultaneous=True).subs(weights, simultaneous=True))
P, S, Q, T = action.fields
Pd, Sd, Qd, Td = action.time_derivatives
Pz, Sz, Qz, Tz = action.spatial_derivatives
cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
fourier = {
    P: 0,
    Pd: 0,
    Pz: 0,
    Q: Q * cosine,
    Qd: Qd * cosine,
    Qz: -Q * sine,
    S: S * sine,
    Sd: Sd * sine,
    Sz: S * cosine,
    T: T * sine,
    Td: Td * sine,
    Tz: T * cosine,
}
raw = sp.expand(principal.subs(fourier, simultaneous=True))
averaged = sp.expand((raw.subs({cosine: 1, sine: 0}) + raw.subs({cosine: 0, sine: 1})) / 2)
fields, velocities = (Q, S, T), (Qd, Sd, Td)
K = sp.hessian(averaged, velocities)
B = sp.Matrix([[sp.diff(averaged, v, z) for z in fields] for v in velocities])
D = sp.hessian(averaged, fields)
change = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 1, -1]])
K, B, D = (change.T * matrix * change for matrix in (K, B, D))
for i in range(3):
    require_zero(K[1, i], "common-shift kinetic row")
require_zero(B[1, 1], "common-shift mixed diagonal")
idx = (0, 2)
denominator = D[1, 1]
C = sp.Matrix([B[i, 1] - B[1, i] for i in idx])
E = sp.Matrix([D[i, 1] for i in idx])
Kr = sp.Matrix([[K[i, j] for j in idx] for i in idx]) - C * C.T / denominator
Br = sp.Matrix([[B[i, j] for j in idx] for i in idx]) - C * E.T / denominator
Dr = sp.Matrix([[D[i, j] for j in idx] for i in idx]) - E * E.T / denominator
Gyro = Br - Br.T
print("VECTOR_FAMILY_ACTION_REDUCED", flush=True)
s, t = (r / x) ** 2, r**3 / x
L = 1 + t - q * (1 - s) ** 2
u = 1 - m
v = 1 - q * (1 - s)
d = (m - 3 * q) * (1 - s)
alpha = u - v**2 / L
beta = u - (v - d) ** 2 / L
gamma = u - v * (v - d) / L
require_zero(denominator - L / 4, "common-shift denominator")
expectedK = sp.diag(beta / 4, trace_coeff)
expectedD = sp.diag(trace_coeff, alpha / 4)
expectedGyro = sp.Matrix([[0, trace_coeff + gamma / 4], [-trace_coeff - gamma / 4, 0]])
for name, actual, expected in (
    ("kinetic", Kr, expectedK),
    ("potential", Dr, expectedD),
    ("gyroscopic", Gyro, expectedGyro),
):
    for a, b in zip(actual, expected, strict=True):
        require_zero(a - b, f"reduced {name}")
require_zero(gamma**2 - alpha * beta - u * d**2 / L, "quadratic identity")
lam = sp.Symbol("lambda", real=True)
poly = sp.Poly(simp((Kr * lam**2 + Gyro * lam - Dr).det()), lam)
if poly.degree() != 4 or any(simp(poly.nth(i)) != 0 for i in (1, 3)):
    raise ValueError("Vector characteristic is not an even quartic")
p4, p2, p0 = (simp(poly.nth(i)) for i in (4, 2, 0))
for actual, expected, label in (
    (p4, trace_coeff * beta / 4, "p4"),
    (p2, trace_coeff * gamma / 2 + u * d**2 / (16 * L), "p2"),
    (p0, trace_coeff * alpha / 4, "p0"),
):
    require_zero(actual - expected, label)
delta = u * d**2 / L
require_zero(
    p2**2 - 4 * p4 * p0 - delta * (trace_coeff**2 / 4 + trace_coeff * gamma / 16 + delta / 256),
    "characteristic discriminant",
)
print("VECTOR_FAMILY_IDENTITIES_VERIFIED", flush=True)
tensor = make_action("tensor")
ts = tensor.symbols
tb = {ts["a"]: 1, ts["b"]: r, ts["X"]: x, ts["alpha"]: 1, ts["beta"]: 1}
tw = {ts["Mprime"]: m / volume, ts["trace_weight"]: trace_coeff / m, ts["sq_weight"]: q / m}
tp = (
    principal_part(tensor)
    .subs(anchor(tensor), simultaneous=True)
    .subs(tb, simultaneous=True)
    .subs(tw, simultaneous=True)
)
Kt = sp.hessian(tp, tensor.time_derivatives) * 2
Gt = -sp.hessian(tp, tensor.spatial_derivatives) * 2
A = sp.diag(1, t) + (q - m) * sp.Matrix([[1, -1], [-1, 1]]) - q * sp.Matrix([[1, -s], [-s, s**2]])
expectedKt = A - d * sp.Matrix([[0, 1], [1, -2]])
for actual, expected in zip(Kt, expectedKt, strict=True):
    require_zero(actual - expected, "tensor-vector kinetic identity")
require_zero(Kt.det() - L * beta, "tensor determinant identity")
require_zero(A.det() - L * alpha, "static shift determinant identity")
print("VECTOR_FAMILY_TENSOR_CHECKED", flush=True)
examples = []
with mp.workdps(70):
    for label, qvalue in (
        ("previous_candidate", -sp.Rational(1, 4)),
        ("local_coefficient_counterexample", sp.Rational(1, 16)),
    ):
        sample = {r: 1 / sp.sqrt(2), x: sp.sqrt(2), m: sp.Rational(1, 4), trace_coeff: sp.Rational(1, 40), q: qvalue}

        def numeric(expr):
            value = sp.simplify(expr.subs(sample))
            if value.free_symbols:
                raise ValueError(f"Numerical example has unresolved symbols {value.free_symbols}: {value}")
            return mp.mpf(str(sp.N(value, 75)))

        p4n, p2n, p0n = map(numeric, (p4, p2, p0))
        discriminant = p2n**2 - 4 * p4n * p0n
        roots = [(-p2n + sign * mp.sqrt(discriminant)) / (2 * p4n) for sign in (-1, 1)]

        def tensor_values(matrix):
            return mp.matrix([[numeric(matrix[i, j]) for j in range(2)] for i in range(2)])

        Ktn, Gtn, Krn = map(tensor_values, (Kt, Gt, Kr))
        examples.append(
            dict(
                label=label,
                q=str(qvalue),
                alpha=mp.nstr(numeric(alpha), 45),
                beta=mp.nstr(numeric(beta), 45),
                d=mp.nstr(numeric(d), 45),
                vector_kinetic_eigenvalues=[mp.nstr(z, 45) for z in mp.eigsy(Krn, eigvals_only=True)],
                tensor_kinetic_eigenvalues=[mp.nstr(z, 45) for z in mp.eigsy(Ktn, eigvals_only=True)],
                tensor_gradient_eigenvalues=[mp.nstr(z, 45) for z in mp.eigsy(Gtn, eigvals_only=True)],
                squared_rates=[mp.nstr(z, 45) for z in roots],
            )
        )
    if not (
        mp.mpf(examples[0]["alpha"]) < 0
        and mp.mpf(examples[1]["alpha"]) > 0
        and all(
            mp.mpf(z) > 0
            for z in examples[1]["vector_kinetic_eigenvalues"]
            + examples[1]["tensor_kinetic_eigenvalues"]
            + examples[1]["tensor_gradient_eigenvalues"]
        )
        and all(mp.mpf(z) < 0 for z in examples[1]["squared_rates"])
    ):
        raise ValueError("Sample examples do not demonstrate the stated restricted sign cases")
report = dict(
    symbolic_identities_verified=True,
    definitions={
        "s": "r**2/x**2",
        "t": "r**3/x",
        "L": "1+t-q*(1-s)**2",
        "u": "1-m",
        "v": "1-q*(1-s)",
        "d": "(m-3*q)*(1-s)",
        "alpha": "u-v**2/L",
        "beta": "u-(v-d)**2/L",
        "gamma": "u-v*(v-d)/L",
    },
    characteristic={"p4": "l*beta/4", "p2": "l*gamma/2+u*d**2/(16*L)", "p0": "l*alpha/4"},
    principal_branch_conditions=(
        "For u,L,l,beta>0 and nonzero common-shift denominator, "
        "alpha<0 implies one positive lambda^2. For alpha>0 and d!=0, gamma>0 and "
        "both lambda^2 roots are negative. Degenerate surfaces need separate analysis."
    ),
    energy_scope="A negative pair of lambda^2 roots does not imply a positive Hamiltonian; "
    "when the reduced D form is positive its frozen quadratic energy is indefinite.",
    examples=examples,
    scope="Anchored-curvature positive-EH family, one polarization, frozen principal gravity. "
    "The counterexample is only a local coefficient set: no compatible on-shell background, "
    "matter, scalar stability, global action or cosmological history is established.",
)
Path("vector_family.json").write_text(json.dumps(report, indent=2) + "\n")
