"""Local visible-sector source projection of retuned BIMOND tensor modes.

The two tensor principal matrices use the action and coordinate normalization
of tensor_matrices(). This does not propagate a wave or compute an observable.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_symbolic import principal_part
from verify_bimond_independent_curvatures import anchor, make_action
from verify_bimond_sq_interaction import tensor_matrices

with mp.workdps(80):
    prior = json.loads(Path("retuned_precision.json").read_text())["tensor"]
    action = make_action("tensor")
    params = json.loads(Path("case_00.json").read_text())["parameters"]
    archived = json.loads(Path("retuned_background.json").read_text())["records"][0]
    if archived["status"] != "local_scalar_operator_evaluated":
        raise ValueError("The retuned background is not admitted by the scalar screen")
    shift = mp.mpf(archived["shift"])
    lookup = {name: mp.mpf(value) for name, value in params.items()}
    z_symbols = sorted(action.Z0.free_symbols, key=str)
    z = sp.lambdify(z_symbols, action.Z0, modules="mpmath", cse=True)(*(lookup[str(s)] for s in z_symbols))
    lookup.update(
        zip(
            ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth"),
            SignedRationalInteraction(m0=mp.nstr(shift, 45)).jet(z),
            strict=True,
        )
    )
    zero = {action.symbols[name]: 0 for name in ("trace_curvature", "sq_curvature", "mixed_curvature")}
    principal = principal_part(action)
    if sp.expand((principal - principal.subs(zero)).subs(anchor(action), simultaneous=True)) != 0:
        raise ValueError("Anchored independent curvature changes the tensor principal action")
    symbols, tensor = tensor_matrices(combined_argument=True)
    K, G = tensor(*(lookup[str(symbol)] for symbol in symbols))
    if min(mp.eigsy(K, eigvals_only=True)) <= 0 or min(mp.eigsy(G, eigvals_only=True)) <= 0:
        raise ValueError("The archived tensor kinetic or gradient form is not positive")
    roots, vectors = mp.eig(K**-1 * G, left=False, right=True)
    if any(abs(mp.im(root)) > mp.mpf("1e-50") for root in roots):
        raise ValueError("Expected real tensor squared speeds")
    order = sorted(range(2), key=lambda i: mp.re(roots[i]))
    normalized = []
    for index in order:
        v = vectors[:, index]
        norm2 = (v.T * K * v)[0]
        if abs(mp.im(norm2)) > mp.mpf("1e-50") or mp.re(norm2) <= 0:
            raise ValueError("Tensor eigenvector has an invalid kinetic norm")
        v /= mp.sqrt(norm2)
        if mp.re(v[0]) < 0:
            v = -v
        root = mp.re(roots[index])
        error = mp.norm(G * v - root * K * v) / max(1, mp.norm(G * v), abs(root) * mp.norm(K * v))
        if error > mp.mpf("1e-55"):
            raise ValueError("Tensor generalized eigenmode residual is too large")
        normalized.append((root, v, error))
    cross = abs((normalized[0][1].T * K * normalized[1][1])[0])
    weights = [abs(item[1][0]) ** 2 for item in normalized]
    completeness = abs(sum(weights) - (K**-1)[0, 0]) / max(1, abs((K**-1)[0, 0]))
    if cross > mp.mpf("1e-55") or completeness > mp.mpf("1e-55"):
        raise ValueError("K-normalized tensor completeness failed")
    static_error = abs(
        sum(weight / item[0] for item, weight in zip(normalized, weights, strict=True)) - (G**-1)[0, 0]
    ) / max(1, abs((G**-1)[0, 0]))
    propagator_errors = []
    for u in (mp.mpf(0), mp.mpf("0.1"), mp.mpf(2)):
        direct = ((G - u * K) ** -1)[0, 0]
        pole_sum = sum(weight / (item[0] - u) for item, weight in zip(normalized, weights, strict=True))
        propagator_errors.append(abs(direct - pole_sum) / max(1, abs(direct)))
    if static_error > mp.mpf("1e-55") or max(propagator_errors) > mp.mpf("1e-55"):
        raise ValueError("Tensor visible-source pole decomposition failed")
    reference = sorted(mp.mpf(str(value)) for value in prior["squared_speeds"])
    if any(
        abs(item[0] - ref) > mp.mpf("1e-40") * max(1, abs(ref)) for item, ref in zip(normalized, reference, strict=True)
    ):
        raise ValueError("Tensor speeds differ from the prior precision audit")
    modes = [
        dict(
            squared_speed=mp.nstr(root, 45),
            ordinary_component=mp.nstr(v[0], 45),
            twin_component=mp.nstr(v[1], 45),
            visible_source_weight=mp.nstr(weight, 45),
            visible_source_fraction=mp.nstr(weight / sum(weights), 45),
            eigenmode_residual=mp.nstr(error, 45),
        )
        for (root, v, error), weight in zip(normalized, weights, strict=True)
    ]
    report = dict(
        candidate=0,
        interaction_constant_shift=mp.nstr(shift, 45),
        modes=modes,
        orthogonality_error=mp.nstr(cross, 45),
        completeness_error=mp.nstr(completeness, 45),
        static_completeness_error=mp.nstr(static_error, 45),
        propagator_errors=[mp.nstr(error, 45) for error in propagator_errors],
        ordinary_source_normalization=mp.nstr((K**-1)[0, 0], 45),
        scope="One frozen retuned background. Relative source fractions use a unit source "
        "coupled only to the ordinary metric and K-normalized local eigenvectors. "
        "They are not source amplitudes, luminosity distances, arrival times or "
        "constraints from any gravitational-wave observation.",
    )
    Path("tensor_coupling.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)
