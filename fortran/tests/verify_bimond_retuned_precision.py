"""Check kinetic inertia and normalization on the positive retuned fixture.

This local diagnostic does not establish dynamical stability or a viable
cosmological history. Background inputs are reconstructed at each precision.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction, tensor_matrices


def strings(obj):
    if isinstance(obj, dict):
        return {k: strings(v) for k, v in obj.items()}
    if isinstance(obj, (tuple, list)):
        return [strings(v) for v in obj]
    if isinstance(obj, (mp.mpf, mp.mpc)):
        if isinstance(obj, mp.mpc):
            return [mp.nstr(obj.real, 45), mp.nstr(obj.imag, 45)]
        return mp.nstr(obj, 45)
    return obj


def inertia(matrix):
    eig = list(mp.eigsy(matrix, eigvals_only=True))
    tol = mp.mpf("1e-35") * max(1, *map(abs, eig))
    return [sum(x > tol for x in eig), sum(x < -tol for x in eig), sum(abs(x) <= tol for x in eig)]


action = make_action("scalar", include_matter=True)
system, algebraic = reduction(action, trace=True)
if not algebraic:
    raise ValueError("The common shift is not algebraic")
print("RETUNED_PRECISION_SYSTEM_READY", flush=True)
tensor_symbols, tensor_function = tensor_matrices(combined_argument=True)
params = json.loads(Path("case_00.json").read_text())["parameters"]
prior = json.loads(Path("retuned_background.json").read_text())["records"][0]
if prior["status"] != "local_scalar_operator_evaluated":
    raise ValueError("The archived candidate did not pass the local scalar screen")
entries = []
for precision in (60, 80):
    with mp.workdps(precision):
        sy = system.symbols
        values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
        s, q = values[sy["trace_centre"]], values[sy["sq_centre"]]
        hs, hq, hm = (values[sy[name]] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
        z = system._evaluate("precision_z", system.z, values)
        jet = SignedRationalInteraction(m0=mp.nstr(shift, precision)).jet(z)
        values.update(zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), jet))
        values[sy["dust_density"]] = values[sy["twin_mass"]] = mp.mpf(0)
        e0 = system._evaluate("precision_energy", system.energy, values)
        density = -e0 / (1 + values[sy["X"]])
        if density <= 0 or abs(density - mp.mpf(prior["refitted_equal_coordinate_density"])) > mp.mpf("1e-42"):
            raise ValueError("Could not reconstruct the positive retuned density")
        values[sy["dust_density"]] = values[sy["twin_mass"]] = density
        for wave in (10, 100, 1000, 10000):
            values[sy["k"]] = mp.mpf(wave)
            op = system.evaluate(values, dps=precision, tolerance="1e-30", max_condition="1e40")
            K = op.kinetic
            eigenvalues, vectors = mp.eigsy(K)
            index = list(map(str, system.dynamic_fields)).index("D_twin")
            vector = vectors[:, 0]
            residual = mp.norm(K * vector - eigenvalues[0] * vector) / max(1, mp.norm(K))
            transform = mp.eye(K.rows)
            transform[index, index] = wave
            transformed = transform.T * K * transform
            C, Ay, Kd = op.blocks["C"], op.blocks["Ay"], op.blocks["Kd"]
            n, m = K.rows, Ay.rows
            augmented = mp.matrix(n + m)
            augmented[:n, :n], augmented[:n, n:], augmented[n:, :n], augmented[n:, n:] = Kd, C, C.T, Ay
            full_i, aux_i, reduced_i, scaled_i = map(inertia, (augmented, Ay, K, transformed))
            if [full_i[i] - aux_i[i] for i in range(3)] != reduced_i or reduced_i != scaled_i:
                raise ValueError("Kinetic inertia disagrees across constraint elimination or rescaling")
            if residual > mp.mpf("1e-35"):
                raise ValueError("Scalar kinetic eigenpair residual is too large")
            entry = dict(
                dps=precision,
                k=wave,
                density=density,
                min_eigenvalue=eigenvalues[0],
                k2_min_eigenvalue=wave**2 * eigenvalues[0],
                max_eigenvalue=eigenvalues[K.rows - 1],
                twin_component_fraction=abs(vector[index]) ** 2 / mp.norm(vector) ** 2,
                twin_diagonal_before=Kd[index, index],
                twin_diagonal_after=K[index, index],
                kinetic_symmetry_error=mp.norm(K - K.T) / max(1, mp.norm(K)),
                eigenpair_residual=residual,
                inertia_augmented=full_i,
                inertia_auxiliary=aux_i,
                inertia_reduced=reduced_i,
                inertia_rescaled=scaled_i,
                rescaled_min_eigenvalue=mp.eigsy(transformed, eigvals_only=True)[0],
            )
            entries.append(strings(entry))
            print("RETUNED_PRECISION", precision, wave, entry["inertia_reduced"], flush=True)
        background = {str(symbol): value for symbol, value in op.background.items()}
        Kt, Gt = tensor_function(*(background[str(symbol)] for symbol in tensor_symbols))
        speeds = mp.eig(Kt**-1 * Gt, left=False, right=False)
        tensor = strings(
            dict(
                kinetic_eigenvalues=list(mp.eigsy(Kt, eigvals_only=True)),
                gradient_eigenvalues=list(mp.eigsy(Gt, eigvals_only=True)),
                squared_speeds=list(speeds),
                scope="Anchored independent curvature adds no tensor principal term; "
                "the calculation is frozen-background and local.",
            )
        )
with mp.workdps(60):
    for a, b in zip(entries[:4], entries[4:], strict=True):
        if a["k"] != b["k"] or abs(mp.mpf(a["min_eigenvalue"]) / mp.mpf(b["min_eigenvalue"]) - 1) > mp.mpf("1e-24"):
            raise ValueError("Kinetic eigenvalues disagree across arithmetic precision")
report = dict(
    candidate=0,
    entries=entries,
    tensor=tensor,
    scope="Local retuned background only; not a cosmological stability or transfer-function result.",
)
Path("retuned_precision.json").write_text(json.dumps(report, indent=2) + "\n")
