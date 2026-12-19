"""Frozen-time scalar rates for local BIMOND candidates with positive kinetic forms."""

import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from verify_bimond_combined_argument import initial_values
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction


def dust_rates(op, k, v, velocity):
    """Project a mode onto conserved dust currents in the ordinary-volume chart.

    Velocity here is dx/d(kt). The ordinary dust clock fixes the time.
    Both coordinate velocities gain 3*zeta_dot/k under the spatial shift.
    """
    names = list(map(str, op.system.dynamic_fields))
    assert len(names) == 7 and op.system.auxiliary_indices == (1,)
    assert str(op.system.fields[1]) == "S"
    c, e = op.blocks["C"], op.blocks["E"]
    rhs = c.T * (k * velocity) + e.T * v
    shift = -(op.auxiliary_inverse * rhs)[0]
    if abs(op.blocks["Ay"][0, 0] * shift + rhs[0]) > mp.mpf("1e-35") * max(1, abs(rhs[0])):
        raise AssertionError("Failed common shift constraint")
    volume = 3 * velocity[names.index("zeta")]
    twin = velocity[names.index("D_twin")]
    # d(delta)/d(kt) = -v in the ordinary-volume chart.
    # Twin proper density additionally subtracts the twin volume perturbation.
    metric = 2 * velocity[names.index("zetahat")] + velocity[names.index("ellhat")]
    ordinary_rate = shift - volume
    twin_count_rate = twin - volume
    twin_density_rate = twin - metric
    scale = max(abs(z) for z in list(v) + list(velocity))
    return {
        "ordinary_density_rate": abs(ordinary_rate) / scale,
        "twin_count_rate": abs(twin_count_rate) / scale,
        "twin_proper_rate": abs(twin_density_rate) / scale,
        "ordinary_shift_term": abs(shift) / scale,
        "ordinary_volume_term": abs(volume) / scale,
        "relative_current": abs(ordinary_rate - twin_count_rate) / scale,
    }


def quiet_subspace(op, k):
    """Kernel of the three instantaneous count and density rates in the scaled state."""
    n = op.kinetic.rows
    names = list(map(str, op.system.dynamic_fields))
    identity = mp.eye(2 * n)

    def derivative(name):
        return identity[n + names.index(name), :]

    shift = -op.auxiliary_inverse * (op.blocks["E"].T * identity[:n, :] + k * op.blocks["C"].T * identity[n:, :])
    ordinary = shift - 3 * derivative("zeta")
    twin_count = derivative("D_twin") - 3 * derivative("zeta")
    twin_proper = derivative("D_twin") - 2 * derivative("zetahat") - derivative("ellhat")
    rows = mp.matrix([list(row) for row in (ordinary, twin_count, twin_proper)])
    projector = identity - rows.T * (rows * rows.T) ** -1 * rows
    error = max(
        mp.norm(rows * projector) / mp.norm(rows),
        mp.norm(projector.T - projector),
        mp.norm(projector * projector - projector),
        abs(sum(projector[i, i] for i in range(2 * n)) - (2 * n - 3)),
    )
    if error > mp.mpf("1e-36"):
        raise AssertionError("Poor projector for initially vanishing matter rates")
    return rows, projector


def excitation_test(generator, rate, left, vector, rows, projector, projected):
    """Return a real witness for nonzero modal amplitude with zero initial matter rates."""
    left = left / mp.norm(left)
    error = mp.norm(left * generator - rate * left) / max(1, mp.norm(generator))
    if error > mp.mpf("1e-32"):
        raise AssertionError("Left eigenvector residual")
    for index, key in enumerate(("ordinary_density_rate", "twin_count_rate", "twin_proper_rate")):
        value = abs((rows * vector)[index]) / max(map(abs, vector))
        if abs(value - projected[key]) > mp.mpf("1e-32") * max(1, value):
            raise AssertionError("Inconsistent current functional")
    restricted = left * projector
    # Each part is a real initial state, including for a complex conjugate pair.
    witness = max((mp.matrix([f(x) for x in restricted]) for f in (mp.re, mp.im)), key=mp.norm)
    norm = mp.norm(witness)
    if norm <= mp.mpf("1e-30"):
        return {"status": "unresolved", "restricted_norm": mp.norm(restricted)}
    witness /= norm
    amplitude = abs((left * witness)[0])
    leakage = mp.norm(rows * witness) / mp.norm(rows)
    if leakage > mp.mpf("1e-28") or amplitude < norm * (1 - mp.mpf("1e-25")):
        raise AssertionError("Inconsistent real witness")
    overlap = abs((left * vector)[0]) / mp.norm(vector)
    return {
        "status": "resolved",
        "restricted_norm": mp.norm(restricted),
        "left_residual": error,
        "left_right_overlap": overlap,
        "real_amplitude": amplitude,
        "leakage": leakage,
        "initial_state": list(witness),
    }


def spectrum(op, k, *, currents=False, excitation=False):
    # State (x, xdot/k) and time k*t give eigenvalues lambda/k.
    n = op.kinetic.rows
    generator = mp.zeros(2 * n)
    generator[:n, n:] = mp.eye(n)
    generator[n:, :n] = -op.kinetic_inverse * op.stiffness / k**2
    generator[n:, n:] = -op.kinetic_inverse * op.damping / k
    if excitation:
        rows, projector = quiet_subspace(op, k)
        roots, left, vectors = mp.eig(generator, left=True, right=True)
        largest = max(z.real for z in roots)
    else:
        roots, vectors = mp.eig(generator, left=False, right=True)
    rates = []
    projections = []
    for index, rate in enumerate(roots):
        v = vectors[:n, index]
        terms = (rate**2 * (op.kinetic * v), rate * (op.damping * v) / k, (op.stiffness * v) / k**2)
        residual = mp.norm(terms[0] + terms[1] + terms[2]) / max(mp.mpf("1e-60"), sum(map(mp.norm, terms)))
        if not mp.isfinite(residual) or residual > mp.mpf("1e-28"):
            raise AssertionError(f"Poor quadratic eigenpair residual {residual}")
        rates.append([rate.real, rate.imag, residual])
        if currents:
            velocity = vectors[n:, index]
            if mp.norm(velocity - rate * v) > mp.mpf("1e-28") * mp.norm(vectors[:, index]):
                raise AssertionError("Mode velocity does not match its eigenvalue")
            projections.append(dust_rates(op, k, v, velocity))
            if excitation and largest - rate.real <= mp.mpf("1e-22") * max(1, abs(largest)):
                projections[-1]["excitation"] = excitation_test(
                    generator, rate, left[index, :], vectors[:, index], rows, projector, projections[-1]
                )
    if currents:
        return {"k": k, "modes": rates, "projections": projections, "max_real_over_k": max(r[0] for r in rates)}
    return dict(
        k=k,
        max_real_over_k=max(r[0] for r in rates),
        modes=rates,
        min_kinetic=min(mp.eigsy(op.kinetic, eigvals_only=True)),
    )


def main():
    rows = json.loads(Path("fixed_jet.json").read_text())
    parser = argparse.ArgumentParser()
    parser.add_argument("--excitation", action="store_true")
    excitation = parser.parse_args().excitation
    project = Path("prior.json").exists()
    if excitation and not project:
        raise ValueError("The excitation test requires an archived spectrum")
    prior = json.loads(Path("prior.json").read_text()) if project else []
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    print("SPECTRUM_REDUCTION_CHECKED", flush=True)
    results = []
    for row in rows:
        if row["status"] != "candidate":
            continue
        cases, _ = initial_values(
            system,
            GEOMETRIES[row["geometry"]],
            sp.Rational(row["trace"]),
            sp.Rational(row["sq"]),
            row["branch"],
            prepare=fixture_prepare(action, row["weights"]),
        )
        (values,) = (v for root, v, density in cases if root == row["root"] and density > 0)
        data = []
        for k in (10, 100, 1000, 10000):
            values[system.symbols["k"]] = mp.mpf(k)
            op = system.evaluate(values, dps=80, max_condition="1e40")
            point = spectrum(op, k, currents=project, excitation=excitation)
            if project:
                old = prior[len(results)]
                assert all(old[key] == row[key] for key in ("geometry", "branch", "trace", "sq", "root"))
                archived = old["spectrum"][len(data)]
                assert archived["k"] == k
                assert len(point["modes"]) == len(archived["modes"]) == 14
                unmatched = [mp.mpc(*m[:2]) for m in archived["modes"]]
                for real, imag, _ in point["modes"]:
                    z = mp.mpc(real, imag)
                    nearest = min(unmatched, key=lambda other: abs(z - other))
                    if abs(z - nearest) > mp.mpf("1e-26") * max(1, abs(z)):
                        raise AssertionError("Archived spectrum changed")
                    unmatched.remove(nearest)
                point["min_kinetic"] = min(mp.eigsy(op.kinetic, eigvals_only=True))
            if str(k) in row["tests"]:
                ref = mp.mpf(row["tests"][str(k)]["scalar_kinetic"][2])
                if abs(point["min_kinetic"] / ref - 1) > mp.mpf("1e-18"):
                    raise AssertionError("Failed to reconstruct archived kinetic spectrum")
            data.append(point)
        key = {name: row[name] for name in ("geometry", "branch", "trace", "sq", "root")}
        if excitation:
            key["state_fields"] = list(map(str, system.dynamic_fields))
        results.append(dict(key, spectrum=data))
        print(key, [mp.nstr(d["max_real_over_k"], 8) for d in data], flush=True)
    assert len(results) == 12
    Path("spectrum.json").write_text(json.dumps(serialized(results, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(90):
        main()
