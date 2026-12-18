"""Frozen-time scalar rates for local BIMOND candidates with positive kinetic forms."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp

from verify_bimond_combined_argument import initial_values
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction


def spectrum(op, k):
    # State (x, xdot/k) and time k*t give eigenvalues lambda/k.
    n = op.kinetic.rows
    generator = mp.zeros(2*n)
    generator[:n, n:] = mp.eye(n)
    generator[n:, :n] = -op.kinetic_inverse * op.stiffness / k**2
    generator[n:, n:] = -op.kinetic_inverse * op.damping / k
    roots, vectors = mp.eig(generator, left=False, right=True)
    rates = []
    for index, rate in enumerate(roots):
        v = vectors[:n, index]
        terms = (rate**2 * (op.kinetic*v), rate*(op.damping*v)/k, (op.stiffness*v)/k**2)
        residual = mp.norm(terms[0]+terms[1]+terms[2])/max(mp.mpf("1e-60"), sum(map(mp.norm, terms)))
        if not mp.isfinite(residual) or residual > mp.mpf("1e-28"):
            raise AssertionError(f"Poor quadratic eigenpair residual {residual}")
        rates.append([rate.real, rate.imag, residual])
    return dict(k=k, max_real_over_k=max(r[0] for r in rates), modes=rates,
                min_kinetic=min(mp.eigsy(op.kinetic, eigvals_only=True)))


def main():
    rows = json.loads(Path("fixed_jet.json").read_text())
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
            system, GEOMETRIES[row["geometry"]], sp.Rational(row["trace"]), sp.Rational(row["sq"]),
            row["branch"], prepare=fixture_prepare(action, row["weights"])
        )
        values, = [v for root, v, density in cases if root == row["root"] and density > 0]
        data = []
        for k in (10, 100, 1000, 10000):
            values[system.symbols["k"]] = mp.mpf(k)
            op = system.evaluate(values, dps=80, max_condition="1e40")
            point = spectrum(op, k)
            if str(k) in row["tests"]:
                ref = mp.mpf(row["tests"][str(k)]["scalar_kinetic"][2])
                if abs(point["min_kinetic"]/ref - 1) > mp.mpf("1e-18"):
                    raise AssertionError("Failed to reconstruct archived kinetic spectrum")
            data.append(point)
        key = {name: row[name] for name in ("geometry", "branch", "trace", "sq", "root")}
        results.append(dict(key, spectrum=data))
        print(key, [mp.nstr(d["max_real_over_k"], 8) for d in data], flush=True)
    assert len(results) == 12
    Path("spectrum.json").write_text(json.dumps(serialized(results, 45), indent=2)+"\n")


if __name__ == "__main__":
    with mp.workdps(90):
        main()
