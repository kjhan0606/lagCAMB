"""Certify constant kinetic inertia on open wavenumber intervals at two fixed jets.

Generate the physical action only under Grammar Slurm. Algebraic helpers can
be exercised on synthetic matrices without a CAMB installation.
"""

import json
from pathlib import Path

import sympy as sp
from sympy.polys.domains import EXRAW
from verify_bimond_scalar_operator import established_fixture, load_module


def enclosure(expr):
    """Rational interval arithmetic for Q(sqrt(2),log(2)). Refuse unknown atoms."""
    if expr.is_Rational:
        return expr, expr
    if expr == sp.sqrt(2):
        n = 10**60
        from math import isqrt

        a = isqrt(2 * n**2)
        return sp.Rational(a, n), sp.Rational(a + 1, n)
    if expr == sp.log(2):
        # 2 atanh(1/3), geometric upper bound on the omitted tail.
        value = sum(sp.Rational(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(70))
        return value, value + sp.Rational(9, 4 * 3**141)
    if expr.is_Add:
        lo, hi = zip(*(enclosure(x) for x in expr.args))
        return sum(lo), sum(hi)
    if expr.is_Mul:
        bounds = (1, 1)
        for arg in expr.args:
            products = [a * b for a in bounds for b in enclosure(arg)]
            bounds = min(products), max(products)
        return bounds
    if expr.is_Pow and expr.exp.is_Integer:
        lo, hi = enclosure(expr.base)
        if expr.exp < 0 and lo <= 0 <= hi:
            raise ValueError("Denominator interval includes zero")
        ends = [lo**expr.exp, hi**expr.exp]
        if expr.exp > 0 and expr.exp.is_even and lo <= 0 <= hi:
            ends.append(sp.S.Zero)
        return min(ends), max(ends)
    raise ValueError(f"Unsupported exact coefficient {expr}")


def sign(expr):
    expr = sp.expand(sp.cancel(expr))
    if expr == 0:
        return 0
    lo, hi = enclosure(expr)
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise ValueError("Unresolved coefficient sign")


def exact_coefficients(matrix):
    """Coefficients of det(xI+matrix) without simplifying logs in characteristic polynomials."""
    root, log = sp.Dummy("root"), sp.Dummy("log")
    formal = {sp.sqrt(2): root, sp.log(2): log}
    restore = {v: key for key, v in formal.items()}
    polynomial = (-matrix.xreplace(formal)).charpoly(simplify=sp.expand)
    return [sp.expand(c.xreplace(restore)) for c in polynomial.all_coeffs()]


def negative_count(matrix):
    # Symmetric matrices have only real roots. Descartes is exact for det(xI+A).
    if matrix != matrix.T:
        raise ValueError("Nonsymmetric kinetic block")
    signs = [sign(c) for c in exact_coefficients(matrix)]
    if not signs[-1]:
        raise ValueError("Singular reference matrix")
    seq = [s for s in signs if s]
    return sum(a != b for a, b in zip(seq, seq[1:]))


def certificate(matrix, k):
    if matrix != matrix.T or matrix.free_symbols - {k} or matrix.has(sp.Float):
        raise ValueError("Expected an exact symmetric matrix in k alone")
    poly = sp.Poly(exact_coefficients(matrix)[-1], k, domain=EXRAW)
    if poly.is_zero or any(power % 2 for (power,), _ in poly.terms()):
        raise ValueError("Expected a nonzero determinant polynomial in k squared")
    x = sp.Symbol("x")
    p = sp.Poly(sum(c * x ** (i // 2) for (i,), c in poly.terms()), x, domain=EXRAW)
    for start in (0, 10):
        shifted = p.shift(start**2)
        signs = [sign(c) for c in shifted.all_coeffs()]
        if len(set(signs) - {0}) == 1 and (not start or signs[-1]):
            return dict(polynomial=str(p.as_expr()), shifted_coefficient_signs=signs, lower_k=start)
    return dict(polynomial=str(p.as_expr()), lower_k=None)


def audit(kd, coupling, shifts, k):
    full = kd.row_join(coupling).col_join(coupling.T.row_join(shifts))
    blocks = [certificate(matrix, k) for matrix in (shifts, full)]
    lower = [b["lower_k"] for b in blocks]
    n = negative_count(full.subs(k, 10)) - negative_count(shifts.subs(k, 10))
    return dict(
        shifts=blocks[0],
        bordered=blocks[1],
        negatives_at_k10=n,
        certified_interval=None if None in lower else ("k>=10" if max(lower) else "k>0"),
    )


def physical_blocks(system, branch):
    sy = system.symbols
    # Keep log(2) formal during rational simplification. Log combination
    # can turn large coefficients into enormous integer powers of two.
    log_two = sp.Dummy("log_two", positive=True)

    def simplify(expr):
        formal = sp.expand_log(sp.sympify(expr)).xreplace({sp.log(2): log_two})
        result = sp.cancel(formal, extension=sp.sqrt(2))
        return sp.expand(result.xreplace({log_two: sp.log(2)}))

    fixture = established_fixture(system, branch)
    values = {v: simplify(sp.simplify(x)) for v, x in fixture.items() if v not in (sy["Mbar"], sy["dust_density"])}
    # sqrt(abs(Z)) = 4*(sqrt(2)-1), so log(1+sqrt(abs(Z))/4) = log(2)/2.
    values[sy["Mbar"]] = branch * (16 * (sp.sqrt(2) - 1) - 8 * sp.log(2))
    rho = sy["dust_density"]
    energy = system.energy.xreplace(values)
    values[rho] = simplify(-energy.subs(rho, 0) / energy.diff(rho))
    for key in (sy["Mbar"], rho):
        if abs((values[key] - fixture[key]).evalf(100)) > sp.Rational(1, 10**90):
            raise ValueError("Compact jet disagrees with established fixture")
    k = sy["k"]
    # Retain the existing on-shell, auxiliary and rank checks at the anchor.
    system.evaluate({**values, k: 10}, dps=80)
    h = system.background_hessian.xreplace(values).applyfunc(simplify)
    rhs = system.background_rhs.xreplace(values).applyfunc(simplify)
    acceleration = (h.inv() * rhs).applyfunc(simplify)
    values.update(zip((sy[name] for name in ("U_acc", "V_acc", "W_acc")), acceleration, strict=True))
    if any(simplify(e.xreplace(values)) != 0 for e in system.auxiliary_gates):
        raise ValueError("Shift auxiliary conditions fail away from the anchor")
    return [system.blocks[name].xreplace(values).applyfunc(simplify) for name in ("Kd", "C", "Ay")]


def physical(system, branch):
    k = system.symbols["k"]
    blocks = physical_blocks(system, branch)
    result = audit(*blocks, k)
    if result["negatives_at_k10"] != 2:
        raise ValueError("Archived inertia at k=10 was not reproduced")
    return result


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    generator = load_module("band_generator", root / "camb/bimond_symbolic.py")
    implementation = load_module("band_scalar", root / "camb/bimond_scalar.py")
    system = implementation.constrained_scalar_system(generator.quadratic_action("scalar", include_matter=True))
    print(json.dumps({str(branch): physical(system, branch) for branch in (1, -1)}, indent=2))
