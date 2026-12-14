"""Finite-wavenumber inertia test on a single frozen coupled background."""

import mpmath as mp
import sympy as sp


def check_powers(system):
    """Check the exact k dependence before using the low-rank update."""
    k = system.symbols["k"]
    kd, c, ay = (system.blocks[name] for name in ("Kd", "C", "Ay"))
    for matrix, powers in ((kd[:-1, :-1], {0}), (c[:-1, :], {1}), (ay, {0, 2}),
                           (kd[-1:, :], {-2}), (kd[:, -1:], {-2}), (c[-1:, :], {-1})):
        for entry in matrix:
            for term in sp.Add.make_args(sp.expand(entry)):
                if term == 0:
                    continue
                power = term.as_powers_dict().get(k, 0)
                if power not in powers or (term / k**power).has(k):
                    raise ValueError("Unexpected kinetic wavenumber dependence")


def determinant_ratio(matrix, update, left, right):
    """det(M+t E U E^T)/det(M), with E selecting the last two entries."""
    if not left <= 0 <= right or update.rows != 2 or update.cols != 2:
        raise ValueError("Need a two-shift update around the reference")
    singular = mp.svd(matrix, compute_uv=False)
    if min(singular) <= mp.mpf("1e-30") * max(singular):
        return dict(status="ill_conditioned")
    block = (matrix**-1)[matrix.rows-2:, matrix.cols-2:] * update
    linear = block[0, 0] + block[1, 1]
    quadratic = block[0, 0] * block[1, 1] - block[0, 1] * block[1, 0]
    candidates = [left, right, mp.mpf(0)]
    if quadratic > 0:
        vertex = -linear / (2 * quadratic)
        if left < vertex < right:
            candidates.append(vertex)
    value, point = min((1 + t * (linear + t * quadratic), t) for t in candidates)
    scale = 1 + max(abs(left), abs(right)) * mp.norm(block)
    status = "positive" if value > mp.mpf("1e-25") * scale**2 else "possible_zero"
    return dict(status=status, linear=linear, quadratic=quadratic, minimum=value, at_t=point)


def kinetic_band(op, inertia, low=1, high=1000):
    """Track bordered and auxiliary inertia between positive dimensionless k endpoints."""
    sy = op.system.symbols
    k, mass, b, lapse = (op.background[sy[key]] for key in ("k", "twin_mass", "b", "X"))
    if not 0 < low <= k <= high:
        raise ValueError("Reference outside positive k interval")
    check_powers(op.system)
    weight = mass * b**2 / (2 * lapse)
    kd, c, ay = (op.blocks[name] for name in ("Kd", "C", "Ay"))
    constant = op.system._evaluate("block_Ay", op.system.blocks["Ay"], {**op.background, sy["k"]: mp.mpf(0)})
    # Remove the positive twin square only in the bordered matrix.
    n = kd.rows - 1
    border = mp.zeros(n + 2)
    border[:n, :n] = kd[:n, :n]
    border[:n, n:] = c[:n, :]
    border[n:, :n] = c[:n, :].T
    border[n:, n:] = ay
    border[n + 1, n + 1] -= weight
    stripped = constant.copy()
    stripped[1, 1] -= weight
    left, right = [(mp.mpf(k) / end)**2 - 1 for end in (high, low)]
    h = determinant_ratio(border, stripped, left, right)
    shift = determinant_ratio(ay, constant, left, right)
    clear = h["status"] == shift["status"] == "positive"
    return dict(k_min=low, k_max=high, k_reference=k, bordered=h, shifts=shift,
                status="constant_index" if clear else "unresolved",
                negative_directions=inertia["reduced_negative"] if clear else None)
