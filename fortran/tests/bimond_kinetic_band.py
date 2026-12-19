"""Finite-wavenumber inertia test on a single frozen coupled background."""

import mpmath as mp
import sympy as sp


def check_powers(system):
    """Check the exact k dependence before using the low-rank update."""
    k = system.symbols["k"]
    kd, c, ay = (system.blocks[name] for name in ("Kd", "C", "Ay"))
    for matrix, powers in (
        (kd[:-1, :-1], {0}),
        (c[:-1, :], {1}),
        (ay, {0, 2}),
        (kd[-1:, :], {-2}),
        (kd[:, -1:], {-2}),
        (c[-1:, :], {-1}),
    ):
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
    block = (matrix**-1)[matrix.rows - 2 :, matrix.cols - 2 :] * update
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


def candidate_roots(ratio, left, right):
    """Return isolated simple determinant roots in t, withholding ambiguous boundaries."""
    if ratio["status"] == "positive":
        return []
    if ratio["status"] != "possible_zero":
        return None
    a, b = ratio["quadratic"], ratio["linear"]
    discriminant = b * b - 4 * a
    tol = mp.mpf("1e-25")
    if discriminant <= tol * (b * b + abs(4 * a)):
        return None
    # Stable quadratic formula with constant term one, including the linear limit.
    q = -(b + (1 if b >= 0 else -1) * mp.sqrt(discriminant)) / 2
    roots = [1 / q] if a == 0 else [1 / q, q / a]
    for x in roots:
        if any(abs(x - end) <= tol * max(1, abs(end)) for end in (left, right)):
            return None
        if abs(1 + x * (b + x * a)) > tol * (1 + abs(x * b) + abs(a * x * x)):
            return None
    return sorted(x for x in roots if left < x < right) or None


def split_band(k, left, right, border, stripped, shifts, constant, h, shift, reference):
    """Count negative directions on open intervals between well separated simple roots."""
    events = []
    for source, ratio in (("bordered", h), ("shifts", shift)):
        roots = candidate_roots(ratio, left, right)
        if roots is None:
            return None
        events.extend((t, source) for t in roots)
    events.sort(reverse=True)
    edges = [right, *(t for t, _ in events), left]

    def wave(t):
        return k / mp.sqrt(1 + t)

    def index(matrix, update, t):
        changed = matrix.copy()
        changed[matrix.rows - 2 :, matrix.cols - 2 :] += t * update
        eig = list(mp.eigsy((changed + changed.T) / 2, eigvals_only=True))
        if not all(map(mp.isfinite, eig)) or min(map(abs, eig)) <= mp.mpf("1e-30") * max(map(abs, eig)):
            return None
        return sum(v < 0 for v in eig)

    previous = None
    intervals = []
    for hi, lo in zip(edges, edges[1:]):
        if hi - lo <= mp.mpf("1e-25") * max(1, abs(hi), abs(lo)):
            return None
        t = (lo + hi) / 2
        counts = (index(border, stripped, t), index(shifts, constant, t))
        if None in counts:
            return None
        n = counts[0] - counts[1]
        if not 0 <= n <= border.rows - 1 or (lo < 0 < hi and n != reference):
            return None
        if previous is not None:
            source = events[len(intervals) - 1][1]
            changes = tuple(abs(a - b) for a, b in zip(counts, previous))
            if changes != ((1, 0) if source == "bordered" else (0, 1)):
                return None
        previous = counts
        intervals.append(dict(k_low=wave(hi), k_high=wave(lo), k_probe=wave(t), negative_directions=n))
    return dict(candidates=[dict(k=wave(t), source=source) for t, source in events], open_intervals=intervals)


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
    left, right = ((mp.mpf(k) / end) ** 2 - 1 for end in (high, low))
    h = determinant_ratio(border, stripped, left, right)
    shift = determinant_ratio(ay, constant, left, right)
    clear = h["status"] == shift["status"] == "positive"
    partition = None
    if not clear:
        partition = split_band(k, left, right, border, stripped, ay, constant, h, shift, inertia["reduced_negative"])
    return dict(
        partition=partition,
        k_min=low,
        k_max=high,
        k_reference=k,
        bordered=h,
        shifts=shift,
        status="constant_index" if clear else "unresolved",
        negative_directions=inertia["reduced_negative"] if clear else None,
    )
