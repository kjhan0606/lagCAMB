"""Passive twin dust on prescribed BIMOND scalar histories. No stress feedback or IC export.

Time is tau. A cosine lapse perturbation phihat and sine shift T give
p = b^2 (dz/dtau + T)/X for the sine coefficient of covariant momentum.
The geodesic equation gives p' = k X phihat. Current conservation gives
(delta + 2 zetahat + ellhat)' = k (T - X p / b^2).
Use the scientific scheduler for physical histories.
"""

import mpmath as mp


def _quadratic(left, middle, right):
    """Coefficients on a unit interval with the middle node at one half."""
    return left, 4 * middle - 3 * left - right, 2 * (left + right - 2 * middle)


def advance(times, k, drive, mobility, shift, momentum, number):
    """Exactly integrate quadratic interpolants of k X phihat, X/b^2 and T."""
    start, mid, end = times
    width = end - start
    if not (start < mid < end and mp.almosteq(mid - start, width / 2) and k > 0):
        raise ValueError("Expected midpoint sampling and positive k")
    if not all(mp.isfinite(x) and x > 0 for x in mobility):
        raise ValueError("Invalid background mobility")
    force = _quadratic(*drive)
    drift = _quadratic(*mobility)
    p = [momentum] + [width * term / (j + 1) for j, term in enumerate(force)]
    mean_shift = (shift[0] + 4 * shift[1] + shift[2]) / 6
    transport = sum((factor * row / (i + j + 1) for i, factor in enumerate(drift) for j, row in enumerate(p)), 0)
    return sum(p), number + width * k * (mean_shift - transport)


def response(samples, k, variable_order):
    """Return ten driven columns and unit initial density and momentum columns at the last sample."""
    fields = ["zeta", "phihat", "zetahat", "ellhat", "chi"]
    if variable_order != fields + [name + "_dot" for name in fields]:
        raise ValueError("Unexpected scalar basis")
    if len(samples) < 3 or len(samples) % 2 == 0 or not mp.isfinite(k) or k <= 0:
        raise ValueError("Expected complete three-node panels and positive k")

    def node(sample):
        time = mp.mpf(sample["tau"])
        state = list(map(mp.mpf, sample["background_log_state"]))
        matrix = mp.matrix(sample["fundamental_matrix"])
        shifts = mp.matrix(sample["shift"])
        if (len(state), matrix.rows, matrix.cols, shifts.rows, shifts.cols) != (6, 10, 10, 2, 10):
            raise ValueError("Unexpected background or basis shape")
        if not all(mp.isfinite(x) for x in [time, *state, *matrix, *shifts]):
            raise ValueError("Nonfinite checkpoint")
        lapse = mp.exp(state[2])
        mobility = mp.exp(state[2] - 2 * state[1])

        def extend(row):
            return mp.matrix([list(row) + [0, 0]])

        volume = extend(2 * matrix[2, :] + matrix[3, :])
        return time, k * lapse * extend(matrix[1, :]), mobility, extend(shifts[1, :]), volume

    nodes = [node(s) for s in samples]
    momentum = mp.zeros(1, 12)
    momentum[0, 11] = 1
    number = nodes[0][4].copy()
    number[0, 10] = 1
    for i in range(0, len(nodes) - 2, 2):
        times, drive, mobility, shift, _ = zip(*nodes[i : i + 3], strict=True)
        momentum, number = advance(times, k, drive, mobility, shift, momentum, number)
    _, _, mobility_end, shift_end, volume_end = nodes[-1]
    return {
        "density_contrast": list(number - volume_end),
        "covariant_momentum": list(momentum),
        "coordinate_velocity": list(mobility_end * momentum - shift_end),
        "columns": [*variable_order, "initial_twin_delta", "initial_twin_p"],
        "panels": (len(nodes) - 1) // 2,
        "interpolation_error_bound": None,
        "backreaction": False,
        "physical_transfer_functions": False,
    }


def matched_current(samples, k, variable_order):
    """Match coordinate number and velocity initially on the ordinary dust slicing.

    Return ordinary minus passive-twin responses to the ten metric columns.
    Equal coordinate counts are a diagnostic convention, not a primordial mode.
    """
    test = response(samples, k, variable_order)

    def endpoint(sample):
        density = mp.mpf(sample["dust_density"])
        row = mp.matrix(sample["dust_density_basis_response"])
        if not mp.isfinite(density) or density <= 0 or row.rows != 1 or row.cols != 10:
            raise ValueError("Invalid ordinary dust basis")
        if not all(mp.isfinite(x) for x in row):
            raise ValueError("Nonfinite ordinary density")
        matrix = mp.matrix(sample["fundamental_matrix"])
        shifts = mp.matrix(sample["shift"])
        state = list(map(mp.mpf, sample["background_log_state"]))
        mobility = mp.exp(state[2] - 2 * state[1])
        return row / density + 3 * matrix[0, :], 2 * matrix[2, :] + matrix[3, :], shifts, mobility

    start, stop = samples[0], samples[-1]
    ordinary, volume, shifts, mobility = endpoint(start)
    initial_delta = ordinary - volume
    initial_p = (shifts[1, :] - shifts[0, :]) / mobility

    # Each new column adds the two homogeneous test-current solutions.
    def matched(key):
        coefficients = test[key]
        return mp.matrix([coefficients[:10]]) + coefficients[10] * initial_delta + coefficients[11] * initial_p

    final_count, final_volume, final_shifts, _ = endpoint(stop)
    difference = final_count - final_volume - matched("density_contrast")
    drift = -final_shifts[0, :] - matched("coordinate_velocity")
    rate = mp.matrix(start["shift_dot"])
    if rate.rows != 2 or rate.cols != 10 or not all(mp.isfinite(x) for x in rate):
        raise ValueError("Invalid shift derivative")
    state = list(map(mp.mpf, start["background_log_state"]))
    force = k * mp.exp(state[2]) * mp.matrix(start["fundamental_matrix"])[1, :]
    acceleration = rate[1, :] - rate[0, :] - mobility * (force + (state[5] - 2 * state[4]) * initial_p)
    return {
        "columns": variable_order,
        "initial_twin_density_contrast": list(initial_delta),
        "initial_twin_covariant_momentum": list(initial_p),
        "initial_relative_velocity_rate": list(acceleration),
        "initial_relative_number_second_derivative": list(-k * acceleration),
        "final_relative_coordinate_number": list(difference),
        "final_relative_coordinate_velocity": list(drift),
        "final_relative_number_rate": list(-k * drift),
        "backreaction": False,
        "physical_transfer_functions": False,
        "primordial_initial_modes": False,
    }
