"""Number flux for the periodic, equal-weight BIMOND vertex load."""

import numpy as np
from chart_cells import divergence
from chart_particles import particles
from verify_bimond_two_sector import deposit


def current(displacement, drift):
    """Upper-face flux in units of the mean count times the coordinate drift."""
    d, u = (np.asarray(x, float) for x in (displacement, drift))
    n = round(len(d) ** (1 / 3))
    if n < 4 or d.shape != (n**3, 3) or u.shape != d.shape or not np.isfinite([d, u]).all():
        raise ValueError("Invalid vertex load")
    if np.max(abs(d)) * n >= 0.5:
        raise ValueError("Vertex left the original CIC stencil")
    d = d.reshape(n, n, n, 3) * n
    u = u.reshape(n, n, n, 3)
    flux = np.zeros_like(u)
    for axis in range(3):
        # A vertex transports count across the face normal to axis. Only
        # the two transverse CIC factors survive the normal derivative.
        a, b = (j for j in range(3) if j != axis)
        for i, j in np.ndindex(2, 2):
            shift = [0, 0, 0]
            shift[axis], shift[a], shift[b] = -1, -i, -j
            weight = (0.5 + (1 - 2 * i) * d[..., a]) * (0.5 + (1 - 2 * j) * d[..., b])
            flux[..., axis] += np.roll(u[..., axis] * weight, shift[::-1], axis=(0, 1, 2))
    return flux


def audit_current(vertex, fields):
    """Differentiate a finite CIC load along the drift at fixed chart epoch."""
    n = len(fields)
    d, u = vertex[:, :, 0], vertex[:, :, 1]
    peak = np.max(abs(d))
    speed = np.max(abs(u))
    if not speed:
        np.testing.assert_array_equal(fields[..., 4:7], 0.0)
        return dict(status="zero_drift")
    # Independent common normalizations keep the derivative well conditioned
    # even for a pure velocity basis column. Preserve relative sector sizes.
    d = d * (0.04 / (n * peak)) if peak else d
    step = 0.04 / (n * speed)
    u = u * step
    scaled = np.zeros_like(vertex)
    scaled[:, :, 0], scaled[:, :, 1] = d, u
    position, drift, _ = particles(scaled, 1.0)
    reports = {}
    rates = []
    for s in range(2):
        ref = fields[..., s, 4:7] * step
        np.testing.assert_allclose(current(np.zeros_like(d[s]), u[s]), ref, atol=1e-13, rtol=0.0)
        flux = current(d[s], u[s])
        np.testing.assert_allclose(flux.mean(axis=(0, 1, 2)), u[s].mean(axis=0), atol=1e-13, rtol=0.0)
        rate = -divergence(flux)
        tangent = -divergence(ref)

        def counts(t):
            return deposit((position[s] + t * drift[s]) % 1.0, 1.0 / n**3, n).T

        # Exact on a fixed trilinear stencil, including the cubic term.
        direct = (8 * (counts(0.5) - counts(-0.5)) - (counts(1.0) - counts(-1.0))) / 6
        np.testing.assert_allclose(rate, direct, atol=1e-12, rtol=0.0)
        rates.append(np.stack((rate, tangent, direct)))

    def summary(values):
        actual, linear, direct = values
        return dict(
            rate_max=float(abs(actual).max()),
            finite_minus_linear_max=float(abs(actual - linear).max()),
            continuity_error_max=float(abs(actual - direct).max()),
        )

    for key, values in zip(("ordinary", "twin", "ordinary_minus_twin"), [*rates, rates[0] - rates[1]], strict=True):
        reports[key] = summary(values)
    return dict(
        status="measured", drift_step=float(step), displacement_peak_cells=0.04 if peak else 0.0, sectors=reports
    )


def audit_curvature(vertex, fields):
    """Differentiate the count twice along local quadratic particle trajectories."""
    n = len(fields)
    d, u, f = np.moveaxis(vertex, 2, 0)
    # A common amplitude and time unit preserve the sector ratios and the
    # competition between streaming and acceleration at the selected amplitude.
    peak = float(np.max(abs(d)))
    amplitude = 0.03 / (n * peak) if peak else 1.0
    speed = float(np.max(abs(u))) * amplitude
    acceleration = float(np.max(abs(f))) * amplitude
    limit = max(n * speed / 0.03, np.sqrt(n * acceleration / 0.03))
    if not limit:
        np.testing.assert_array_equal(fields[..., 4:10], 0.0)
        return dict(status="static")
    step = 1.0 / limit
    scaled = np.stack((d * amplitude, u * amplitude * step, f * amplitude * step * step), axis=2)
    if not np.isfinite(scaled).all() or np.max(abs(scaled)) * n > 0.030001:
        raise ArithmeticError("Invalid curvature stencil")
    position, drift, force = particles(scaled, 1.0)
    rows = []
    for s in range(2):
        offset, velocity, acc = np.moveaxis(scaled[s], 1, 0)
        linear = fields[..., s, 7:10] * amplitude * step * step
        np.testing.assert_allclose(current(np.zeros_like(offset), acc), linear, atol=1e-13, rtol=0.0)
        kick = -divergence(current(offset, acc))
        # Transverse CIC factors are quadratic along a straight drift.
        stream = -0.5 * divergence(current(offset + velocity, velocity) - current(offset - velocity, velocity))

        def count(t):
            point = position[s] + t * drift[s] + 0.5 * t**2 * force[s]
            return deposit(point % 1.0, 1.0 / n**3, n).T

        # Trilinear CIC on a quadratic path has degree at most six.
        # Even at |t|=3 the offset is below 0.255 cell from the vertex.
        direct = -490 * count(0)
        for t, weight in enumerate((270, -27, 2), start=1):
            direct += weight * (count(t) + count(-t))
        direct /= 180
        np.testing.assert_allclose(kick + stream, direct, atol=2e-12, rtol=0.0)
        rows.append(np.stack((kick, stream, direct)))

    sectors = {}
    for name, values in zip(("ordinary", "twin", "ordinary_minus_twin"), [*rows, rows[0] - rows[1]], strict=True):
        kick, stream, direct = values
        sectors[name] = dict(
            acceleration_max=float(abs(kick).max()),
            streaming_max=float(abs(stream).max()),
            curvature_max=float(abs(direct).max()),
            error_max=float(abs(kick + stream - direct).max()),
        )
    return dict(status="measured", amplitude=amplitude, time_step=float(step), sectors=sectors)


def interval_transport(left, right, clocks):
    """Compare two propagated vertex loads at one amplitude in ordinary dust time."""
    v = np.asarray([left, right], float)
    if v.ndim != 5 or v.shape[1] != 2 or v.shape[3:] != (3, 3) or not np.isfinite(v).all():
        raise ValueError("Expected two finite vertex histories")
    time = np.asarray(clocks, float)
    if time.shape != (2, 2) or not np.isfinite(time).all() or not np.all(time[:, 1] > 0):
        raise ValueError("Invalid endpoint clocks")
    dt = time[1, 0] - time[0, 0]
    if dt <= 0:
        raise ValueError("Expected increasing dust time")
    n = round(v.shape[2] ** (1 / 3))
    peak = float(np.max(abs(v[:, :, :, 0])))
    amplitude = 0.04 / (n * peak) if peak else 1.0
    loads = [particles(epoch, amplitude) for epoch in v]
    rows = []
    for s in range(2):
        d0, d1 = amplitude * v[:, s, :, 0]
        delta = d1 - d0
        # The exact face current on a straight chord is quadratic in its path parameter.
        flux = sum(current(d0 + t * delta, delta) for t in (0.5 - np.sqrt(3) / 6, 0.5 + np.sqrt(3) / 6)) / 2
        counts = [deposit(load[0][s], 1.0 / n**3, n).T for load in loads]
        change = counts[1] - counts[0]
        residual = change + divergence(flux)
        np.testing.assert_allclose(residual, 0.0, atol=2e-12, rtol=0.0)
        # RAMSES drift and force are per code time. Integrate both in tau.
        u0, u1 = (load[1][s] for load in loads)
        weights = 0.5 * dt / time[:, 1] ** 2
        integrated = sum(w * current(d, u) for w, d, u in zip(weights, (d0, d1), (u0, u1), strict=True))
        drift = weights[0] * u0 + weights[1] * u1
        kick = sum(w * load[2][s] for w, load in zip(weights, loads, strict=True))
        rows.append((change, residual, change + divergence(integrated), delta, delta - drift, u1 - u0, u1 - u0 - kick))

    def summary(values):
        names = (
            "count_change",
            "chord_error",
            "count_trapezoid_error",
            "displacement_change",
            "displacement_trapezoid_error",
            "drift_change",
            "drift_trapezoid_error",
        )
        return {name + "_max": float(abs(x).max()) for name, x in zip(names, values, strict=True)}

    difference = [x - y for x, y in zip(*rows, strict=True)]
    return dict(
        amplitude=amplitude,
        clocks=time.tolist(),
        ordinary=summary(rows[0]),
        twin=summary(rows[1]),
        ordinary_minus_twin=summary(difference),
    )
