"""Signed finite-displacement CIC response of a two-sector linear chart."""

import numpy as np
from bimond_cic_current import audit_current, audit_curvature
from chart_particles import cic_tangent, particles, vertex_fields
from verify_bimond_two_sector import deposit


def mixed_modes(field, modes):
    """Complex cell-centred Fourier coefficients, retaining the supplied phases."""
    n = len(field)
    spectrum = np.fft.fftn(field, norm="forward")
    result = {}
    for name, mode in (("sum", modes[0] + modes[1]), ("difference", modes[0] - modes[1])):
        if not np.any(mode) or np.max(abs(mode)) >= n / 2:
            raise ValueError("Unresolved mixed mode")
        value = spectrum[tuple(mode[::-1])] * np.exp(-1j * np.pi * mode.sum() / n)
        result[name] = [float(value.real), float(value.imag)]
    return result


def particle_mix(fields, modes, project, *, vertex=None):
    """Compare the exact CIC tangent and the finite positive and negative deposits."""
    n = len(fields)
    if vertex is None:
        vertex = vertex_fields(fields)
    current_report = audit_current(vertex, fields)
    current_report["curvature"] = audit_curvature(vertex, fields)
    projected = np.empty((2, 2, 3))
    for s in range(2):
        for j, sign in enumerate((1.0, 1.0, -1.0)):
            projected[:, s, j] = sign * (project @ cic_tangent(vertex[s, :, j]).ravel())
    peak = np.max(abs(vertex[:, :, 0]))
    if peak == 0:
        return projected, dict(status="zero_displacement", current=current_report)
    # One common amplitude preserves sector ratios and the ratio of mode amplitudes.
    amplitude = 0.04 / (n * peak)
    target = fields[..., 0] * amplitude

    def density(factor):
        positions = particles(vertex, factor * amplitude)[0]
        result = np.stack([deposit(x, 1.0 / n**3, n).T for x in positions], axis=-1)
        np.testing.assert_allclose(result.mean(axis=(0, 1, 2)), 1.0, atol=1.0e-12, rtol=0.0)
        return result - 1.0

    plus, minus = density(1.0), density(-1.0)
    half, negative_half = density(0.5), density(-0.5)
    even = 0.5 * (plus + minus)
    odd = 0.5 * (plus - minus)
    # Trilinear weights are cubic in the amplitude on a fixed stencil.
    linear = (4 * (half - negative_half) - odd) / 3
    np.testing.assert_allclose(2 * (half + negative_half), even, atol=1.0e-12, rtol=0.0)
    np.testing.assert_allclose(linear, target, atol=1.0e-12, rtol=0.0)
    rows = {}
    for name, weights in (("ordinary", [1, 0]), ("twin", [0, 1]), ("ordinary_minus_twin", [1, -1])):
        signal = target @ weights
        error = (linear - target) @ weights
        quadratic = even @ weights
        cubic = (odd - linear) @ weights
        scale = float(abs(signal).max())
        bound = max(1.0e-12, 64 * np.finfo(float).eps * abs(target).max())
        rows[name] = dict(
            linear_max=scale,
            recovered_error_max=float(abs(error).max()),
            quadratic_max=float(abs(quadratic).max()),
            cubic_max=float(abs(cubic).max()),
            finite_error_over_linear=float(abs((plus - target) @ weights).max() / scale) if scale > bound else None,
            quadratic_modes=mixed_modes(quadratic, modes),
        )
    return projected, dict(
        status="measured", amplitude=float(amplitude), peak_cells=0.04, sectors=rows, current=current_report
    )
