"""Measure native lagRamses rational BIMOND response to scaled plane sources.

This unit-cube static diagnostic addresses the zero-relative-field response.
It does not identify that background with the unequal-FLRW lagCAMB fixture.
"""

import ctypes as ct
import json
import sys
from pathlib import Path

import numpy as np

array = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags=("F_CONTIGUOUS", "ALIGNED"))
integer, real = ct.POINTER(ct.c_int), ct.POINTER(ct.c_double)
kernel = ct.CDLL(str(Path(sys.argv[1]).resolve())).bimond_rational_grid_
kernel.argtypes = [integer, array, array, real, array, array, integer, real, integer]
kernel.restype = None


def solve(ordinary, twin, a0=1.0):
    n = ordinary.shape[0]
    out, diff = np.empty_like(ordinary, order="F"), np.empty_like(ordinary, order="F")
    count, status, residual = ct.c_int(), ct.c_int(), ct.c_double()
    kernel(
        ct.byref(ct.c_int(n)),
        ordinary,
        twin,
        ct.byref(ct.c_double(a0)),
        out,
        diff,
        ct.byref(count),
        ct.byref(residual),
        ct.byref(status),
    )
    if status.value != 0 or residual.value > 1.0e-9:
        raise ValueError(f"Native rational solve failed: {status.value}, {residual.value}")
    if not np.isfinite(out).all() or not np.isfinite(diff).all():
        raise ValueError("Native rational solve returned nonfinite fields")
    return out, diff, dict(iterations=count.value, relative_residual=residual.value)


def relative(left, right):
    return float(np.linalg.norm(left - right) / max(np.finfo(float).tiny, np.linalg.norm(right)))


def row(n, epsilon):
    phase = 2 * np.pi * (np.arange(n) + 0.5) / n
    profile = 1 + epsilon * np.cos(phase)
    ordinary = np.asfortranarray(np.broadcast_to(profile[:, None, None], (n, n, n)))
    twin = np.asfortranarray(np.ones((n, n, n)))
    out, diff, diagnostics = solve(ordinary, twin)
    potential = diff[:, 0, 0]
    link_gradient = n * (np.roll(potential, -1) - potential)
    flux = link_gradient * np.abs(link_gradient) / (np.abs(link_gradient) + 4)
    exact_flux = (4 * np.pi * epsilon / (2 * n * np.sin(np.pi / n))) * np.sin(2 * np.pi * (np.arange(n) + 1) / n)
    exact_flux[n // 2 - 1] = exact_flux[n - 1] = 0.0
    flux_error = relative(flux, exact_flux)
    if flux_error > 2e-7:
        raise ValueError(f"Native face flux disagrees with integrated discrete source: {flux_error}")
    expected_magnitude = (np.abs(exact_flux) + np.sqrt(exact_flux**2 + 16 * np.abs(exact_flux))) / 2
    analytic_gradient = np.sign(exact_flux) * expected_magnitude
    gradient_error = relative(link_gradient, analytic_gradient)
    if gradient_error > 1e-4:
        raise ValueError(f"Native link force disagrees with discrete nonlinear solution: {gradient_error}")
    spread = max(
        relative(diff, np.broadcast_to(potential[:, None, None], diff.shape)),
        relative(out, np.broadcast_to(out[:, 0, 0, None, None], out.shape)),
    )
    if spread > 1e-8:
        raise ValueError("Plane symmetry was not preserved")

    # RAMSES fourth-order cell force, written as a stencil on forward links.
    def center_force(links):
        return -(7 * (links + np.roll(links, 1)) - np.roll(links, -1) - np.roll(links, 2)) / 12

    center = center_force(link_gradient)
    analytic_center = center_force(analytic_gradient)
    center_error = relative(center, analytic_center)
    if center_error > 1e-4:
        raise ValueError("Native fourth-order cell force disagrees with the discrete plane solution")
    spectrum = np.fft.rfft(center)
    fundamental = 2 * abs(spectrum[1]) / n
    third = 2 * abs(spectrum[3]) / n
    expected_sum = -(4 * np.pi * epsilon) / (4 * n**2 * np.sin(np.pi / n) ** 2) * np.cos(phase)
    actual_sum = (2 * out - diff)[:, 0, 0]
    sum_error = relative(actual_sum, expected_sum)
    if sum_error > 1e-9:
        raise ValueError("Newtonian sum field failed the discrete Poisson control")
    return dict(
        mesh=n,
        epsilon=epsilon,
        **diagnostics,
        flux_error=flux_error,
        link_force_error=gradient_error,
        max_flux_absolute_error=float(np.max(np.abs(flux - exact_flux))),
        max_link_absolute_error=float(np.max(np.abs(link_gradient - analytic_gradient))),
        fourth_order_cell_force_error=center_error,
        symmetry_error=spread,
        sum_poisson_error=sum_error,
        center_force_fundamental=float(fundamental),
        third_harmonic=float(third),
        third_over_fundamental=float(third / fundamental),
        even_harmonics_over_fundamental=float(np.max(np.abs(spectrum[2::2])) / abs(spectrum[1])),
    )


records = []
for mesh in (32, 64):
    for epsilon in (1e-5, 1e-4, 1e-3, 1e-2):
        result = row(mesh, epsilon)
        records.append(result)
        print("CROSSCODE_PLANE", mesh, epsilon, result["iterations"], flush=True)
    group = [record for record in records if record["mesh"] == mesh]
    slopes = [
        np.log(b["center_force_fundamental"] / a["center_force_fundamental"]) / np.log(b["epsilon"] / a["epsilon"])
        for a, b in zip(group, group[1:], strict=False)
    ]
    if not all(0.48 < slope < 0.55 for slope in slopes):
        raise ValueError(f"Unexpected deep-field amplitude slopes at n={mesh}: {slopes}")
    for result, slope in zip(group[1:], slopes, strict=True):
        result["slope_from_previous_amplitude"] = float(slope)

# Test changing which sector carries the same perturbation. The difference
# potential should reverse while the total potential stays unchanged.
n, eps = 32, 1e-3
profile = 1 + eps * np.cos(2 * np.pi * (np.arange(n) + 0.5) / n)
perturbed = np.asfortranarray(np.broadcast_to(profile[:, None, None], (n, n, n)))
uniform = np.asfortranarray(np.ones((n, n, n)))
ao, ad, _ = solve(perturbed, uniform)
bo, bd, _ = solve(uniform, perturbed)
swap_difference = relative(ad, -bd)
swap_sum = relative(2 * ao - ad, 2 * bo - bd)
if max(swap_difference, swap_sum) > 1e-8:
    raise ValueError("Swapping the two density sectors did not exchange the forces")
report = dict(
    records=records,
    sector_swap=dict(difference_error=swap_difference, sum_error=swap_sum),
    scope="Native lagRamses positive-EH rational unit-cube kernel with static periodic "
    "plane density sources, G=a0=1. The deep-field fractional power concerns "
    "the zero-spatial-gradient background. It does not establish matching to "
    "the finite-Z unequal-FLRW lagCAMB background or cosmological transfer functions.",
)
Path("crosscode_plane.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
