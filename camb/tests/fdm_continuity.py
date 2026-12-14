"""Continuity of relative perturbations for the oscillating effective fluid."""

import numpy as np

CENTRES = (99, 49, 19)
STEP = 0.04
REDSHIFTS = np.concatenate([(1 + z) * np.exp(-STEP * np.arange(-2, 3)) - 1 for z in CENTRES])


def relative_closure(density, velocity, other):
    """Inputs are (k, 15) signed transfers with a common k-dependent normalization."""
    d, v = np.asarray(density, dtype=float), np.asarray(velocity, dtype=float)
    if d.ndim != 2 or d.shape != v.shape or d.shape[1] != len(REDSHIFTS) or not d.size:
        raise ValueError("expected matched mode and time axes")
    if not np.isfinite(d).all() or not np.isfinite(v).all():
        raise ValueError("nonfinite transfer")
    report = []
    for j, z in enumerate(CENTRES):
        # Same synchronous metric source cancels, as does the Newtonian velocity shift.
        # d(delta_fdm - delta_i)/dln(a) = V_fdm - V_i, V = -k*v_Newt/H_conf.
        start = 5 * j
        block = d[:, start : start + 5]
        fine = (block[:, 3] - block[:, 1]) / (2 * STEP)
        coarse = (block[:, 4] - block[:, 0]) / (4 * STEP)
        derivative = (4 * fine - coarse) / 3
        target = v[:, start + 2]
        scale = np.linalg.norm(target)
        if not np.isfinite(scale) or scale == 0:
            raise ValueError(f"no measurable relative velocity for {other} at z={z}")
        error = np.linalg.norm(derivative - target) / scale
        drift = np.linalg.norm(fine - coarse) / (3 * scale)
        report.append(dict(z=z, reference=other, relative_error=float(error), step_change=float(drift)))
        if not (error < 0.05 and drift < 0.05):
            raise ValueError(f"relative continuity failed {report[-1]}")
    return report
