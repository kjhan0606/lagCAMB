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


def reader_modes(k, delta_b, delta_w, vel_b, vel_w):
    """Check signed relative continuity at the exact wavevectors of the 32-cell reader."""
    k = np.asarray(k, float)
    if k.ndim != 1 or len(k) < 2 or not np.isfinite(k).all() or k[0] <= 0 or np.any(np.diff(k) <= 0):
        raise ValueError("Invalid transfer wavenumbers")
    vectors = np.array([[1, 0, 0], [0, 0, 8], [2, -3, 6]])
    target = 2 * np.pi * np.linalg.norm(vectors, axis=1) * 0.67 / 25
    if k[0] > target.min() or k[-1] < target.max():
        raise ValueError("Reader modes outside transfer range")

    def sample(field):
        field = np.asarray(field, float)
        if field.shape != (len(k), len(REDSHIFTS)) or not np.isfinite(field).all():
            raise ValueError("Invalid dimensionless transfer table")
        return np.array([np.interp(np.log(target), np.log(k), column) for column in field.T]).T

    db, dw, vb, vw = map(sample, (delta_b, delta_w, vel_b, vel_w))
    db_abs, dw_abs, vb_abs, vw_abs = (sample(np.abs(a)) for a in (delta_b, delta_w, vel_b, vel_w))
    # Gas minus wave, matching lagRamses. Both common metric terms cancel.
    weights = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12 * STEP)
    eps = np.finfo(np.float32).eps
    rows = []
    for i, vector in enumerate(vectors):
        q = 2 * np.pi * vector / 32
        response = float(q @ np.sin(q) / (q @ q))
        for j, z in enumerate(CENTRES):
            times = slice(5 * j, 5 * j + 5)
            centre = 5 * j + 2
            delta = db[i, times] - dw[i, times]
            growth = float(weights @ delta)
            fine = float((delta[3] - delta[1]) / (2 * STEP))
            velocity = float(vb[i, centre] - vw[i, centre])
            # Conservative scale for one float32 storage rounding per signed species.
            # Absolute values must be interpolated before cancellation in k.
            noise = float(
                eps * (abs(weights) @ (db_abs[i, times] + dw_abs[i, times]) + vb_abs[i, centre] + vw_abs[i, centre])
            )
            change = abs(growth - fine)
            if abs(velocity) <= noise or abs(growth) <= noise:
                status = "unresolved_precision"
            elif change > 0.05 * abs(velocity):
                status = "unresolved_time_step"
            elif abs(growth - velocity) > 0.05 * abs(velocity) + noise:
                status = "mismatch"
            else:
                status = "consistent"
            rows.append(
                dict(
                    vector=vector.tolist(),
                    z=z,
                    k_Mpc_inv=float(target[i]),
                    status=status,
                    gas_velocity=float(vb[i, centre]),
                    wave_velocity=float(vw[i, centre]),
                    gas_minus_wave_growth=growth,
                    gas_minus_wave_velocity=velocity,
                    storage_scale=noise,
                    time_step_change=change,
                    response=response,
                    centred_growth=response * growth,
                    centred_velocity=response * velocity,
                )
            )
    return rows
