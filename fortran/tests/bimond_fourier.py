"""Synthesize signed BIMOND scalar amplitudes on a periodic finite-volume mesh."""

import numpy as np


def synthesize(n, modes, phases, amplitudes):
    """Return [z,y,x,sector,field] for one representative of each conjugate pair.

    Each mode has a common phase and two sets of signed longitudinal
    displacement, drift and acceleration amplitudes in unit-box coordinates.
    Density is the negative divergence of displacement. The nine vector
    components are averages on upper faces. No background density is added.
    """
    m = np.asarray(modes)
    phases = np.asarray(phases)
    amplitudes = np.asarray(amplitudes)
    if (type(n) is not int or n < 4 or m.ndim != 2 or m.shape[1] != 3 or not len(m)
            or m.dtype.kind not in "iu" or np.any(np.abs(m.astype(float)) >= n / 2)
            or not np.all(m.any(axis=1))):
        raise ValueError("Expected nonzero integer modes strictly below Nyquist")
    m = m.astype(np.int64)
    if len(np.unique(np.vstack((m, -m)), axis=0)) != 2 * len(m):
        raise ValueError("Duplicate Fourier mode or conjugate")
    if (phases.shape != (len(m),) or amplitudes.shape != (len(m), 2, 3)
            or any(a.dtype.kind not in "fiu" or not np.isfinite(a).all() for a in (phases, amplitudes))):
        raise ValueError("Expected finite real phases and two-sector amplitudes")
    phases, amplitudes = phases.astype(float), amplitudes.astype(float)
    norm = np.linalg.norm(m, axis=1)
    cell = np.prod(np.sinc(m / n), axis=1)
    # Fourier origin is the lower corner. Translate to the centre of each cell.
    carrier = 0.5 * np.exp(1j * (phases + np.pi * m.sum(axis=1) / n))
    values = np.empty((len(m), 2, 10), complex)
    values[:, :, 0] = (-2 * np.pi * norm * cell * carrier)[:, None] * amplitudes[:, :, 0]
    for axis in range(3):
        # Direct integration over the two tangential dimensions of each face.
        window = np.prod(np.sinc(np.delete(m, axis, axis=1) / n), axis=1)
        face = -1j * carrier * np.exp(1j * np.pi * m[:, axis] / n) * window * m[:, axis] / norm
        values[:, :, 1+axis::3] = face[:, None, None] * amplitudes
    # Transform one channel at a time to avoid twenty full complex grids.
    output = np.empty((n, n, n, 2, 10))
    spectrum = np.zeros((n, n, n), complex)
    index = tuple(m[:, ::-1].T)
    opposite = tuple(-m[:, ::-1].T)
    for sector in range(2):
        for channel in range(10):
            spectrum[index] = values[:, sector, channel]
            spectrum[opposite] = values[:, sector, channel].conj()
            output[..., sector, channel] = np.fft.ifftn(spectrum, norm="forward").real
    if not np.isfinite(output).all():
        raise ValueError("Nonfinite periodic reconstruction")
    return output


def density_closure(fields):
    """Test div(g_o-g_t) = -A N_o + B N_t for all supplied columns and waves."""
    data = np.asarray(fields, float)
    if data.ndim != 4 or data.shape[1:] != (2, 3, 12) or not len(data) or not np.isfinite(data).all():
        raise ValueError("Expected finite two-sector mesh projections")
    # Normalize each wavelength independently to avoid hiding a weak response.
    target = data[:, 0, 2] - data[:, 1, 2]
    scale = np.linalg.norm(target, axis=1)
    absolute = np.linalg.norm(data[:, :, 2], axis=2).max(axis=1)
    if np.any(scale <= 1.e-10 * absolute):
        return dict(status="unresolved_relative_force")
    y = (target / scale[:, None]).ravel()
    design = np.stack((-data[:, 0, 0], data[:, 1, 0]), axis=2) / scale[:, None, None]
    design = design.reshape(-1, 2)
    sizes = np.linalg.norm(design, axis=0)
    if np.any(sizes == 0):
        return dict(status="unresolved_count_rank")
    unit = design / sizes
    u, singular, vt = np.linalg.svd(unit, full_matrices=False)
    if singular[-1] <= 1.e-8 * singular[0]:
        return dict(status="unresolved_count_rank")
    coeff = (vt.T @ ((u.T @ y) / singular)) / sizes
    residual = y - design @ coeff
    errors = np.linalg.norm(residual.reshape(-1, 12), axis=1)
    result = dict(coefficients=coeff.tolist(), relative_errors=errors.tolist(), singular_values=singular.tolist())
    # This is a diagnostic on binary64 projections. Keep marginal cases open.
    status = "unresolved"
    if errors.max() > 1.e-7:
        status = "outside_density_span"
        if len(data) == 1:
            direction = residual - u @ (u.T @ residual)
            direction /= np.linalg.norm(direction)
            leakage = np.max(abs(unit.T @ direction))
            response = float(target[0] @ direction)
            if leakage > 1.e-10 or abs(response) < 0.99 * scale[0] * errors[0]:
                return dict(result, status="unresolved_witness")
            result.update(witness=direction.tolist(), normalized_count_leakage=float(leakage),
                          relative_force_divergence=response)
    elif errors.max() <= 1.e-9 and np.all(coeff > 0):
        status = "consistent_positive_coefficients"
    elif errors.max() <= 1.e-9 and np.min(coeff * sizes) < -1.e-7 / singular[-1]:
        status = "wrong_coefficient_sign"
    return dict(result, status=status)
