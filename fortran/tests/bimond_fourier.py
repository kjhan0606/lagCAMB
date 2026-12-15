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
