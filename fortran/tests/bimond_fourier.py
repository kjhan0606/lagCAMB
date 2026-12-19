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
    if (
        type(n) is not int
        or n < 4
        or m.ndim != 2
        or m.shape[1] != 3
        or not len(m)
        or m.dtype.kind not in "iu"
        or np.any(np.abs(m.astype(float)) >= n / 2)
        or not np.all(m.any(axis=1))
    ):
        raise ValueError("Expected nonzero integer modes strictly below Nyquist")
    m = m.astype(np.int64)
    if len(np.unique(np.vstack((m, -m)), axis=0)) != 2 * len(m):
        raise ValueError("Duplicate Fourier mode or conjugate")
    if (
        phases.shape != (len(m),)
        or amplitudes.shape != (len(m), 2, 3)
        or any(a.dtype.kind not in "fiu" or not np.isfinite(a).all() for a in (phases, amplitudes))
    ):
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
        values[:, :, 1 + axis :: 3] = face[:, None, None] * amplitudes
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
    if np.any(scale <= 1.0e-10 * absolute):
        return dict(status="unresolved_relative_force")
    y = (target / scale[:, None]).ravel()
    design = np.stack((-data[:, 0, 0], data[:, 1, 0]), axis=2) / scale[:, None, None]
    design = design.reshape(-1, 2)
    sizes = np.linalg.norm(design, axis=0)
    if np.any(sizes == 0):
        return dict(status="unresolved_count_rank")
    unit = design / sizes
    u, singular, vt = np.linalg.svd(unit, full_matrices=False)
    if singular[-1] <= 1.0e-8 * singular[0]:
        return dict(status="unresolved_count_rank")
    coeff = (vt.T @ ((u.T @ y) / singular)) / sizes
    residual = y - design @ coeff
    errors = np.linalg.norm(residual.reshape(-1, 12), axis=1)
    result = dict(coefficients=coeff.tolist(), relative_errors=errors.tolist(), singular_values=singular.tolist())
    # This is a diagnostic on binary64 projections. Keep marginal cases open.
    status = "unresolved"
    if errors.max() > 1.0e-7:
        status = "outside_density_span"
        if len(data) == 1:
            direction = residual - u @ (u.T @ residual)
            direction /= np.linalg.norm(direction)
            leakage = np.max(abs(unit.T @ direction))
            response = float(target[0] @ direction)
            if leakage > 1.0e-10 or abs(response) < 0.99 * scale[0] * errors[0]:
                return dict(result, status="unresolved_witness")
            result.update(
                witness=direction.tolist(), normalized_count_leakage=float(leakage), relative_force_divergence=response
            )
    elif errors.max() <= 1.0e-9 and np.all(coeff > 0):
        status = "consistent_positive_coefficients"
    elif errors.max() <= 1.0e-9 and np.min(coeff * sizes) < -1.0e-7 / singular[-1]:
        status = "wrong_coefficient_sign"
    return dict(result, status=status)


def checked_closure(fields, samples):
    """Compare native relative projections against decimal producer rows before cancellation."""
    import mpmath as mp

    result = density_closure(fields)
    native = result["status"]
    data = np.asarray(fields, float)
    if len(samples) != len(data):
        raise ValueError("Mismatched producer and mesh wavelengths")
    with mp.workdps(65):
        blocks = []
        for k, sample in samples:
            a = mp.mpf(sample["scale_factor"])
            if not mp.isfinite(a) or not mp.isfinite(k) or min(k, a) <= 0:
                raise ValueError("Invalid source epoch or wavelength")
            rows = []
            for name in ("ordinary", "twin"):
                count = mp.matrix(sample["ordinary_volume_chart"][name + "_count"])
                force = mp.matrix(sample["mesh_acceleration"][name])
                if any(x.rows != 12 or x.cols != 1 or not all(map(mp.isfinite, x)) for x in (count, force)):
                    raise ValueError("Invalid source basis")
                rows.append((count, force))
            (ordinary, fo), (twin, ft) = rows
            target = k * a**4 * (fo - ft)
            scale = mp.norm(target)
            absolute = k * a**4 * max(mp.norm(fo), mp.norm(ft))
            if scale <= mp.mpf("1e-30") * absolute:
                return dict(result, mesh_status=native, status="unresolved_source_force")
            blocks.append((-ordinary / scale, twin / scale, target / scale, scale))
        # Orthogonalize the two count columns directly in decimal arithmetic.
        x, z, y = (mp.matrix([v for block in blocks for v in block[i]]) for i in range(3))
        nx, nz = mp.norm(x), mp.norm(z)
        if min(nx, nz) == 0:
            return dict(result, mesh_status=native, status="unresolved_source_rank")
        u = x / nx
        overlap = mp.fdot(u, z)
        perpendicular = z - overlap * u
        length = mp.norm(perpendicular)
        if length <= mp.mpf("1e-14") * nz:
            return dict(result, mesh_status=native, status="unresolved_source_rank")
        v = perpendicular / length
        beta = mp.fdot(v, y) / length
        alpha = (mp.fdot(u, y) - beta * overlap) / nx
        residual = y - alpha * x - beta * z
        errors = [mp.norm(residual[12 * i : 12 * (i + 1), :]) for i in range(len(blocks))]
        source = dict(
            coefficients=[mp.nstr(c, 40) for c in (alpha, beta)], relative_errors=[mp.nstr(e, 40) for e in errors]
        )
        result.update(mesh_status=native, producer=source)
        valid = False
        if native == "outside_density_span":
            valid = max(errors) > mp.mpf("1e-7")
            if len(blocks) == 1:
                direction = mp.matrix(result["witness"])
                leakage = max(abs(mp.fdot(direction, x)) / nx, abs(mp.fdot(direction, z)) / nz)
                response = mp.fdot(direction, y) * blocks[0][3]
                shift = abs(response - result["relative_force_divergence"]) / blocks[0][3]
                source.update(
                    normalized_count_leakage=mp.nstr(leakage, 40), relative_force_divergence=mp.nstr(response, 40)
                )
                valid &= leakage <= mp.mpf("1e-10") and shift <= mp.mpf("1e-8") and response > 0
        elif native in ("consistent_positive_coefficients", "wrong_coefficient_sign"):
            expected = 1 if native == "consistent_positive_coefficients" else -1
            valid = max(errors) <= mp.mpf("1e-9") and expected * min(alpha * nx, beta * nz) > mp.mpf("1e-9")
        else:
            return result
        if not valid:
            result["status"] = "unresolved_source_disagreement"
        return result


def equal_mass_closure(fields, samples, *, channel="difference"):
    """Test the Newtonian channel of either two-sector prescription in the ordinary chart."""
    if channel not in ("difference", "sum"):
        raise ValueError("Unknown Newtonian sector combination")
    sign = 1 if channel == "sum" else -1
    import mpmath as mp

    data = np.asarray(fields, float)
    if data.shape != (len(samples), 2, 3, 12) or not len(data) or not np.isfinite(data).all():
        raise ValueError("Invalid equal-mass endpoints")
    with mp.workdps(65):
        rows = []
        for mesh, (k, sample) in zip(data, samples, strict=True):
            a = mp.mpf(sample["scale_factor"])
            if not mp.isfinite(k) or not mp.isfinite(a) or min(k, a) <= 0:
                raise ValueError("Invalid scale or wave")
            sectors = ("ordinary", "twin")
            count = [mp.matrix(sample["ordinary_volume_chart"][s + "_count"]) for s in sectors]
            force = [mp.matrix(sample["mesh_acceleration"][s]) for s in sectors]
            if any(r.rows != 12 or r.cols != 1 or not all(map(mp.isfinite, r)) for r in count + force):
                raise ValueError("Invalid producer columns")
            x = -a * (count[0] + sign * count[1])
            y = k * a**4 * (force[0] + sign * force[1])
            nx, ny = mp.norm(x), mp.norm(y)
            if nx <= mp.mpf("1e-10") * a * max(map(mp.norm, count)) or ny <= mp.mpf("1e-10") * k * a**4 * max(
                map(mp.norm, force)
            ):
                return dict(status="unresolved_cancellation", k=k, scale_factor=str(a))
            mx = -a * (mp.matrix(mesh[0, 0].tolist()) + sign * mp.matrix(mesh[1, 0].tolist()))
            my = mp.matrix(mesh[0, 2].tolist()) + sign * mp.matrix(mesh[1, 2].tolist())
            error = max(mp.norm(mx - x) / nx, mp.norm(my - y) / ny)
            if error > mp.mpf("1e-10"):
                return dict(status="unresolved_projection", k=k, scale_factor=str(a), error=mp.nstr(error, 16))
            best = mp.fdot(x, y) / nx**2
            residual = mp.norm(y - best * x) / ny
            row = dict(
                k=k,
                scale_factor=str(a),
                best=mp.nstr(best, 24),
                residual=mp.nstr(residual, 16),
                mesh_error=mp.nstr(error, 16),
            )
            if channel == "sum" and residual > mp.mpf("1e-7"):
                # Project onto an initial direction with zero endpoint total count.
                v = (y - best * x) / (ny * residual)
                leakage = max(abs(mp.fdot(u, v)) for u in (x, mx)) / nx
                response = mp.fdot(my, v) / ny
                if leakage > mp.mpf("2e-10") or response < mp.mpf("0.99") * residual:
                    return dict(status="unresolved_witness", k=k, scale_factor=str(a))
                row["zero_sum_count_witness"] = dict(
                    coefficients=[mp.nstr(z, 32) for z in v],
                    normalized_leakage=mp.nstr(leakage, 16),
                    mesh_force_fraction=mp.nstr(response, 16),
                )
            rows.append((best, residual, ny / nx, row))

        def interval(tolerance):
            lo, hi = mp.mpf(0), mp.inf
            for best, residual, ratio, _ in rows:
                if residual > tolerance:
                    return None
                half = ratio * mp.sqrt(tolerance**2 - residual**2)
                lo, hi = max(lo, best - half), min(hi, best + half)
            if hi < lo or hi <= 0:
                return None
            return [mp.nstr(lo, 24), mp.nstr(hi, 24)]

        tight, loose = interval(mp.mpf("1e-9")), interval(mp.mpf("1e-7"))
        status = "consistent" if tight else "incompatible" if not loose else "unresolved"
        return dict(status=status, tight=tight, loose=loose, endpoints=[r[-1] for r in rows])
