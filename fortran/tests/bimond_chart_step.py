"""Complete the four particle rows to a local linear state for a diagnostic mode."""

import mpmath as mp

CURRENTS = ("ordinary_count", "twin_count", "ordinary_dz_dtau", "twin_dz_dtau")


def stack(rows):
    return mp.matrix([list(v) for v in rows])


def complement(current):
    """Keep eight named scalar coordinates. Pivot on the four columns solved by currents."""
    if current.rows != 4 or current.cols != 12:
        raise ValueError("Expected four current rows on the full basis")
    residual = current.copy()
    for i in range(4):
        scale = mp.norm(residual[i, :])
        if not scale:
            return None
        residual[i, :] /= scale
    keep = list(range(12))
    for _ in range(4):
        pivot = max(keep, key=lambda j: mp.norm(residual[:, j]))
        size = mp.norm(residual[:, pivot])
        if size <= mp.mpf("1e-20"):
            return None
        unit = residual[:, pivot] / size
        residual -= unit * (unit.T * residual)
        keep.remove(pivot)
    return keep


def transport(labels, frames):
    """Use coarse fundamental maps only for propagation, fine maps for local coordinates and validation."""
    if len(labels) != 12 or len(set(labels)) != 12 or len(frames) != 3:
        raise ValueError("Expected twelve basis labels and three frames")
    auxiliary = None
    steps = []
    for i, (fine, coarse, chart, forces) in enumerate(frames):
        readout = stack([chart[key] for key in CURRENTS] + [forces[key] for key in ("ordinary", "twin")])
        for mat, n in ((fine, 12), (coarse, 12), (readout, 6)):
            if mat.rows != n or mat.cols != 12 or not all(mp.isfinite(v) for v in mat):
                raise ValueError("Invalid basis matrix")
        for mat in (fine, coarse):
            values = mp.svd_r(mat, compute_uv=False)
            if min(values) <= mp.mpf("1e-24") * max(values):
                return dict(status="unresolved_fundamental", epoch=i)
        local = readout * fine**-1
        if auxiliary is None:
            auxiliary = complement(local[:4, :])
            if auxiliary is None:
                return dict(status="dependent_currents", epoch=i)
        state = stack([local[j, :] for j in range(4)] + [mp.eye(12)[j, :] for j in auxiliary])
        values = mp.svd_r(state, compute_uv=False)
        if min(values) <= mp.mpf("1e-20") * max(values):
            return dict(status="unresolved_chart", epoch=i)
        force_from_state = local[4:, :] * state**-1
        if i == 0:
            evolved = state * fine
        else:
            step = state * coarse * previous_inverse
            evolved = step * evolved
            predicted = stack([evolved[j, :] for j in range(4)] +
                              [(force_from_state * evolved)[j, :] for j in range(2)])
            errors = [mp.norm(predicted[j, :] - readout[j, :]) / max(1, mp.norm(readout[j, :])) for j in range(6)]
            steps.append(dict(epoch=i, transition=step.tolist(), force_from_state=force_from_state.tolist(),
                              scaled_row_errors=errors, condition=max(values) / min(values)))
        previous_inverse = (state * coarse)**-1
    return dict(status="compared", coordinates=list(CURRENTS) + [labels[j] for j in auxiliary],
                steps=steps, error_order=list(CURRENTS) + ["ordinary_force", "twin_force"],
                physical_transfer_functions=False, primordial_initial_modes=False)
