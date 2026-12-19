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
    previous_inverse = None
    readouts = []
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
        readouts.append(readout)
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
        if previous_inverse is None:
            initial = state * fine
            evolved = initial.copy()
        else:
            step = state * coarse * previous_inverse
            evolved = step * evolved
            predicted = stack(
                [evolved[j, :] for j in range(4)] + [(force_from_state * evolved)[j, :] for j in range(2)]
            )
            errors = [mp.norm(predicted[j, :] - readout[j, :]) / max(1, mp.norm(readout[j, :])) for j in range(6)]
            steps.append(
                dict(
                    epoch=i,
                    transition=step.tolist(),
                    force_from_state=force_from_state.tolist(),
                    scaled_row_errors=errors,
                    condition=max(values) / min(values),
                )
            )
        previous_inverse = (state * coarse) ** -1
    coordinates = list(CURRENTS) + [labels[j] for j in auxiliary]
    response = (
        auxiliary_response(coordinates, initial, readouts, steps)
        if mp.mp.dps >= 50
        else dict(status="insufficient_precision")
    )
    return dict(
        status="compared",
        coordinates=coordinates,
        auxiliary_response=response,
        steps=steps,
        error_order=list(CURRENTS) + ["ordinary_force", "twin_force"],
        physical_transfer_functions=False,
        primordial_initial_modes=False,
    )


def auxiliary_response(coordinates, initial, readouts, steps):
    """Vary each initial auxiliary coordinate at fixed currents and other auxiliaries."""
    if mp.mp.dps < 50:
        raise ValueError("Auxiliary witnesses need at least 50 decimal digits")
    singular = mp.svd_r(initial, compute_uv=False)
    if min(singular) <= mp.mpf("1e-20") * max(singular):
        return dict(status="unresolved_initial_chart")
    inverse = initial**-1
    # Transport all unit chart directions in one pass, without resetting at the middle sample.
    state = mp.eye(12)
    predicted = [readouts[0] * inverse]
    for step in steps:
        state = mp.matrix(step["transition"]) * state
        force = mp.matrix(step["force_from_state"]) * state
        predicted.append(stack([state[i, :] for i in range(4)] + [force[0, :], force[1, :]]))
    rows = []
    for j, name in enumerate(coordinates[4:], 4):
        direction = inverse[:, j]
        norm = mp.norm(direction)
        unit = direction / norm
        leakage = mp.norm(initial * unit - mp.eye(12)[:, j] / norm) * norm
        if leakage > mp.mpf("1e-25"):
            return dict(status="unresolved_witness", coordinate=name, leakage=leakage)
        history = []
        for epoch, (exact, test) in enumerate(zip(readouts, predicted, strict=True)):
            target = exact * unit
            coarse = test[:, j] / norm
            scales = [max(mp.norm(exact[i, :]), mp.norm(exact[i + 1, :])) for i in (0, 2, 4)]
            responses = {}
            for i, label in enumerate(("count", "drift", "force")):
                left, right = target[2 * i], target[2 * i + 1]
                error = max(abs(coarse[k] - target[k]) for k in (2 * i, 2 * i + 1))
                size = max(abs(left), abs(right))
                scale = scales[i]
                if not scale:
                    status = "zero_operator" if not error else "unresolved"
                elif error > mp.mpf("1e-9") * scale:
                    status = "transport_mismatch"
                elif size <= mp.mpf("1e-30") * scale and error <= mp.mpf("1e-18") * scale:
                    status = "silent"
                elif size >= mp.mpf("1e-18") * scale and size > 100 * error:
                    status = "resolved"
                else:
                    status = "unresolved"
                responses[label] = dict(
                    ordinary=left,
                    twin=right,
                    relative=left - right,
                    reference_scale=scale,
                    transport_error=error,
                    status=status,
                )
            history.append(dict(epoch=epoch, responses=responses))
        force_status = [s["responses"]["force"]["status"] for s in history]
        first = next((i for i, status in enumerate(force_status) if status == "resolved"), None)
        if any(status in ("unresolved", "transport_mismatch") for status in force_status[:first]):
            first = None
        rows.append(
            dict(
                coordinate=name,
                direction=list(unit),
                initial_coordinate=1 / norm,
                leakage=leakage,
                first_resolved_force_epoch=first,
                history=history,
            )
        )
    return dict(
        status="evaluated",
        witnesses=rows,
        scope="Unit vectors in initial scalar basis. Only one named auxiliary varies per witness.",
    )
