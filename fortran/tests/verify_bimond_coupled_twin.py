"""Two positive-EH BIMOND scalar histories with equal comoving dust masses. Grammar only."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_chart_step import transport as chart_transport
from bimond_kinetic_band import kinetic_band
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import established_fixture

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
import bimond_history as history
from bimond_scalar import constrained_scalar_system
from bimond_symbolic import quadratic_action


def equal_mass_seed(system, sign):
    values = established_fixture(system, sign)
    sy = system.symbols
    # The fixture solves the energy equation for ordinary density as a function of twin mass.
    rho, mass = sy["dust_density"], sy["twin_mass"]
    roots = sp.solve(values[sy["a"]] ** 3 * values[rho] - mass, mass)
    if len(roots) != 1 or not roots[0].evalf(60) > 0:
        raise ValueError("No unique positive equal-count mass solution")
    values[mass] = roots[0]
    values[rho] = values[rho].subs(mass, roots[0])
    return {str(k): v for k, v in values.items() if not str(k).startswith("M")}


def check_geodesic(operator, basis):
    sy = operator.system.symbols
    bg = operator.background
    b, lapse, v, w, k = (bg[sy[name]] for name in ("b", "X", "V", "W", "k"))
    shift, rate = history.shift_and_rate(operator, basis)
    acc = operator.acceleration(basis[:6, :], basis[6:, :])
    p = b**2 / lapse * (shift[1, :] - basis[11, :] / k)
    pdot = (2 * v - w) * p + b**2 / lapse * (rate[1, :] - acc[5, :] / k)
    drive = k * lapse * basis[1, :]
    return mp.norm(pdot - drive) / max(1, mp.norm(pdot), mp.norm(drive))


def mesh_terms(op, basis, chart, momentum):
    """Return z'' + 2 U z' in the common volume chart, before conversion to mesh units."""
    a, b, lapse, u, v, w, k = (op.background[op.system.symbols[s]] for s in ("a", "b", "X", "U", "V", "W", "k"))
    if not all(mp.isfinite(q) and q > 0 for q in (a, b, lapse, k)):
        raise ValueError("Invalid mesh geometry")
    shift, rate = history.shift_and_rate(op, basis)
    acc = op.acceleration(basis[:6, :], basis[6:, :])
    jac = 3 * basis[6, :] / k
    jac_rate = 3 * acc[0, :] / k
    correction = [jac_rate - rate[i, :] + 2 * u * (jac - shift[i, :]) for i in (0, 1)]
    factor = lapse / b**2
    drive = factor * k * lapse * basis[1, :]
    clock = (2 * u + w - 2 * v) * factor * momentum
    ordinary = jac_rate - rate[0, :] + 2 * u * chart["ordinary_dz_dtau"]
    twin = jac_rate - acc[5, :] / k + 2 * u * chart["twin_dz_dtau"]
    residual = max(mp.norm(ordinary - correction[0]), mp.norm(twin - correction[1] - drive - clock))
    require(
        residual / max(1, mp.norm(ordinary), mp.norm(twin), mp.norm(drive), mp.norm(clock)),
        "1e-38",
        "Supercomoving acceleration",
    )
    return dict(
        ordinary=ordinary,
        twin=twin,
        twin_lapse=drive,
        twin_clock=clock,
        ordinary_shift=correction[0],
        twin_shift=correction[1],
    )


def closure_probe(chart, response):
    """Can the two count rows and two velocity rows determine this linear response?"""
    keys = ("ordinary_count", "twin_count", "ordinary_dz_dtau", "twin_dz_dtau")
    rows = mp.zeros(4, 12)
    for i, name in enumerate(keys):
        row = chart[name]
        if (row.rows, row.cols) != (1, 12) or not all(mp.isfinite(x) for x in row):
            raise ValueError("Invalid current row")
        if mp.norm(row):
            rows[i, :] = row / mp.norm(row)
    if (response.rows, response.cols) != (1, 12) or not all(mp.isfinite(x) for x in response):
        raise ValueError("Invalid force row")
    _, singular, right = mp.svd_r(rows)
    if any(mp.mpf("1e-45") < s < mp.mpf("1e-25") for s in singular):
        return dict(status="unresolved_rank", singular=list(singular))
    rank = sum(s >= mp.mpf("1e-25") for s in singular)
    hidden = response.copy()
    if rank:
        space = right[:rank, :]
        hidden -= response * space.T * space
    fraction = mp.norm(hidden) / mp.norm(response) if mp.norm(response) else mp.mpf(0)
    result = dict(rank=rank, singular=list(singular), relative_residual=fraction)
    if fraction <= mp.mpf("1e-35"):
        return dict(result, status="consistent_with_span")
    if fraction < mp.mpf("1e-15"):
        return dict(result, status="unresolved_response")
    witness = hidden.T / mp.norm(hidden)
    error = mp.norm(rows * witness)
    require(error, "1e-30", "Hidden-mode current leakage")
    return dict(
        result,
        status="independent_response",
        witness=list(witness),
        normalized_current_leakage=error,
        acceleration=(response * witness)[0],
    )


def negative_index(matrix, tolerance):
    """Use a relative guard. A singular or unresolved block has no certified index."""
    if mp.norm(matrix - matrix.T) > tolerance * mp.norm(matrix):
        raise ValueError("Asymmetric kinetic block")
    eigenvalues = list(mp.eigsy((matrix + matrix.T) / 2, eigvals_only=True))
    scale = max(map(abs, eigenvalues))
    if not all(map(mp.isfinite, eigenvalues)) or min(map(abs, eigenvalues)) <= tolerance * scale:
        return None
    return sum(x < 0 for x in eigenvalues)


def twin_inertia(kd, coupling, shifts, kinetic, k, weight, tolerance="1e-35"):
    """Remove only the explicit twin velocity square while keeping the background jet fixed."""
    tol = mp.mpf(tolerance)
    if not all(mp.isfinite(v) and v > 0 for v in (k, weight, tol)) or tol >= 1:
        raise ValueError("Require positive finite wavenumber, weight and relative tolerance below one")
    n = kd.rows - 1
    if n < 1 or kd.cols != n + 1 or (coupling.rows, coupling.cols) != (n + 1, 2):
        raise ValueError("Expected a final number field and two shifts")
    if (shifts.rows, shifts.cols) != (2, 2) or (kinetic.rows, kinetic.cols) != (n + 1, n + 1):
        raise ValueError("Unexpected shift or reduced dimensions")
    row = mp.zeros(1, n + 1)
    row[0, n] = weight / k**2
    for actual, expected in ((kd[n, :], row), (kd[:, n].T, row), (coupling[n, :], mp.matrix([[0, -weight / k]]))):
        if mp.norm(actual - expected) > tol * mp.norm(expected):
            raise ValueError("Twin number row violates the velocity square")
    base = shifts.copy()
    base[1, 1] -= weight
    bordered = mp.zeros(n + 2)
    bordered[:n, :n] = kd[:n, :n]
    bordered[:n, n:] = coupling[:n, :]
    bordered[n:, :n] = coupling[:n, :].T
    bordered[n:, n:] = base
    border_index, shift_index, measured = (negative_index(a, tol) for a in (bordered, shifts, kinetic))
    if None in (border_index, shift_index, measured):
        raise ValueError("Unresolved coupled inertia")
    predicted = border_index - shift_index
    if measured != predicted:
        raise ValueError("Inconsistent reduced negative index")
    # A singular stripped shift block prevents a five-field comparison only.
    stripped = negative_index(base, tol)
    extra = None if stripped is None else stripped - shift_index
    if extra not in (None, 0, 1):
        raise ValueError("Inconsistent positive rank-one update")
    return dict(
        bordered_without_square=border_index,
        coupled_shifts=shift_index,
        reduced_negative=measured,
        shifts_without_square=stripped,
        fixed_jet_reference_negative=None if stripped is None else border_index - stripped,
        additional_negative=extra,
    )


def operator_inertia(op):
    values = op.background
    mass, b, lapse, k = (values[op.system.symbols[name]] for name in ("twin_mass", "b", "X", "k"))
    return twin_inertia(op.blocks["Kd"], op.blocks["C"], op.blocks["Ay"], op.kinetic, k, mass * b**2 / (2 * lapse))


def canonical_drift(track, p0):
    """Reconstruct twin displacement without reading the twin velocity at interior nodes."""
    with mp.workdps(track.dps):
        nodes, weights, coeff, *_ = history.gauss_coefficients(track.stage_count)
        kick = mp.zeros(1, p0.cols)
        driven, shift, bias = kick.copy(), kick.copy(), kick.copy()
        ordinary = twin = mp.mpf(0)

        def snapshot():
            return dict(
                ordinary_factor=ordinary,
                twin_factor=twin,
                free=list(twin * p0),
                driven=list(driven),
                chart_shift=list(shift),
                common_clock_bias=list(bias),
                displacement=list(twin * p0 + driven - shift),
            )

        out = [snapshot()]
        for step in track.steps:
            h = step.width
            rates = mp.zeros(len(nodes), p0.cols)
            geometry = []
            for j, node in enumerate(nodes):
                t = step.start + h * node
                op = track.background.operator(t)
                basis, _ = step.evaluate(t)
                a, b, x, k = (op.background[op.system.symbols[name]] for name in ("a", "b", "X", "k"))
                if not all(mp.isfinite(v) and v > 0 for v in (a, b, x, k)):
                    raise ValueError("Invalid drift geometry")
                shifts, _ = history.shift_and_rate(op, basis)
                geometry.append((1 / a**2, x / b**2, shifts[1, :] - 3 * basis[6, :] / k))
                rates[j, :] = k * x * basis[1, :]
            partial = h * (coeff * rates)
            for j, (weight, (ao, at, offset)) in enumerate(zip(weights, geometry, strict=True)):
                dt = weight * h
                delta = kick + partial[j, :]
                ordinary += dt * ao
                twin += dt * at
                driven += dt * at * delta
                shift += dt * offset
                bias += dt * (ao - at) * (p0 + delta)
            kick += h * (mp.matrix([weights]) * rates)
            out.append(snapshot())
        return out


def case(system, sign, wave_number=10):
    seed = equal_mass_seed(system, sign)
    bg = history.BackgroundHistory(system, seed, k=wave_number, end_time="0.001")
    if bg.branch != sign:
        raise ValueError("Wrong interaction branch")
    coarse, fine = (history.ScalarHistory(bg, steps=count, stages=6) for count in (2, 4))
    transport = history.coupled_transport(fine, include_volume=True)
    samples = []
    matched = []
    frames = []
    for index in (0, 2, 4):
        t = fine.endpoint_times[index]
        op = bg.operator(t)
        matrix, _ = fine.evaluate(t)
        reference, _ = coarse.evaluate(t)
        change = mp.norm(matrix - reference) / max(1, mp.norm(matrix))
        require(change, "1e-12", "Basis refinement")
        residual = check_geodesic(op, matrix)
        require(residual, "1e-40", "Twin geodesic")
        second, error = history.shift_second_derivative(fine, t)
        require(error["step_difference_relative"], "1e-40", "Shift acceleration")
        raw, ordinary = history.reconstruction_residuals(fine, t, second)
        require(max(raw.values()), "1e-40", "Reconstruction")
        eig = list(mp.eigsy(op.kinetic, eigvals_only=True))
        inertia = operator_inertia(op)
        if inertia["reduced_negative"] != sum(x < 0 for x in eig):
            raise ValueError("Inertia and kinetic spectrum disagree")
        twin = matrix[5, :] - 2 * matrix[2, :] - matrix[3, :]
        ordinary /= op.background[system.symbols["dust_density"]]
        vo, vt, momentum = history.coupled_currents(op, matrix)
        count = ordinary + 3 * matrix[0, :]
        k = op.background[system.symbols["k"]]
        chart = history.ordinary_volume_rows(matrix, ordinary, vo, vt, k)
        terms = mesh_terms(op, matrix, chart, momentum)
        frames.append((matrix, reference, chart, terms))
        probes = {
            s: closure_probe(chart, row)
            for s, row in (
                ("ordinary", terms["ordinary"]),
                ("twin", terms["twin"]),
                ("relative", terms["ordinary"] - terms["twin"]),
            )
        }
        number_gap = chart["ordinary_count"] - chart["twin_count"]
        require(mp.norm(number_gap - (count - matrix[5, :])), "1e-40", "Common count difference")
        require(
            mp.norm(ordinary - twin - number_gap - chart["proper_minus_count_difference"]),
            "1e-40",
            "Relative volume correction",
        )
        if index == 0:
            paths = canonical_drift(fine, momentum)
            initial = [count, matrix[5, :], momentum, chart["ordinary_count"], chart["twin_count"]]
            transform, free = history.matched_current_basis(count - matrix[5, :], vo - vt)
        # Apply the initial map unchanged. Re-matching later would erase a relative response.
        difference = (count - matrix[5, :]) * transform
        drift = (vo - vt) * transform
        _, shift_rate = history.shift_and_rate(op, matrix)
        acceleration = op.acceleration(matrix[:6, :], matrix[6:, :])
        drift_rate = (-shift_rate[0, :] + acceleration[5, :] / k) * transform
        inflow = (transport[index][0, :] - transport[index][1, :]) * transform
        residual_count = difference - inflow
        require(mp.norm(residual_count) / max(1, mp.norm(inflow)), "1e-10", "Matched relative count")
        matched.append(
            dict(
                tau=t,
                relative_count=list(difference),
                relative_dz_dtau=list(drift),
                relative_count_rate=list(-k * drift),
                relative_velocity_rate=list(drift_rate),
                relative_count_acceleration=list(-k * drift_rate),
                relative_density_contrast=list((ordinary - twin) * transform),
                proper_minus_count_difference=list(chart["proper_minus_count_difference"] * transform),
                integrated_relative_inflow=list(inflow),
                continuity_residual=list(residual_count),
            )
        )
        balance = {}
        for i, (name, value) in enumerate(
            zip(
                ("ordinary_count", "twin_count", "twin_momentum", "volume_ordinary_count", "volume_twin_count"),
                (count, matrix[5, :], momentum, chart["ordinary_count"], chart["twin_count"]),
                strict=True,
            )
        ):
            change_row = value - initial[i]
            flux = transport[index][i, :]
            error_row = change_row - flux
            balance[name] = dict(integral=list(flux), residual=list(error_row))
            scale = max(mp.norm(change_row), mp.norm(flux), mp.mpf("1e-30"))
            if index:
                require(mp.norm(error_row) / scale, "1e-10", name + " balance")
        path = paths[index]
        predicted = -k * mp.matrix([path["displacement"]])
        discrepancy = predicted - transport[index][4, :]
        require(mp.norm(discrepancy) / max(1, mp.norm(predicted)), "1e-10", "Canonical drift")
        path["count_residual"] = list(discrepancy)
        samples.append(
            dict(
                tau=t,
                scale_factor=op.background[op.system.symbols["a"]],
                canonical_drift=path,
                ordinary_dz_dtau=list(vo),
                twin_dz_dtau=list(vt),
                twin_momentum=list(momentum),
                ordinary_count=list(count),
                twin_count=list(matrix[5, :]),
                transport=balance,
                ordinary_volume_chart={name: list(row) for name, row in chart.items()},
                mesh_acceleration={key: list(row) for key, row in terms.items()},
                current_closure=probes,
                inertia=inertia,
                kinetic_band=kinetic_band(op, inertia),
                kinetic=eig,
                negative_directions=sum(x < 0 for x in eig),
                geodesic_residual=residual,
                refinement=change,
                reconstruction=raw,
                ordinary_delta=list(ordinary),
                twin_delta=list(twin),
                relative_count=list(count - matrix[5, :]),
            )
        )
    names = list(map(str, system.dynamic_fields))
    labels = names + [name + "_dot" for name in names]
    match = dict(
        free_columns=[labels[i] for i in free],
        solved_columns=[labels[i] for i in range(12) if i not in free],
        initial_map=[list(transform[i, :]) for i in range(12)],
        samples=matched,
    )
    return dict(
        branch=sign,
        matched_currents=match,
        chart_transport=chart_transport(labels, frames),
        initial={key: str(value) for key, value in seed.items()},
        samples=samples,
        maximum_constraint=bg.maximum_constraint,
        maximum_tadpole=bg.maximum_tadpole,
        maximum_dense_defect=fine.maximum_dense_defect_relative,
    )


if __name__ == "__main__":
    with mp.workdps(100):
        action = quadratic_action("scalar", include_matter=True)
        system = constrained_scalar_system(action, twin_dust=True)
        fields = list(map(str, system.dynamic_fields))
        if fields != ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]:
            raise ValueError("Unexpected dynamical ordering")
        if sys.argv[1:] not in ([], ["--two-scales"]):
            raise ValueError("Expected no option or --two-scales")
        for wave in (10, 5) if sys.argv[1:] else (10,):
            report = dict(
                fields=fields,
                basis=fields + [name + "_dot" for name in fields],
                k=wave,
                physical_transfer_functions=False,
                primordial_initial_modes=False,
                cases=[case(system, sign, wave) for sign in (1, -1)],
            )
            with Path("coupled.json" if wave == 10 else "coupled_k5.json").open("x") as output:
                json.dump(serialized(report, 45), output, indent=2, allow_nan=False)
                output.write("\n")
