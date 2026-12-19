"""Project two separately evolved scalar histories from one native periodic mesh."""

import ctypes
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "bimond"))
from bimond_cic_current import interval_transport
from bimond_fixed_radiation import rational_controls
from bimond_fourier import checked_closure, equal_mass_closure, synthesize
from bimond_particle_mix import particle_mix
from chart_cells import divergence
from chart_field_replay import endpoint
from chart_particles import vertex_fields
from chart_replay import BASIS, branch
from lattice_chart import kernel

MODES = np.array([[1, 1, 0], [-2, 0, 2]], dtype=np.int32)
BOX = 2 * np.pi * np.sqrt(2) / 5
N = 16
PHASES = np.array([0.37, -1.13])


def propagate(case, wave, mode, library):
    cycles = np.linalg.norm(mode)
    update = kernel(library, mode, N, BOX)
    amplitudes = []

    def advance(a0, a1, k, transition, readout, state):
        local = state.copy()
        local[:4] /= cycles
        y, force = update(a0, a1, k, transition, readout, local)
        amplitudes.append(np.stack((y[:2], y[2:4], force), axis=2))
        y[:4] *= cycles
        return y, force * cycles

    result = branch(case, wave, advance)
    return result["status"], amplitudes


def auxiliary_check(case, epoch, k, fields, particle):
    """Project propagated responses onto the producer's fixed-current unit witnesses."""
    chart = case["chart_transport"]
    response = chart.get("auxiliary_response", {})
    if response.get("status") != "evaluated":
        return dict(status="unresolved")
    witnesses = response["witnesses"]
    if [w["coordinate"] for w in witnesses] != chart["coordinates"][4:]:
        raise ValueError("Auxiliary witness order mismatch")
    a = float(case["samples"][epoch]["scale_factor"])
    rows = []
    for witness in witnesses:
        direction = np.asarray(witness["direction"], float)
        if direction.shape != (12,) or not np.isclose(np.linalg.norm(direction), 1.0, atol=1.0e-13, rtol=0.0):
            raise ValueError("Invalid auxiliary direction")
        record = witness["history"][epoch]
        if record["epoch"] != epoch:
            raise ValueError("Unmatched witness epoch")
        tests = {}
        for j, (name, factor) in enumerate((("count", 1.0), ("drift", -k * a**2), ("force", k * a**4))):
            target = record["responses"][name]
            expected = np.array([target["ordinary"], target["twin"], target["relative"]], float) * factor
            scale = float(target["reference_scale"]) * abs(factor)
            bound = 128 * np.finfo(float).eps * max(scale, abs(fields[:, j]).max(), abs(particle[:, j]).max())
            trials = {}
            for source, array in (("mesh", fields), ("cic", particle)):
                actual = array[:, j] @ direction
                residual = np.r_[actual, actual[0] - actual[1]] - expected
                if not np.isfinite(residual).all() or not np.isfinite(bound):
                    raise ValueError("Nonfinite auxiliary witness response")
                status = []
                for error, value in zip(residual, expected, strict=True):
                    if abs(error) > max(bound, 1.0e-9 * scale):
                        status.append("mismatch")
                    elif abs(value) <= bound:
                        status.append("unresolved")
                    else:
                        status.append("matched" if abs(error) <= 1.0e-9 * abs(value) else "unresolved")
                trials[source] = dict(signed_errors=residual.tolist(), status=status)
            tests[name] = dict(expected=expected.tolist(), precision_floor=bound, **trials)
        rows.append(dict(coordinate=witness["coordinate"], tests=tests))
    return dict(status="evaluated", order=["ordinary", "twin", "ordinary_minus_twin"], witnesses=rows)


def replay(reports, library):
    for report, k in zip(reports, (5, 10), strict=True):
        if (
            report["k"] != k
            or report["basis"] != BASIS
            or report["physical_transfer_functions"] is not False
            or report["primordial_initial_modes"] is not False
            or [c["branch"] for c in report["cases"]] != [1, -1]
        ):
            raise ValueError("Expected the two diagnostic histories in increasing k order")
    native = ctypes.CDLL(str(Path(library).resolve())).bimond_chart_fields_at
    integer = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    native.argtypes = [ctypes.c_int] * 3 + [integer] * 2 + [real] * 3
    native.restype = ctypes.c_int
    xyz = np.indices((N, N, N), dtype=np.int32)[::-1].reshape(3, -1).T.copy()
    fields = np.empty((len(xyz), 2, 10))
    angles = 2 * np.pi * (MODES @ (xyz.T + 0.5)) / N + PHASES[:, None]
    basis = np.prod(np.sinc(MODES / N), axis=1)[:, None] * np.cos(angles)
    project = basis / np.sum(basis**2, axis=1)[:, None]
    np.testing.assert_allclose(project @ basis.T, np.eye(2), atol=1.0e-13)
    rows, statuses, closure = [], set(), []
    equal_mass, rational_sum = [], []
    finite = []
    for pair in zip(*(report["cases"] for report in reports), strict=True):
        if pair[0]["initial"] != pair[1]["initial"]:
            raise ValueError("Inconsistent background seeds")
        for left, right in zip(pair[0]["samples"], pair[1]["samples"], strict=True):
            for key in ("tau", "scale_factor"):
                if left[key] != right[key]:
                    raise ValueError("Inconsistent endpoint clocks")
        paths = [propagate(c, r["k"], m, library) for c, r, m in zip(pair, reports, MODES, strict=True)]
        if any(status != "compared" for status, _ in paths):
            statuses.add("unresolved")
            equal_mass.append(dict(branch=pair[0]["branch"], status="unverified_endpoint"))
            rational_sum.append(dict(branch=pair[0]["branch"], status="unverified_endpoint"))
            rows.append(dict(branch=pair[0]["branch"], unavailable=[status for status, _ in paths]))
            continue
        history, sources = [], []
        initial_vertices = []
        clocks = [[float(sample[k]) for k in ("tau", "scale_factor")] for sample in pair[0]["samples"][1:]]
        for epoch in (1, 2):
            maximum = np.zeros((2, 10))
            measured = np.empty((2, 2, 3, 12))
            particle = np.empty_like(measured)
            columns = []
            for j in range(12):
                amp = np.ascontiguousarray(np.stack([path[epoch - 1][:, j, :] for _, path in paths]))
                if native(N, len(xyz), 2, xyz, MODES, PHASES, amp, fields):
                    raise ValueError("Two-mode field reconstruction failed")
                cube = fields.reshape(N, N, N, 2, 10)
                vertices = vertex_fields(cube)
                particle[..., j], diagnostic = particle_mix(cube, MODES, project, vertex=vertices)
                if epoch == 1:
                    initial_vertices.append(vertices)
                else:
                    diagnostic["interval"] = interval_transport(initial_vertices[j], vertices, clocks)
                columns.append(diagnostic)
                ref = synthesize(N, MODES, PHASES, amp).reshape(fields.shape)
                scale = np.maximum(1.0, np.max(abs(ref), axis=0))
                maximum = np.maximum(maximum, np.max(abs(fields - ref), axis=0) / scale)
                for sector in range(2):
                    grid = fields[:, sector].reshape(N, N, N, 10)
                    data = (grid[..., 0], -divergence(grid[..., 4:7]), divergence(grid[..., 7:10]))
                    measured[:, sector, :, j] = project @ np.stack([v.ravel() for v in data], axis=1)
            if not np.isfinite(maximum).all() or maximum.max() > 1.0e-11:
                raise ValueError("Native fields disagree with the complex Fourier synthesis")
            finite.append(dict(branch=pair[0]["branch"], epoch=epoch, columns=columns))
            verified = True
            for i, case in enumerate(pair):
                k = reports[i]["k"]
                check = endpoint(case["samples"][epoch], k, measured[i])
                cic = endpoint(case["samples"][epoch], k, particle[i])
                for response in (check, cic):
                    states = {row["status"] for channel in response.values() for row in channel.values()}
                    statuses.update(states)
                    verified &= states == {"matched"}
                auxiliary = auxiliary_check(case, epoch, k, measured[i], particle[i])
                if auxiliary["status"] == "evaluated" and any(
                    "mismatch" in channel[source]["status"]
                    for witness in auxiliary["witnesses"]
                    for channel in witness["tests"].values()
                    for source in ("mesh", "cic")
                ):
                    statuses.add("mismatch")
                    verified = False
                rows.append(
                    dict(
                        branch=case["branch"],
                        epoch=epoch,
                        k=k,
                        endpoint=check,
                        vertex_cic_tangent=cic,
                        auxiliary_check=auxiliary,
                        combined_field_errors=maximum.tolist(),
                    )
                )
            test = dict(branch=pair[0]["branch"], epoch=epoch, status="unverified_endpoint")
            if verified:
                samples = [(r["k"], c["samples"][epoch]) for r, c in zip(reports, pair, strict=True)]
                history.append(measured)
                sources.extend(samples)
                test["equal_mass"] = equal_mass_closure(measured, samples)
                test["rational_sum"] = equal_mass_closure(measured, samples, channel="sum")
                test["rational_controls"] = {
                    str(k): rational_controls(case["samples"][0], sample, k, measured[i], particle[i])
                    for i, (case, (k, sample)) in enumerate(zip(pair, samples, strict=True))
                }
                test.update(
                    status="evaluated",
                    shared=checked_closure(measured, samples),
                    by_k={
                        str(k): checked_closure(measured[i : i + 1], samples[i : i + 1])
                        for i, (k, _) in enumerate(samples)
                    },
                )
            closure.append(test)
        joint = (
            equal_mass_closure(np.concatenate(history), sources)
            if len(history) == 2
            else dict(status="unverified_endpoint")
        )
        equal_mass.append(dict(branch=pair[0]["branch"], **joint))
        common = (
            equal_mass_closure(np.concatenate(history), sources, channel="sum")
            if len(history) == 2
            else dict(status="unverified_endpoint")
        )
        rational_sum.append(dict(branch=pair[0]["branch"], **common))
    status = "mismatch" if "mismatch" in statuses else ("matched" if statuses == {"matched"} else "unresolved")
    return dict(
        endpoint_status=status,
        particle_mix=finite,
        density_closure=closure,
        equal_mass_history=equal_mass,
        rational_sum_history=rational_sum,
        modes=MODES.tolist(),
        box=BOX,
        mesh=N,
        phases_rad=PHASES.tolist(),
        steps=rows,
        physical_transfer_functions=False,
        primordial_initial_modes=False,
    )


if __name__ == "__main__":
    inputs = [json.loads(Path(path).read_text()) for path in ("coupled_k5.json", "coupled.json")]
    with Path("two_scales.json").open("x") as stream:
        json.dump(replay(inputs, "chart.so"), stream, indent=2, allow_nan=False)
