"""Compare periodic finite-gradient responses with two archived independent solvers."""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_plane import FrozenPlane


def read(filename):
    return json.loads(Path(filename).read_text())


def flat_control(p, rows):
    """Insert the native rational plane solution into all eight variational fluxes."""
    flat = FrozenPlane(dict(p, a=1, b=1, X=1, U=0, V=0, W=0, a0bar=1))
    checks = []
    for row in rows:
        n = row["mesh"]
        epsilon = row["epsilon"]
        # A unit box with G=1, a0=1. The centered density and face flux use the
        # discrete wave number, as in the archived native CPU calculation.
        phase = 2 * np.pi * (np.arange(n) + 1) / n
        newton = 4 * np.pi * epsilon * np.sin(phase) / (2 * n * np.sin(np.pi / n))
        newton[[n // 2 - 1, -1]] = 0
        difference = np.sign(newton) * (np.abs(newton) + np.sqrt(newton**2 + 16 * np.abs(newton))) / 2
        g, t = (newton + difference) / 2, (newton - difference) / 2
        zeros = np.zeros_like(g)
        v = np.column_stack([g, zeros, -g, -g, t, zeros, -t, -t])
        flux, z, _ = flat.flux(v)
        expected = 2 * newton[:, None] * flat.source[:, 0]
        defect = np.max(np.abs(flux - expected)) / np.max(np.abs(expected))
        np.testing.assert_allclose(z, difference**2, atol=1e-14)
        links = v[:, 0] - v[:, 4]
        cell = -(7 * (links + np.roll(links, 1)) - np.roll(links, -1) - np.roll(links, 2)) / 12
        modes = 2 * np.abs(np.fft.rfft(cell)[[1, 3]]) / n
        archived = np.array([row["center_force_fundamental"], row["third_harmonic"]])
        harmonic_error = np.max(np.abs(modes / archived - 1))
        if not (defect < 2e-10 and harmonic_error < 2e-7):
            raise ValueError("Flat equations or native force harmonics failed")
        checks.append(dict(n=n, epsilon=epsilon, flux_error=defect, harmonic_error=harmonic_error))
    if len(checks) != 8:
        raise ValueError("Missing a native control")
    return checks


def linear_control(model, archived, p):
    """Check both source columns against high-precision, gauge-reduced Fourier results."""
    response = model.linear_response()
    np.testing.assert_allclose(model.forms[0, 0, 0], float(archived["z"]), atol=1e-12, rtol=0)
    for row in archived["samples"]:
        reference = np.array(row["scaled_lapse_response"], dtype=float)
        np.testing.assert_allclose(response, reference, atol=2e-12, rtol=0)
        expected = row["wave"] * np.array(row["static_coordinate_acceleration_sine_coefficient"], dtype=float)
        np.testing.assert_allclose(-model.acceleration_factors[:, None] * response, expected, atol=2e-12, rtol=0)
    normalized = -2 * np.array([p["a"], p["b"]])[:, None] * response
    return dict(
        scaled_lapse=response.tolist(),
        relative_to_own_gr=normalized.tolist(),
        equal_mass_acceleration_times_k=(-model.acceleration_factors * response.sum(axis=1)).tolist(),
    )


def harmonics(model, result):
    acceleration = result.gradients[:, [0, 4]] * model.acceleration_factors
    phase = 2 * np.pi * np.arange(len(acceleration)) / len(acceleration)
    sine = np.sin(np.array([[1], [3]]) * phase)
    return 2 * (sine @ acceleration) / len(phase)


def continue_source(model, direction):
    sizes = (64, 128, 256)
    previous = [None] * len(sizes)
    rows = []
    stop = None
    # A is mu/(2k) for an ordinary-only input, with a=a0bar=1.
    for amplitude in np.logspace(-5, 1, 49):
        mu = 2 * amplitude * np.array(direction)
        try:
            solved = [model.periodic(mu, n, last) for n, last in zip(sizes, previous, strict=True)]
        except ArithmeticError as exc:
            stop = dict(amplitude=amplitude, reason=str(exc))
            break
        last = solved[-1]
        modes = harmonics(model, last)
        error = max(
            np.max(np.abs(x.gradients - last.gradients[:: sizes[-1] // n])) for x, n in zip(solved, sizes, strict=True)
        )
        error /= np.max(np.abs(last.gradients))
        spectral_error = max(np.max(np.abs(harmonics(model, x) - modes)) for x in solved) / np.max(np.abs(modes))
        if not max(error, spectral_error) < 1e-6:
            stop = dict(
                amplitude=amplitude,
                reason="Unresolved phase quadrature",
                field_error=error,
                harmonic_error=spectral_error,
            )
            break
        if not rows:
            linear = -model.acceleration_factors * (model.linear_response() @ mu)
            np.testing.assert_allclose(modes[0], linear, atol=1e-8 * amplitude, rtol=1e-6)
        rows.append(
            dict(
                amplitude=amplitude,
                acceleration_sine=modes[0].tolist(),
                acceleration_third=modes[1].tolist(),
                shift_flux_offset=last.flux_offset[[1, 5]].tolist(),
                z_range=[last.argument.min(), last.argument.max()],
                min_singular_value=min(x.min_singular for x in solved),
                max_flux_residual=max(x.residual for x in solved),
                field_error=error,
                harmonic_error=spectral_error,
            )
        )
        previous = solved
    if len(rows) < 9:
        raise ValueError(f"Insufficient weak-source interval for {direction}: {stop}")
    return dict(direction=direction, phases=sizes, rows=rows, first_unresolved=stop)


def main():
    p = {key: float(value) for key, value in read("case_00.json")["parameters"].items()}
    archive = read("static_response.json")
    history = read("retuned_background.json")["records"][0]
    if history["status"] != "local_scalar_operator_evaluated" or history["candidate"] != 0:
        raise ValueError("Unexpected background")
    if float(history["shift"]) != float(archive["interaction_constant_shift"]) or p["a"] != 1 or p["a0bar"] != 1:
        raise ValueError("Unexpected interaction offset or units")
    model = FrozenPlane(p)
    np.testing.assert_allclose(model.forms[1:, 0, 0], model.centres, atol=1e-12, rtol=0)
    controls = dict(
        flat=flat_control(p, read("crosscode_plane.json")["records"]), linear=linear_control(model, archive, p)
    )
    print("CONTROLS_PASS", controls["linear"], flush=True)
    directions = dict(ordinary=[1, 0], twin=[0, 1], equal=[1, 1], opposite=[1, -1])
    cases = {}
    for key, direction in directions.items():
        cases[key] = continue_source(model, direction)
        print(key, cases[key]["rows"][-1], cases[key]["first_unresolved"], flush=True)
    result = dict(
        scope="Static frozen spatial gradients. Sampled continuity does not prove branch uniqueness.",
        units="mu_i/k = 2 amplitude direction_i in 8piG units. Signed coordinate acceleration harmonics.",
        controls=controls,
        cases=cases,
    )
    Path("plane.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
