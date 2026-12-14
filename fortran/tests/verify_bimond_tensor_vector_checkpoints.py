"""Check principal tensor and vector coefficients on the archived scalar history."""

import argparse
import hashlib
import json
from pathlib import Path

import mpmath as mp

from verify_bimond_scalar_history import load_module, require, serialized


REPO = Path(__file__).resolve().parents[2]
ARCHIVE = Path("fortran/tests/bimond_validation_2026-11-07")
CHECKPOINTS = ARCHIVE / "scalar_history.json"
TOLERANCE = "1e-70"


def check_sample(implementation, interaction, sample, sign):
    log_metric = sample["background_log_state"][:3]
    z = mp.mpf(sample["Z"])
    if mp.sign(z) != sign:
        raise AssertionError("Checkpoint Z changed sign")
    mprime = interaction.jet(z)[1]
    principal = implementation.positive_eh_tensor_vector(log_metric, mprime)

    # Reconstruct the action terms from the individual metric factors.
    # The interaction coefficients here come from the connection contraction.
    a, b, x = [mp.exp(mp.mpf(value)) for value in log_metric]
    ordinary_volume = a**3
    twin_kinetic_weight = b**3 / x
    twin_gradient_weight = b * x
    interaction_weight = mp.sqrt(x) * (a * b) ** mp.mpf("1.5") * mprime
    s = (b / (a * x)) ** 2
    t = twin_kinetic_weight / ordinary_volume
    m = interaction_weight / ordinary_volume
    errors = []
    for p, q in ((1, 0), (0, 1), (1, 1)):
        direction = mp.matrix([p, q])
        kinetic = (
            ordinary_volume * p**2
            + twin_kinetic_weight * q**2
            + interaction_weight * (-p**2 + 2 * s * p * q + (1 - 2 * s) * q**2)
        ) / ordinary_volume
        gradient = (a * p**2 + twin_gradient_weight * q**2 - interaction_weight / a**2 * (p - q) ** 2) / a
        errors.extend(
            (
                abs(mp.fdot(direction, principal.tensor_kinetic * direction) - kinetic),
                abs(mp.fdot(direction, principal.tensor_gradient * direction) - gradient),
            )
        )

    # Solve the two original shift constraints with relative rate d=1.
    shift_block = mp.matrix([[1 - m, m], [m, t - m]])
    shift_source = mp.matrix([0, m * (1 - s)])
    shifts = mp.lu_solve(shift_block, shift_source)
    vector = mp.fdot(shifts, shift_block * shifts - 2 * shift_source)
    errors.append(abs(mp.det(shift_block) - principal.vector_shift_determinant))
    if principal.vector_relative_kinetic is None:
        raise AssertionError("Archived checkpoint has degenerate vector constraints")
    errors.append(abs(vector - principal.vector_relative_kinetic))
    maximum_error = max(errors)
    require(maximum_error, TOLERANCE, "Checkpoint action and shift reconstruction")

    kinetic_eigenvalues = list(mp.eigsy(principal.tensor_kinetic, eigvals_only=True))
    gradient_eigenvalues = list(mp.eigsy(principal.tensor_gradient, eigvals_only=True))
    if min(kinetic_eigenvalues + gradient_eigenvalues + [vector]) <= 0:
        raise AssertionError("Archived checkpoint lost principal tensor or vector positivity")
    scalar_negatives = sum(mp.mpf(value) < 0 for value in sample["kinetic_eigenvalues"])
    if scalar_negatives != sample["negative_kinetic_directions"] or scalar_negatives != 2:
        raise AssertionError("Archived checkpoint does not have two scalar ghost directions")
    return {
        "tau": sample["tau"],
        "Z": z,
        "s": principal.s,
        "t": principal.t,
        "m": principal.m,
        "tensor_kinetic_eigenvalues": kinetic_eigenvalues,
        "tensor_gradient_eigenvalues": gradient_eigenvalues,
        "vector_shift_determinant": principal.vector_shift_determinant,
        "vector_relative_kinetic": principal.vector_relative_kinetic,
        "scalar_negative_kinetic_directions": scalar_negatives,
        "maximum_action_reconstruction_error": maximum_error,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--characteristics", action="store_true", help="Include principal tensor speeds")
    args = parser.parse_args()

    data = (REPO / CHECKPOINTS).read_bytes()
    manifest = (REPO / ARCHIVE / "scalar_history_local_artifacts.sha256").read_text().splitlines()
    expected = {path: digest for digest, path in (line.split() for line in manifest)}
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected[CHECKPOINTS.as_posix()]:
        raise AssertionError("Archived scalar history checksum mismatch")
    history = json.loads(data)
    if {case["Z_sign"] for case in history["cases"]} != {-1, 1} or len(history["cases"]) != 2:
        raise AssertionError("Expected one scalar history on each signed Z branch")

    implementation = load_module("bimond_history", REPO / "camb/bimond_history.py")
    interaction = implementation.SignedRationalInteraction()
    with mp.workdps(80):
        # s=1 removes the relative kinetic term even with an invertible shift block.
        coincident = implementation.positive_eh_tensor_vector((0, 0, 0), "0.25")
        if coincident.vector_relative_kinetic is not None or coincident.vector_shift_determinant == 0:
            raise AssertionError("Coincident-cone checkpoint did not request a constrained analysis")

        cases = []
        for case in history["cases"]:
            sign = case["Z_sign"]
            samples = [check_sample(implementation, interaction, sample, sign) for sample in case["samples"]]
            if args.characteristics:
                for sample, record in zip(case["samples"], samples, strict=True):
                    derivative = interaction.jet(mp.mpf(sample["Z"]))[1]
                    principal = implementation.positive_eh_tensor_vector(sample["background_log_state"][:3], derivative)
                    slow, fast = implementation.tensor_characteristics(principal)
                    if not 0 < slow < 1 < fast < 1 / principal.s:
                        raise AssertionError("Unexpected cone ordering for the archived positive EH candidate")
                    for root in (slow, fast):
                        residual = mp.det(principal.tensor_gradient - root * principal.tensor_kinetic)
                        require(abs(residual), TOLERANCE, "Tensor characteristic polynomial")
                    poles = implementation.ordinary_tensor_poles(principal)
                    for u in (-1, 0, 1):
                        matrix = principal.tensor_gradient - u * principal.tensor_kinetic
                        direct = mp.lu_solve(matrix, mp.matrix([1, 0]))[0]
                        expansion = mp.fsum(w / (speed - u) for speed, w in poles)
                        require(abs(direct - expansion), TOLERANCE, "Ordinary tensor response")
                    record["ordinary_tensor_weights"] = [weight for _, weight in poles]
                    record["tensor_speed_squared_ordinary_units"] = [slow, fast]
                    record["twin_light_speed_squared_ordinary_units"] = 1 / principal.s
            if [mp.mpf(sample["tau"]) for sample in samples] != [mp.mpf(tau) for tau in ("0", "0.0005", "0.001")]:
                raise AssertionError("Unexpected checkpoint times")
            cases.append({"Z_sign": sign, "samples": samples})

        report = {
            "scope": "Principal TT and transverse-vector terms, alpha=beta=1, f=1, ordinary inverse-metric Z",
            "input": CHECKPOINTS.as_posix(),
            "input_sha256": digest,
            "working_digits": mp.mp.dps,
            "action_reconstruction_tolerance": TOLERANCE,
            "coincident_vector_guard_passed": True,
            "physical_transfer_functions": False,
            "cases": cases,
        }
        with args.output.open("x") as stream:
            json.dump(serialized(report, 24), stream, indent=2)
            stream.write("\n")


if __name__ == "__main__":
    main()
