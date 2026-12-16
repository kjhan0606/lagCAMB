"""Test confinement to the moving positive kinetic configuration space."""

import argparse
import json
from pathlib import Path

import mpmath as mp
from bimond_kinetic_transport import columns, spectral_norm
from verify_bimond_coupled_twin import constrained_scalar_system, equal_mass_seed, history, quadratic_action
from verify_bimond_scalar_history import require, serialized


def kinetic_spaces(operator):
    values, vectors = mp.eigsy(operator.kinetic)
    negative = [i for i, value in enumerate(values) if value < 0]
    positive = [i for i, value in enumerate(values) if value > 0]
    if len(negative) + len(positive) != len(values):
        raise ValueError("Cannot split a singular kinetic matrix")
    return values, negative, positive, columns(vectors, negative), columns(vectors, positive)


def tangent_basis(operator):
    """Allow the rate required by the rotation of the positive eigenspace."""
    values, neg, pos, negative, positive = kinetic_spaces(operator)
    n, p = positive.rows, positive.cols
    cross_derivative = negative.T * operator.kinetic_dot * positive
    connection = mp.matrix(
        [[cross_derivative[i, j] / (values[b] - values[a]) for j, b in enumerate(pos)] for i, a in enumerate(neg)]
    )
    basis = mp.zeros(2 * n, 2 * p)
    basis[:n, :p] = positive
    basis[n:, :p] = negative * connection
    basis[n:, p:] = positive
    eigenvalues, eigenvectors = mp.eigsy(basis.T * basis)
    basis = basis * eigenvectors * mp.diag([1 / mp.sqrt(x) for x in eigenvalues]) * eigenvectors.T
    constraint = mp.zeros(2 * len(neg), 2 * n)
    constraint[: len(neg), :n] = negative.T
    constraint[len(neg) :, :n] = -connection * positive.T
    constraint[len(neg) :, n:] = negative.T
    require(mp.norm(constraint * basis), "1e-70", "Initial configuration and tangent restrictions")
    require(mp.norm(basis.T * basis - mp.eye(basis.cols)), "1e-70", "Initial basis normalization")
    return basis, connection, constraint


def rank_check(lower, higher):
    low = mp.svd_r(lower, compute_uv=False)
    high = mp.svd_r(higher, compute_uv=False)
    difference = spectral_norm(higher - lower)
    cutoff = max(mp.mpf("1e-25") * high[0], 32 * difference)
    rank = sum(value > cutoff for value in high)
    if rank != sum(value > cutoff for value in low):
        raise ValueError("Refinement changes the resolved projection rank")
    return {
        "rows": higher.rows,
        "columns": higher.cols,
        "resolved_rank": rank,
        "unresolved_dimension": higher.cols - rank,
        "singular_values": list(high),
        "integration_difference_norm": difference,
        "rank_cutoff": cutoff,
    }


def test_case(system, k, fixture):
    branch = fixture["branch"]
    seed = equal_mass_seed(system, branch)
    if fixture["initial"] != {key: str(value) for key, value in seed.items()}:
        raise ValueError("Initial fixture mismatch")
    bg = history.BackgroundHistory(system, seed, k=k, end_time="0.001")
    if bg.branch != branch:
        raise ValueError("Wrong interaction branch")
    n = len(system.dynamic_fields)
    initial = bg.operator(0)
    basis, connection, constraint = tangent_basis(initial)
    if basis.cols != 8:
        raise ValueError("Unexpected kinetic signature on the archived fixtures")
    # Independently check the sign of the spectral-projector derivative
    # against a fourth-order forward difference along the on-shell history.
    _, _, _, initial_negative, initial_positive = kinetic_spaces(initial)
    step = mp.mpf("1e-10")
    coeffs = (-25, 48, -36, 16, -3)
    finite_difference = mp.zeros(n)
    for i, coefficient in enumerate(coeffs):
        _, _, _, neg, _ = kinetic_spaces(bg.operator(i * step))
        finite_difference += coefficient * neg * neg.T
    finite_difference /= 12 * step
    derivative_error = spectral_norm(initial_negative.T * finite_difference * initial_positive + connection)
    require(derivative_error / max(1, spectral_norm(connection)), "1e-23", "Projector derivative")

    coarse, fine = [history.ScalarHistory(bg, steps=steps) for steps in (8, 16)]
    times = coarse.endpoint_times
    count = n - basis.cols // 2
    maps = [mp.zeros(len(times) * count, 2 * n) for _ in range(2)]
    for i, t in enumerate(times):
        _, _, _, negative, _ = kinetic_spaces(bg.operator(t))
        if negative.cols != count:
            raise ValueError("Kinetic signature changed")
        for record, solution in zip(maps, (coarse, fine), strict=True):
            matrix, _ = solution.evaluate(t)
            record[i * count : (i + 1) * count, :] = negative.T * matrix[:n, :]
    tangent_maps = [record[count:, :] * basis for record in maps]
    constraint_maps = [mp.matrix([*constraint.tolist(), *record[count:, :].tolist()]) for record in maps]
    return {
        "k": k,
        "branch": branch,
        "times_tau": times,
        "tangent_rate_connection_norm": spectral_norm(connection),
        "projector_derivative_check_error": derivative_error,
        "fields_only_unrestricted_initial_state": rank_check(*maps),
        "fields_only_initial_tangent_state": rank_check(*tangent_maps),
        "fields_and_initial_tangent_constraints": rank_check(*constraint_maps),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint_directory", type=Path)
    parser.add_argument("--case", type=int, choices=range(4))
    args = parser.parse_args()
    with mp.workdps(100):
        system = constrained_scalar_system(quadratic_action("scalar", include_matter=True), twin_dust=True)
        fields = list(map(str, system.dynamic_fields))
        results = []
        for group, (k, name) in enumerate(((5, "coupled_k5.json"), (10, "coupled.json"))):
            archive = json.loads((args.checkpoint_directory / name).read_text())
            if archive["k"] != k or archive["fields"] != fields:
                raise ValueError("Unexpected fixture scale or ordering")
            if len(archive["cases"]) != 2:
                raise ValueError("Unexpected fixture count")
            for index, fixture in enumerate(archive["cases"]):
                if args.case is not None and args.case != 2 * group + index:
                    continue
                results.append(test_case(system, k, fixture))
                print(f"Completed k={k} branch={fixture['branch']}", flush=True)
        report = {
            "fields": fields,
            "norm": "Euclidean spectral norm in the archived reduced coordinates",
            "scope": "Linear confinement of configurations with a moving positive projector on the four fixtures",
            "physical_transfer_functions": False,
            "cases": results,
        }
        with Path("kinetic_tangent.json").open("x") as stream:
            json.dump(serialized(report, 45), stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    main()
