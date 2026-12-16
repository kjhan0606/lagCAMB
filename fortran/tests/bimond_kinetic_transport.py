"""Test transport of instantaneous kinetic eigenspaces in the archived scalar fixtures."""

import argparse
import json
from pathlib import Path

import mpmath as mp
from verify_bimond_coupled_twin import constrained_scalar_system, equal_mass_seed, history, quadratic_action
from verify_bimond_scalar_history import require, serialized


def columns(vectors: mp.matrix, indices: list[int]) -> mp.matrix:
    return mp.matrix([[vectors[row, col] for col in indices] for row in range(vectors.rows)])


def spectral_norm(matrix: mp.matrix) -> mp.mpf:
    return mp.svd_r(matrix, compute_uv=False)[0]


def common_kernel(bg, basis: mp.matrix, checkpoint: dict, coarse, fine) -> dict:
    """Measure rank after pulling all sampled negative projections back to the initial state."""
    n = basis.rows // 2
    negative_count = n - basis.cols // 2
    times = coarse.endpoint_times[1:]
    projection = mp.zeros(2 * negative_count * len(times), basis.cols)
    difference = projection.copy()
    for i, t in enumerate(times):
        values, vectors = mp.eigsy(bg.operator(t).kinetic)
        negative = columns(vectors, [j for j, value in enumerate(values) if value < 0]).T
        if negative.rows != negative_count:
            raise ValueError("Kinetic signature changed")
        exact, _ = fine.evaluate(t)
        comparison, _ = coarse.evaluate(t)
        for block in range(2):
            projected_rows = slice((2 * i + block) * negative_count, (2 * i + block + 1) * negative_count)
            state_rows = slice(block * n, (block + 1) * n)
            projection[projected_rows, :] = negative * exact[state_rows, :] * basis
            difference[projected_rows, :] = negative * (exact - comparison)[state_rows, :] * basis
    _, singular, right = mp.svd_r(projection)
    refinement = spectral_norm(difference)
    cutoff = max(mp.mpf("1e-25") * singular[0], 32 * refinement)
    rank = sum(value > cutoff for value in singular)
    coarse_rank = sum(value > cutoff for value in mp.svd_r(projection - difference, compute_uv=False))
    if rank != coarse_rank:
        raise ValueError("Refinement changes the resolved rank")
    force_samples = []
    if rank < basis.cols:
        candidates = basis * right[rank:, :].T
        for sample in checkpoint["samples"]:
            force = mp.matrix([[mp.mpf(x) for x in sample["mesh_acceleration"][key]] for key in ("ordinary", "twin")])
            sv = mp.svd_r(force * candidates, compute_uv=False) / spectral_norm(force)
            force_samples.append({"tau": sample["tau"], "relative_force_singular_values": list(sv)})
    return {
        "times": times,
        "singular_values": list(singular),
        "refinement_difference_norm": refinement,
        "rank_cutoff": cutoff,
        "resolved_rank": rank,
        "unresolved_dimension": basis.cols - rank,
        "candidate_force_samples": force_samples,
    }


def transport_case(system, wave_number: int, checkpoint: dict) -> dict:
    branch = checkpoint["branch"]
    seed = equal_mass_seed(system, branch)
    if checkpoint["initial"] != {key: str(value) for key, value in seed.items()}:
        raise ValueError("Initial fixture mismatch")
    bg = history.BackgroundHistory(system, seed, k=wave_number, end_time="0.001")
    if bg.branch != branch:
        raise ValueError("Wrong interaction branch")
    coarse, fine = [history.ScalarHistory(bg, steps=steps) for steps in (2, 4)]
    n = len(system.dynamic_fields)
    initial_values, initial_vectors = mp.eigsy(bg.operator(0).kinetic)
    positive = columns(initial_vectors, [i for i, value in enumerate(initial_values) if value > 0])
    rank = positive.cols
    basis = mp.zeros(2 * n, 2 * rank)
    basis[:n, :rank] = positive
    basis[n:, rank:] = positive
    results = []
    for index, reference in zip((0, 2, 4), checkpoint["samples"], strict=True):
        t = fine.endpoint_times[index]
        require(abs(t - mp.mpf(reference["tau"])), "1e-42", "Archived sampling time")
        kinetic = bg.operator(t).kinetic
        values, vectors = mp.eigsy(kinetic)
        error = max(
            abs(value - mp.mpf(saved)) / max(1, abs(value))
            for value, saved in zip(values, reference["kinetic"], strict=True)
        )
        require(error, "1e-34", "Archived kinetic spectrum")
        negative = columns(vectors, [i for i, value in enumerate(values) if value < 0])
        if negative.cols != reference["negative_directions"] or negative.cols + rank != n:
            raise ValueError("Kinetic signature changed")
        matrix, _ = fine.evaluate(t)
        comparison, _ = coarse.evaluate(t)
        require(mp.norm(matrix - comparison) / max(1, mp.norm(matrix)), "1e-12", "Scalar basis refinement")
        state = matrix * basis
        state_difference = (matrix - comparison) * basis
        sample = {"tau": t, "kinetic_spectrum_relative_error": error, "channels": {}}
        for name, input_slice in (("initial_fields", slice(0, rank)), ("initial_rates", slice(rank, None))):
            for kind, rows in (("fields", slice(0, n)), ("rates", slice(n, None))):
                block = state[rows, input_slice]
                amplitude = spectral_norm(negative.T * block)
                scale = spectral_norm(block)
                refinement = spectral_norm(negative.T * state_difference[rows, input_slice])
                if index == 0:
                    require(amplitude, "1e-80", "Initial negative projection")
                sample["channels"][f"{name}_to_{kind}"] = {
                    "negative_projection_norm": amplitude,
                    "relative_to_propagated_block_norm": amplitude / scale if scale else None,
                    "projection_refinement_difference": refinement,
                }
        results.append(sample)
    refined = history.ScalarHistory(bg, steps=8)
    return {
        "k": wave_number,
        "branch": branch,
        "initial_positive_dimension": rank,
        "samples": results,
        "sampled_common_kernel": common_kernel(bg, basis, checkpoint, fine, refined),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint_directory", type=Path)
    args = parser.parse_args()
    with mp.workdps(100):
        system = constrained_scalar_system(quadratic_action("scalar", include_matter=True), twin_dust=True)
        cases = []
        for k, filename in ((10, "coupled.json"), (5, "coupled_k5.json")):
            checkpoint = json.loads((args.checkpoint_directory / filename).read_text())
            fields = list(map(str, system.dynamic_fields))
            if checkpoint["k"] != k or checkpoint["fields"] != fields:
                raise ValueError("Checkpoint scale or field order mismatch")
            for case in checkpoint["cases"]:
                cases.append(transport_case(system, k, case))
        report = {
            "fields": fields,
            "norm": "Euclidean spectral norm in the archived reduced coordinate basis",
            "physical_transfer_functions": False,
            "primordial_initial_modes": False,
            "cases": cases,
        }
        with Path("kinetic_transport.json").open("x") as stream:
            json.dump(serialized(report, 45), stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    main()
