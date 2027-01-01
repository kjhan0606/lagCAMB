"""Test whether matching the matter inputs excludes the local fast BIMOND scalar mode."""

import argparse
import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, ScalarHistory, first_order_matrix
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_retuned_lapse import reconstruct
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction

FIELDS = ("zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin")
MATTER = (
    "ordinary_proper_density",
    "twin_proper_density",
    "ordinary_coordinate_velocity",
    "twin_coordinate_velocity",
    "radiation_field",
    "radiation_rate_over_k",
)
COUNTS = ("ordinary_coordinate_number", "twin_coordinate_number")


def matter_inputs(op, state, k):
    """Evaluate the linear fluid inputs in the ordinary dust slicing and chart."""
    raw = op.reconstruct(state[:7, :], k * state[7:, :])
    index = op.system.auxiliary_indices[0]
    ordinary = reconstruct(op, list(state), k)["delta"]
    return {
        "ordinary_proper_density": ordinary,
        "twin_proper_density": state[6] - 2 * state[3] - state[4],
        "ordinary_coordinate_velocity": -raw.raw_position[index],
        "twin_coordinate_velocity": -state[13],
        "radiation_field": state[5],
        "radiation_rate_over_k": state[12],
        "ordinary_coordinate_number": ordinary + 3 * state[0],
        "twin_coordinate_number": state[6],
    }


def input_matrix(op, k):
    basis = mp.eye(2 * len(FIELDS))
    columns = [matter_inputs(op, basis[:, i], k) for i in range(basis.cols)]
    return mp.matrix([[row[name] for row in columns] for name in MATTER + COUNTS])


def allowed_fast_direction(rows, left):
    """Maximize excitation of the normalized fast left eigenvector with fixed inputs."""
    scaled = mp.matrix(rows)
    row_norms = [mp.norm(scaled[i, :]) for i in range(scaled.rows)]
    if not all(mp.isfinite(norm) and norm > 0 for norm in row_norms):
        raise ValueError("Missing input constraint")
    for i, norm in enumerate(row_norms):
        scaled[i, :] /= norm
    _, singular, vt = mp.svd(scaled)
    rank = sum(value > mp.mpf("1e-36") * singular[0] for value in singular)
    row_space = vt[:rank, :]
    projector = mp.eye(rows.cols) - row_space.T * row_space
    defect = max(mp.norm(scaled * projector), mp.norm(projector * projector - projector))
    if not mp.isfinite(defect) or defect > mp.mpf("1e-29"):
        raise ValueError("Unresolved input constraint subspace")
    projected = projector * left.T
    fraction = mp.norm(projected) / mp.norm(left)
    info = dict(
        constraint_rank=rank,
        unconstrained_dimensions=rows.cols - rank,
        singular_values=list(singular),
        normalized_projector_defect=defect,
        admissible_fraction_of_fast_projection=fraction,
    )
    if fraction < mp.mpf("1e-27"):
        return None, info
    seed = projected / mp.norm(projected)
    info["normalized_initial_input_residual"] = mp.norm(scaled * seed)
    info["seed"] = list(seed)
    if info["normalized_initial_input_residual"] > mp.mpf("1e-29"):
        raise ValueError("The proposed perturbation changes the fixed inputs")
    return seed, info


def growing_mode(op, k):
    transform = mp.diag([1] * 7 + [k] * 7)
    inverse = mp.diag([1] * 7 + [1 / k] * 7)
    matrix = inverse * first_order_matrix(op) * transform / k
    rates, left, _ = mp.eig(matrix, left=True, right=True)
    index = max(range(len(rates)), key=lambda i: mp.re(rates[i]))
    rate = rates[index]
    row = left[index, :]
    row /= max(row, key=abs)
    if abs(mp.im(rate)) > mp.mpf("1e-37") or max(abs(mp.im(x)) for x in row) > mp.mpf("1e-36"):
        raise ValueError("The archived fast mode is not a resolved real mode")
    row = mp.matrix([[mp.re(x) for x in row]])
    row /= mp.norm(row)
    residual = mp.norm(row * matrix - mp.re(rate) * row) / max(1, abs(rate))
    if not mp.isfinite(residual) or residual > mp.mpf("1e-35"):
        raise ValueError("Fast left eigenvector residual exceeds the precision bound")
    return mp.re(rate), row, transform, inverse


def propagated_rows(bg, seeds, transform, inverse, steps):
    # Build the fundamental solution once. Both constrained seeds use the same background.
    history = ScalarHistory(bg, steps=steps, stages=4)
    rows = {}
    for name, seed in seeds.items():
        if seed is None:
            continue
        samples = []
        for j in (steps // 2, steps):
            endpoint = history.endpoint_times[j]
            state = inverse * history.endpoint_matrices[j] * transform * seed
            values = matter_inputs(bg.operator(endpoint), state, bg.k)
            samples.append(dict(k_tau=endpoint * bg.k, state_norm=mp.norm(state), state=list(state), matter=values))
        rows[name] = samples
    return rows, history.maximum_linear_solve_residual


def measure(system, params, interaction, reference):
    k = mp.mpf(reference["k"])
    bg = BackgroundHistory(
        system,
        params,
        k=int(k),
        end_time=mp.nstr(4 / k, 45),
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
        interaction=interaction,
    )
    op = bg.operator(mp.mpf(0))
    rate, left, transform, inverse = growing_mode(op, k)
    if abs(rate - mp.mpf(reference["rate_over_k"])) > mp.mpf("1e-39"):
        raise ValueError("The starting rate disagrees with the archived retuned solution")
    rows = input_matrix(op, k)
    reference_state = mp.matrix([mp.mpf(value) for value in reference["seed"]])
    reference_inputs = matter_inputs(op, reference_state, k)
    variants = {"fixed_matter": MATTER, "fixed_matter_and_counts": MATTER + COUNTS}
    seeds, results = {}, {}
    for name, inputs in variants.items():
        seed, record = allowed_fast_direction(rows[: len(inputs), :], left)
        record["fixed_inputs"] = list(inputs)
        if seed is not None:
            actual = matter_inputs(op, seed, k)
            perturbed = matter_inputs(op, reference_state + seed, k)
            defect = max(abs(perturbed[key] - reference_inputs[key]) for key in inputs)
            if max(defect, *(abs(actual[key]) for key in inputs)) > mp.mpf("1e-30"):
                raise ValueError("Direct reconstruction failed to reproduce the initial constraints")
            record["initial_matter_difference"] = actual
            record["maximum_reference_input_change"] = defect
            seeds[name] = seed
        results[name] = record
        projection = record["admissible_fraction_of_fast_projection"]
        print("MATTER_INPUTS_PROJECTED", int(k), name, mp.nstr(projection, 12), flush=True)
    report = dict(k=int(k), fastest_rate_over_k=rate, reference_inputs=reference_inputs, input_sets=results)
    if not seeds:
        return report
    coarse, _ = propagated_rows(bg, seeds, transform, inverse, 8)
    for steps in (16, 32):
        fine, residual = propagated_rows(bg, seeds, transform, inverse, steps)
        errors = {
            name: [
                mp.norm(mp.matrix(old["state"]) - mp.matrix(new["state"])) / max(1, new["state_norm"])
                for old, new in zip(coarse[name], samples, strict=True)
            ]
            for name, samples in fine.items()
        }
        if all(max(row) < mp.mpf("1e-7") for row in errors.values()):
            break
        coarse = fine
    else:
        raise ValueError("Evolved constrained inputs are not resolved in time")
    for name, samples in fine.items():
        results[name].update(samples=samples, relative_step_changes=errors[name])
    print("MATTER_INPUTS_VERIFIED", int(k), steps, flush=True)
    return dict(report, linear_solve_residual=residual, convergence_steps=[steps // 2, steps])


def main(k):
    prior = json.loads(Path("retuned_growth.json").read_text())
    if prior["fields"] != list(FIELDS):
        raise ValueError("The reference uses different scalar coordinates")
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    if not algebraic or tuple(map(str, system.dynamic_fields)) != FIELDS:
        raise ValueError("Unexpected retuned scalar basis")
    params, interaction, shift = retuned_fixture(system)
    archived_shift = mp.mpf(prior["interaction_constant_shift"])
    if abs(shift - archived_shift) > mp.mpf("1e-42") * max(1, abs(shift)):
        raise ValueError("The reference uses a different interaction offset")
    (reference,) = (row for row in prior["measurements"] if row["k"] == k and row["status"] == "integrated")
    report = dict(
        scope="Local ordinary-dust slicing and fixed Fourier chart. Scaled position and rate norm.",
        interaction_constant_shift=shift,
        measurement=measure(system, params, interaction, reference),
    )
    Path(f"matter_inputs_{k}.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k", type=int, choices=(10000, 100000))
    args = parser.parse_args()
    with mp.workdps(80):
        main(args.k)
