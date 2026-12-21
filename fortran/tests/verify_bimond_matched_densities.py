"""Compare two continuations of the same large-scale spatial dilation.

The second seed changes only the twin coordinate number contrast and the
ordinary radiation field rate. It imposes common-time density contrasts on
one slice. Metric positions and rates are unchanged. The reconstructed
relative dust current is measured separately.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_dilation_history import evolution, measure
from verify_bimond_independent_curvatures import make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction

ENTROPIES = ("twin_minus_common_density", "radiation_minus_common_density")
COMPARE = (*ENTROPIES, "ordinary_delta", "twin_delta", "radiation_delta", "twin_minus_ordinary_current")


def match_densities(bg, seed):
    # Both density corrections affect the lapse equation for ordinary dust.
    # Solve the coupled linear response instead of holding that density fixed.
    zero = mp.mpf(0)

    def contrasts(x):
        row = measure(bg, zero, x)
        return mp.matrix([row[name] for name in ENTROPIES])

    mismatch = contrasts(seed)
    response = mp.zeros(2)
    for j, index in enumerate((6, 7 + 5)):
        basis = mp.zeros(14, 1)
        basis[index] = 1
        response[:, j] = contrasts(basis)
    correction = mp.lu_solve(response, -mismatch)
    initial = seed.copy()
    initial[6] += correction[0]
    initial[12] += correction[1]
    if mp.norm(contrasts(initial)) > mp.mpf("1e-35") * mp.norm(mismatch):
        raise ValueError("Dust and radiation do not share the initial density clock")
    return initial, list(correction), mp.cond(response)


def main():
    prior = json.loads(Path("dilation_history.json").read_text())
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    order = list(map(str, system.dynamic_fields))
    if not algebraic or order != ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"]:
        raise ValueError("Unknown scalar coordinates")
    if list(map(str, system.auxiliary_fields)) != ["S"]:
        raise ValueError("Unknown shift convention")
    params, interaction, _ = retuned_fixture(system)
    seed = mp.matrix([1, 0, 0, 1, 1, 0, 3] + [0] * 7)
    result = []
    for scale in ("0.01", "0.001"):
        bg = BackgroundHistory(
            system,
            params,
            k=scale,
            end_time="0.004",
            dps=80,
            degree=24,
            background_tolerance="1e-52",
            on_shell_tolerance="1e-30",
            max_condition="1e40",
            interaction=interaction,
        )
        (control,) = (record for record in prior if mp.mpf(record["k"]) == bg.k)
        original = measure(bg, mp.mpf(0), seed)
        if any(abs(original[key] - mp.mpf(control["rows"][0][key])) > mp.mpf("1e-40") for key in COMPARE):
            raise ValueError("Original dilation does not reproduce the archived initial slice")
        initial, correction, condition = match_densities(bg, seed)
        coarse, fine = (evolution(bg, initial, num) for num in (4, 8))
        differences = []
        for row, ref in zip(fine, control["rows"], strict=True):
            if abs(row["tau"] - mp.mpf(ref["tau"])) + abs(row["a"] - mp.mpf(ref["a"])) > mp.mpf("1e-40"):
                raise ValueError("Inconsistent background or output time")
            differences.append({key: row[key] - mp.mpf(ref[key]) for key in COMPARE})
        errors = {key: max(abs(x[key] - y[key]) for x, y in zip(coarse, fine, strict=True)) for key in COMPARE}
        continuity = max(row["continuity_error"] for row in fine[1:])
        if max(continuity, *errors.values()) > mp.mpf("1e-10") or not all(
            mp.isfinite(x) for x in (condition, *correction)
        ):
            raise ValueError("Unresolved linear solution or evolution")
        result.append(
            dict(
                k=bg.k,
                twin_count_correction=correction[0],
                radiation_rate_correction=correction[1],
                response_condition=condition,
                rows=fine,
                difference_from_dilation=differences,
                absolute_time_resolution_errors=errors,
            )
        )
        print("DENSITIES_MATCHED_AND_EVOLVED", scale, flush=True)
    Path("matched_densities.json").write_text(json.dumps(serialized(result, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
