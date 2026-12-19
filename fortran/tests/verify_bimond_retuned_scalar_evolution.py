"""Short scalar evolution of a quiet-rate witness on the retuned background.

The witness has zero initial dust rates, not zero densities or a primordial
mode. It is an arbitrarily normalized linear state, not an observed galaxy.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, HistoryDomainError
from bimond_retuned_fixture import retuned_fixture
from bimond_scalar import ScalarReductionError
from verify_bimond_evolving_dust import evolve
from verify_bimond_fixed_spectrum import quiet_subspace
from verify_bimond_independent_curvatures import make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction

with mp.workdps(80):
    prior = json.loads(Path("retuned_spectrum.json").read_text())
    (point,) = (row for row in prior["spectrum"] if row["k"] == 10000 and row["dps"] == 80)
    witnesses = [projection["excitation"] for projection in point["projections"] if "excitation" in projection]
    if len(witnesses) != 1 or witnesses[0]["status"] != "resolved":
        raise ValueError("Expected a single resolved fastest-mode witness")
    initial = mp.matrix([mp.mpf(value) for value in witnesses[0]["initial_state"]])
    system, ok = reduction(make_action("scalar", include_matter=True), trace=True)
    if not ok or prior["state_fields"] != list(map(str, system.dynamic_fields)) or initial.rows != 14:
        raise ValueError("Archived witness and scalar system fields disagree")
    params, interaction, shift = retuned_fixture(system)
    bg = BackgroundHistory(
        system,
        params,
        k=10000,
        end_time="0.00001",
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
        interaction=interaction,
    )
    print("RETUNED_SCALAR_HISTORY_SYSTEM_READY", flush=True)
    op0 = bg.operator(0)
    rows, _ = quiet_subspace(op0, 10000)
    leakage = mp.norm(rows * initial) / max(1, mp.norm(rows) * mp.norm(initial))
    if leakage > mp.mpf("1e-35"):
        raise ValueError("The serialized witness no longer has three quiet dust rates")
    prior_min = mp.mpf(point["min_kinetic"])
    current_min = min(mp.eigsy(op0.kinetic, eigvals_only=True))
    if abs(current_min / prior_min - 1) > mp.mpf("1e-24"):
        raise ValueError("The initial scalar operator differs from the frozen spectrum")
    diagnostic = []
    for i in range(5):
        t = bg.end_time * i / 4
        op = bg.unreduced_operator(t)
        K, C, Ay = (op.blocks[key] for key in ("Kd", "C", "Ay"))
        joint = mp.matrix(K.rows + Ay.rows)
        joint[: K.rows, : K.rows], joint[: K.rows, K.rows :] = K, C
        joint[K.rows :, : K.rows], joint[K.rows :, K.rows :] = C.T, Ay
        singular = mp.svd(joint, compute_uv=False)
        eigen = list(mp.eigsy(joint, eigvals_only=True))
        threshold = max(1, *(abs(x) for x in eigen)) * mp.mpf("1e-35")
        condition = max(singular) / min(singular) if min(singular) > 0 else mp.inf
        diagnostic.append(
            dict(
                time=t,
                Ay=Ay[0, 0],
                Ay_dot=op.derivatives["Ay"][0, 0],
                Ay_relative_to_joint=abs(Ay[0, 0]) / max(1, mp.norm(joint)),
                joint_condition=condition,
                joint_inertia=[
                    sum(x > threshold for x in eigen),
                    sum(x < -threshold for x in eigen),
                    sum(abs(x) <= threshold for x in eigen),
                ],
            )
        )
    Path("scalar_shift_samples.json").write_text(json.dumps(serialized(diagnostic, 45), indent=2) + "\n")
    signs = [mp.sign(row["Ay"]) for row in diagnostic]
    report = dict(
        candidate=0,
        k=10000,
        end=bg.end_time,
        interaction_constant_shift=shift,
        initial_leakage=leakage,
        shift_samples=diagnostic,
        initial_state=list(initial),
        histories=[],
        scope="One short retuned background and one arbitrarily normalized scalar witness. "
        "Matter contrast changes use the modeled continuity relation, not an independent "
        "lapse-density reconstruction; radiation is a scalar perfect fluid, not the full "
        "Boltzmann hierarchy. No primordial mode or galaxy observable is supplied.",
    )
    if 0 in signs or min(signs) != max(signs):
        report["status"] = "sampled_shift_sign_change_or_zero"
    elif any(not mp.isfinite(row["joint_condition"]) or row["joint_condition"] > mp.mpf("1e40") for row in diagnostic):
        report["status"] = "sampled_bordered_condition_unresolved"
    else:
        names = list(map(str, system.dynamic_fields))
        for count in (2, 4, 8):
            try:
                result = evolve(bg, initial, count)
            except (HistoryDomainError, ScalarReductionError) as exc:
                report.update(status="scalar_evolution_rejected", reason=str(exc), failed_steps=count)
                break
            state = result["state"]
            twin = state[names.index("D_twin")] - initial[names.index("D_twin")]
            result["twin_count_change"] = twin - 3 * (state[names.index("zeta")] - initial[names.index("zeta")])
            result["twin_proper_change"] = (
                twin
                - 2 * (state[names.index("zetahat")] - initial[names.index("zetahat")])
                - (state[names.index("ellhat")] - initial[names.index("ellhat")])
            )
            result["steps"] = count
            report["histories"].append(result)
            Path(f"scalar_evolution_steps_{count}.json").write_text(json.dumps(serialized(result, 45), indent=2) + "\n")
            print("RETUNED_SCALAR_HISTORY", count, flush=True)
        else:
            report["status"] = "completed_short_interval"
    report["maximum_background_energy_residual"] = bg.maximum_constraint
    report["maximum_background_tadpole_residual"] = bg.maximum_tadpole
    Path("retuned_scalar_evolution.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
