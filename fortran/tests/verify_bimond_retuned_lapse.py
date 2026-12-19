"""Compare lapse reconstruction with the archived integral of dust continuity."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction


def reconstruct(op, state, k):
    system = op.system
    n = len(system.dynamic_fields)
    if len(state) != 2 * n or op.background[system.symbols["k"]] != k:
        raise ValueError("Wrong field count or wavenumber")
    state = mp.matrix([mp.mpf(v) for v in state])
    # Archived rate components use k*tau, not tau.
    rec = op.reconstruct(state[:n, :], k * state[n:, :])
    local = dict(op.background)
    local.update(zip(system.fields, rec.raw_position, strict=True))
    local.update(zip(system.velocities, rec.raw_velocity, strict=True))
    local.update(zip(system.accelerations, rec.raw_acceleration, strict=True))
    local[system.dust_symbol] = rec.dust_density_perturbation
    lapse = system._evaluate("lapse_full", system.lapse_equation, local)
    parts = system._evaluate("lapse_parts", sp.Matrix(sp.Add.make_args(system.lapse_equation)), local)
    lapse_error = abs(lapse) / max(1, mp.fsum(abs(x) for x in parts))
    terms = (
        op.raw["K"] * rec.raw_acceleration,
        (op.raw["Kdot"] + op.raw["B"] - op.raw["B"].T) * rec.raw_velocity,
        (op.raw["Bdot"] - op.raw["D"]) * rec.raw_position,
    )
    raw_error = mp.norm(op.retained_residual(rec)) / max(1, *(mp.norm(x) for x in terms))
    if not all(mp.isfinite(x) and x < mp.mpf("1e-35") for x in (lapse_error, raw_error)):
        raise ValueError("Endpoint equations failed")
    rho = local[system.symbols["dust_density"]]
    delta = rec.dust_density_perturbation / rho
    if rho <= 0 or not mp.isfinite(delta):
        raise ValueError("Invalid dust contrast")
    kinetic = list(mp.eigsy(op.kinetic, eigvals_only=True))
    return dict(
        delta=delta,
        rho=rho,
        lapse_relative=lapse_error,
        retained_relative=raw_error,
        minimum_kinetic=min(kinetic),
        negative_kinetic=sum(x < 0 for x in kinetic),
    )


def main():
    prior = json.loads(Path("retuned_scalar_evolution.json").read_text())
    if (prior["candidate"], prior["k"], prior["status"]) != (0, 10000, "completed_short_interval"):
        raise ValueError("Unexpected evolution fixture")
    k = prior["k"]
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    order = list(map(str, system.dynamic_fields))
    expected = ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"]
    if not algebraic or order != expected:
        raise ValueError("Unexpected common shift or dynamical fields")
    params, interaction, shift = retuned_fixture(system)
    if abs(shift - mp.mpf(prior["interaction_constant_shift"])) > mp.mpf("1e-42"):
        raise ValueError("Wrong interaction offset")
    bg = BackgroundHistory(
        system,
        params,
        k=k,
        end_time=prior["end"],
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
        interaction=interaction,
    )
    print("LAPSE_READY", len(system.dust_reconstruction.args), len(system.lapse_equation.args), flush=True)
    start = reconstruct(bg.operator(0), prior["initial_state"], k)
    end = bg.operator(bg.end_time)
    rows = []
    for count, history in zip((2, 4, 8), prior["histories"], strict=True):
        if history["steps"] != count:
            raise ValueError("Wrong step count")
        final = reconstruct(end, history["state"], k)
        delta = final["delta"] - start["delta"]
        volume = 3 * (mp.mpf(history["state"][0]) - mp.mpf(prior["initial_state"][0]))
        flux = mp.mpf(history["integrated_shift"])
        expected_change = mp.mpf(history["ordinary_contrast_change"])
        if abs(volume - mp.mpf(history["volume_change"])) + abs(flux - volume - expected_change) > mp.mpf("1e-40"):
            raise ValueError("Archived volume or dust continuity definition changed")
        error = abs(delta - expected_change)
        rows.append(
            dict(
                steps=count,
                final=final,
                lapse_change=delta,
                volume_change=volume,
                integrated_shift=flux,
                continuity_change=expected_change,
                absolute_difference=error,
            )
        )
        print("LAPSE_CHANGE", count, mp.nstr(delta, 18), mp.nstr(error, 8), flush=True)
    converged = rows[2]["absolute_difference"] < rows[1]["absolute_difference"] < rows[0]["absolute_difference"]
    report = dict(
        candidate=0,
        k=k,
        end=bg.end_time,
        fields=order,
        initial=start,
        endpoints=rows,
        dust_terms=len(system.dust_reconstruction.args),
        lapse_terms=len(system.lapse_equation.args),
        decreasing_error=converged,
        finest_within_1e_8=bool(rows[-1]["absolute_difference"] < mp.mpf("1e-8")),
        scope="Local retuned witness only. Both methods share the same evolved endpoint states.",
    )
    Path("retuned_lapse.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
