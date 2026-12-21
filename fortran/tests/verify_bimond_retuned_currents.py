"""Recover signed longitudinal dust currents on the four-interval scalar checkpoints."""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction


def check_close(left, right, tolerance):
    error = abs(left - right) / max(1, abs(left), abs(right))
    if not mp.isfinite(error) or error > mp.mpf(tolerance):
        raise ValueError(f"Inconsistent checkpoint reconstruction: {error}")


def sample(bg, time, state, reference):
    k = bg.k
    op = bg.operator(time / k)
    x = mp.matrix(state)
    n = len(bg.system.dynamic_fields)
    q, u = x[:n, :], x[n:, :]
    rec = op.reconstruct(q, k * u)
    assert [str(v) for v in bg.system.auxiliary_fields] == ["S"]
    shift = rec.raw_position[bg.system.auxiliary_indices[0]]
    delta = rec.dust_density_perturbation / op.background[bg.system.symbols["dust_density"]]
    twin = q[6] - 2 * q[3] - q[4]
    for val, name in ((delta, "delta"), (twin, "twin_proper"), (q[6] - 3 * q[0], "twin_count")):
        check_close(val, mp.mpf(reference[name]), "1e-35")
    # dz/dtau is the sine amplitude. In the original scalar coordinates
    # v_o=-S and v_t=-dD_twin/d(k*tau). Removing the ordinary volume
    # perturbation adds the same 3*d(zeta)/d(k*tau) to each current.
    vo, vt = -shift, -u[6]
    return dict(
        k_tau=time,
        ordinary_delta=delta,
        twin_delta=twin,
        ordinary_current=vo,
        twin_current=vt,
        ordinary_volume_current=vo + 3 * u[0],
        twin_volume_current=vt + 3 * u[0],
        twin_minus_ordinary_current=vt - vo,
        ordinary_number=delta + 3 * q[0],
        twin_number=q[6],
    )


def profile(bg, seed, initial, run):
    first = sample(bg, mp.mpf(0), seed, initial)
    rows = [first]
    previous_integral = mp.mpf(0)
    for saved in run["endpoints"]:
        row = sample(bg, mp.mpf(saved["k_tau"]), saved["state"], saved["dust"])
        prev = rows[-1]
        width = row["k_tau"] - prev["k_tau"]
        assert width == 1
        # Integrated ordinary flux is archived independently via Gauss quadrature.
        integral = mp.mpf(saved["continuity_change"]) + 3 * (mp.mpf(saved["state"][0]) - mp.mpf(seed[0]))
        ordinary_mean = -(integral - previous_integral) / width
        twin_mean = -(row["twin_number"] - prev["twin_number"]) / width
        closure = abs(ordinary_mean + (row["ordinary_number"] - prev["ordinary_number"]) / width)
        row.update(
            ordinary_interval_mean=ordinary_mean,
            twin_interval_mean=twin_mean,
            relative_interval_mean=twin_mean - ordinary_mean,
            ordinary_interval_closure=closure,
        )
        check_close(
            row["twin_volume_current"] - row["ordinary_volume_current"], row["twin_minus_ordinary_current"], "1e-65"
        )
        rows.append(row)
        previous_integral = integral
    return rows


def main():
    archived = json.loads(Path("retuned_growth.json").read_text())
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    order = list(map(str, system.dynamic_fields))
    assert algebraic and order == archived["fields"] == [
        "zeta",
        "phihat",
        "R_shift",
        "zetahat",
        "ellhat",
        "chi",
        "D_twin",
    ]
    params, interaction, shift = retuned_fixture(system)
    check_close(shift, mp.mpf(archived["interaction_constant_shift"]), "1e-42")
    results = []
    for m in archived["measurements"]:
        assert m["status"] == "integrated"
        k = m["k"]
        bg = BackgroundHistory(
            system,
            params,
            k=k,
            end_time=m["end"],
            degree=24,
            dps=80,
            background_tolerance="1e-52",
            on_shell_tolerance="1e-30",
            max_condition="1e40",
            interaction=interaction,
        )
        coarse, fine = (profile(bg, m["seed"], m["initial"], r) for r in m["runs"][-2:])
        assert [r["steps"] for r in m["runs"][-2:]] == [16, 32]
        for x, y in zip(coarse, fine, strict=True):
            for field in ("ordinary_volume_current", "twin_volume_current", "twin_minus_ordinary_current"):
                check_close(x[field], y[field], "2e-7")
        first, last = fine[0], fine[-1]
        results.append(
            dict(
                k=k,
                rows=fine,
                ordinary_delta_ratio=last["ordinary_delta"] / first["ordinary_delta"],
                twin_delta_ratio=last["twin_delta"] / first["twin_delta"],
                maximum_interval_closure=max(r["ordinary_interval_closure"] for r in fine[1:]),
            )
        )
    assert [r["k"] for r in results] == [10000, 100000, 1000000]
    Path("currents.json").write_text(json.dumps(serialized(results, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
