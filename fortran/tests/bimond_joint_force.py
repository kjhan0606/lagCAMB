"""Measure independent two-sector force responses hidden from archived material and metric rows."""

import csv
import json
import sys
from pathlib import Path

import mpmath as mp
from bimond_chart_step import stack
from bimond_current_memory import normalized_matrix
from bimond_fixed_radiation import currents, row


def project_pair(measurements, force):
    """Resolve the individual force outputs on the null space of normalized observations."""
    if force.rows != 2 or force.cols != measurements.cols:
        raise ValueError("Expected ordinary and twin force rows on the input basis")
    scale = mp.norm(force)
    if not scale:
        raise ValueError("The supplied force operator vanishes")
    mix, values, right = mp.svd_r(measurements)
    cutoff = mp.mpf("1e-20") * values[0]
    if any(cutoff * mp.mpf("1e-4") < s < cutoff for s in values):
        raise ValueError("Unresolved rank in the measured inputs")
    input_rank = sum(s >= cutoff for s in values)
    span = right[:input_rank, :]
    hidden = (force - force * span.T * span) / scale
    left, singular, witness = mp.svd_r(hidden)
    frobenius_check = mp.sqrt(mp.fsum(s**2 for s in singular))
    if abs(frobenius_check - mp.norm(hidden)) > mp.mpf("1e-55"):
        raise ValueError("Residual force norm and singular values disagree")
    leakage = mp.mpf(0)
    for j, strength in enumerate(singular):
        if strength < mp.mpf("1e-12"):
            continue
        unit = witness[j, :].T
        leakage = max(leakage, mp.norm(measurements * unit))
        if (
            leakage > mp.mpf("1e-30")
            or abs(mp.norm(unit) - 1) > mp.mpf("1e-55")
            or mp.norm(force * unit / scale - strength * left[:, j]) > mp.mpf("1e-40")
        ):
            raise ValueError("A hidden direction does not reproduce the force response")
    sensitivity = {}
    for name, rank in (("full", input_rank), ("truncated", sum(s >= mp.mpf("1e-8") * values[0] for s in values))):
        resolved = right[:rank, :]
        target = force * resolved.T / scale
        inverse = mp.diag([1 / values[i] for i in range(rank)])
        coefficients = target * inverse * mix[:, :rank].T
        fit = coefficients * measurements
        projection = target * resolved
        if mp.norm(fit - projection) > mp.mpf("1e-40"):
            raise ValueError("Dual reconstruction does not recover the resolved force projection")
        sensitivity.update(
            {
                f"{name}_fit_rank": rank,
                f"{name}_fit_relative_residual": mp.norm(force / scale - fit),
                f"{name}_fit_l2_gain": max(mp.svd_r(coefficients, compute_uv=False)),
                f"{name}_fit_minimum_sv": values[rank - 1],
            }
        )

    total = force[0, :] + force[1, :]
    relative = force[0, :] - force[1, :]

    def fraction(r):
        return mp.norm(r - r * span.T * span) / mp.norm(r) if mp.norm(r) else mp.mpf(0)

    return dict(
        input_rank=input_rank,
        force_rank_1e_5=sum(s >= mp.mpf("1e-5") for s in singular),
        force_rank_1e_8=sum(s >= mp.mpf("1e-8") for s in singular),
        force_rank_1e_12=sum(s >= mp.mpf("1e-12") for s in singular),
        first_hidden_relative=singular[0],
        second_hidden_relative=singular[1],
        hidden_relative_frobenius=frobenius_check,
        sum_hidden_fraction=fraction(total),
        relative_hidden_fraction=fraction(relative),
        witness_leakage=leakage,
        **sensitivity,
    )


def audit(report, checked, prior):
    records = []
    basis = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    if (
        report["basis"] != basis + [f"{name}_dot" for name in basis]
        or report["physical_transfer_functions"]
        or report["primordial_initial_modes"]
    ):
        raise ValueError("Expected the twelve-column diagnostic basis")
    for case in report["cases"]:
        samples = case["samples"]
        initial = samples[0]["ordinary_volume_chart"]
        exact = [mp.eye(12)[i, :] for i in (4, 10)]
        exact += [row(initial[key]) for key in ("proper_minus_count_difference", "proper_minus_count_difference_rate")]
        for epoch, (previous, sample) in enumerate(zip(samples[:-1], samples[1:], strict=True), 1):
            k, branch = report["k"], case["branch"]
            native = checked[branch, epoch]["rational_controls"][str(k)]
            if native["status"] != "evaluated":
                raise ValueError("Native endpoint did not pass its paired force check")
            f = sample["mesh_acceleration"]
            force = stack([row(f[key]) for key in ("ordinary", "twin")])
            current = currents(sample)
            chart = sample["ordinary_volume_chart"]
            density = [row(sample[key]) for key in ("ordinary_delta", "twin_delta")]
            volume_rate = [row(chart["proper_minus_count_difference_rate"])]
            twin_lapse = [row(f["twin_lapse"])]
            past_drifts = currents(previous)[2:]
            metric = density + volume_rate + twin_lapse
            for label, extra in (
                ("currents", []),
                ("plus_proper_densities", density),
                ("plus_relative_volume_rate", density + volume_rate),
                ("plus_twin_lapse", metric),
                ("plus_previous_drifts", past_drifts),
                ("plus_metric_and_previous_drifts", metric + past_drifts),
            ):
                result = project_pair(normalized_matrix(exact + current + extra), force)
                if label == "currents":
                    previous_sum = native["tests"]["fixed_initial_radiation_and_volume"]["fraction"]
                elif label == "plus_previous_drifts":
                    previous_sum = prior[k, branch, epoch]
                else:
                    previous_sum = None
                if previous_sum is not None and abs(result["sum_hidden_fraction"] - mp.mpf(previous_sum)) > mp.mpf(
                    "1e-15"
                ):
                    raise ValueError("Summed acceleration differs from the established single-output audit")
                records.append(dict(k=k, branch=branch, epoch=epoch, tau=sample["tau"], data=label, **result))
    return records


def main(source, memory):
    replay = json.loads((source / "two_scales.json").read_text())
    if replay["endpoint_status"] != "matched":
        raise ValueError("The native replay must pass at both wavenumbers")
    checked = {(r["branch"], r["epoch"]): r for r in replay["density_closure"]}
    with memory.open(newline="") as stream:
        prior = {
            (int(r["k"]), int(r["branch"]), int(r["epoch"])): r["relative_residual"]
            for r in csv.DictReader(stream)
            if r["data"] == "add_prior_drifts" and mp.mpf(r["cutoff"]) == mp.mpf("1e-20")
        }
    results = []
    with mp.workdps(70):
        for name, k in (("coupled_k5.json", 5), ("coupled.json", 10)):
            report = json.loads((source / name).read_text())
            if report["k"] != k:
                raise ValueError("Unexpected diagnostic wavenumber")
            results.extend(audit(report, checked, prior))
    if len(results) != 48:
        raise ValueError("Incomplete joint force diagnostic")
    with Path("joint_force.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(results[0]), lineterminator="\n")
        writer.writeheader()
        for result in results:
            writer.writerow({key: mp.nstr(val, 20) if isinstance(val, mp.mpf) else val for key, val in result.items()})


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
