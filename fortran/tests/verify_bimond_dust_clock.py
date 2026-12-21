"""Compare the proper-density clocks of both dust sectors and ordinary radiation at the initial trial epoch."""

import json
from decimal import Decimal, localcontext
from pathlib import Path


def measure(params: dict, currents: dict, growth: dict) -> dict:
    """All logarithmic expansion rates use the ordinary dust coordinate time."""
    k = currents["k"]
    initial = currents["rows"][0]
    if growth["k"] != k or Decimal(initial["k_tau"]) != 0 or growth["status"] != "integrated":
        raise ValueError("Mismatched wavenumber or initial epoch")
    ordinary_rate = Decimal(params["U"])
    twin_rate = Decimal(params["V"])
    ordinary = Decimal(initial["ordinary_delta"])
    twin = Decimal(initial["twin_delta"])
    if not all(x.is_finite() and x != 0 for x in (ordinary_rate, twin_rate, ordinary, twin)):
        raise ValueError("The two density clocks require finite nonzero rates and contrasts")
    seed = [Decimal(x) for x in growth["seed"]]
    # The count includes the perturbed volume in its own metric.
    independently_reconstructed = (
        Decimal(initial["ordinary_number"]) - 3 * seed[0],
        seed[6] - 2 * seed[3] - seed[4],
    )
    for recorded, recovered in zip((ordinary, twin), independently_reconstructed, strict=True):
        if abs(recorded - recovered) > Decimal("1e-40") * max(1, abs(recorded)):
            raise ValueError("Proper density contrast disagrees with the count and metric perturbation")
    ratio = twin_rate / ordinary_rate
    difference = twin - ratio * ordinary
    # In dust time phi=0. The radiation scalar has rho_r proportional to chi_dot_total**4.
    # Archived rate components are d/d(k*tau), whereas radiation_rate is d(chi_background)/d(tau).
    radiation_rate = Decimal(params["radiation_rate"])
    if radiation_rate <= 0 or len(seed) != 14:
        raise ValueError("Invalid scalar seed or background radiation rate")
    radiation = 4 * k * seed[7 + 5] / radiation_rate
    radiation_common = Decimal(4) * ordinary / 3
    radiation_difference = radiation - radiation_common
    # Under the same infinitesimal time shift T, delta_i acquires 3 H_i T.
    for shift in (Decimal("-0.37"), Decimal("0.13")):
        shifted = (twin + 3 * twin_rate * shift) - ratio * (ordinary + 3 * ordinary_rate * shift)
        if abs(shifted - difference) > Decimal("1e-65") * max(1, abs(difference)):
            raise ValueError("Common coordinate-time shift changed the relative density perturbation")
        radiation_shifted = (
            radiation + 4 * ordinary_rate * shift - Decimal(4) / 3 * (ordinary + 3 * ordinary_rate * shift)
        )
        if abs(radiation_shifted - radiation_difference) > Decimal("1e-65") * max(1, abs(radiation_difference)):
            raise ValueError("Common coordinate-time shift changed the radiation relative density")
    return {
        "k": k,
        "radiation_delta": str(radiation),
        "radiation_delta_for_common_clock": str(radiation_common),
        "radiation_minus_common_clock": str(radiation_difference),
        "radiation_over_common_clock_in_ordinary_dust_gauge": str(radiation / radiation_common),
        "U": str(ordinary_rate),
        "V": str(twin_rate),
        "ordinary_delta": str(ordinary),
        "twin_delta": str(twin),
        "twin_delta_for_common_clock": str(ratio * ordinary),
        "twin_minus_common_clock": str(difference),
        "twin_over_common_clock_in_ordinary_dust_gauge": str(twin / (ratio * ordinary)),
    }


def main() -> None:
    params = json.loads(Path("case_00.json").read_text())["parameters"]
    currents = json.loads(Path("currents.json").read_text())
    growth = json.loads(Path("retuned_growth.json").read_text())
    if growth["fields"] != ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"]:
        raise ValueError("Unexpected reduced scalar coordinate order")
    with localcontext() as context:
        context.prec = 75
        rows = [measure(params, row, run) for row, run in zip(currents, growth["measurements"], strict=True)]
    if [row["k"] for row in rows] != [10000, 100000, 1000000]:
        raise ValueError("Unexpected set of local scalar modes")
    print(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
