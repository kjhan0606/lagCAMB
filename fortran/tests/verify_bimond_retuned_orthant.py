"""Classify nonnegative two-dust energy solutions at fixed retuned geometry.

This is an energy-constraint screen. It does not solve the remaining field
constraints or certify a physically viable background.
"""

import json
from decimal import Decimal, localcontext
from pathlib import Path

with localcontext() as context:
    context.prec = 70
    prior = json.loads(Path("retuned_background.json").read_text())
    records = []
    if len(prior["records"]) != 2 or {item["candidate"] for item in prior["records"]} != {0, 1}:
        raise ValueError("Expected the two distinct previously screened candidates")
    for item in prior["records"]:
        candidate = item["candidate"]
        params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
        scale, lapse = (Decimal(params[key]) for key in ("a", "X"))
        slope = Decimal(item["energy_density_slope"])
        equal_density = Decimal(item["refitted_equal_coordinate_density"])
        energy_residual = Decimal(item["refitted_energy"])
        if not all(value.is_finite() for value in (scale, lapse, slope, equal_density, energy_residual)):
            raise ValueError("Candidate energy inputs must be finite")
        if scale != 1 or lapse <= 0:
            raise ValueError("The archived equal-coordinate-density fixture requires a=1 and positive lapse")
        expected_slope = 1 + lapse
        if abs(slope - expected_slope) > Decimal("1e-42") * max(1, abs(expected_slope)):
            raise ValueError("Equal-sector energy slope does not match a=1 and positive lapse")
        # The background Hamiltonian contains +a^3 rho and +X m_twin.
        # Eliminating equal-sector density gives the remaining energy E0.
        nondust_energy = energy_residual - slope * equal_density
        sign_guard = Decimal("1e-35") * max(1, abs(nondust_energy))
        if nondust_energy > sign_guard:
            feasibility = "no_nonnegative_dust_pair"
        elif nondust_energy < -sign_guard:
            feasibility = "energy_constraint_allows_positive_dust_pairs"
        else:
            feasibility = "energy_feasibility_unresolved_near_zero"
        records.append(
            dict(
                candidate=candidate,
                nondust_energy=str(nondust_energy),
                ordinary_density_coefficient=str(scale**3),
                twin_mass_coefficient=str(lapse),
                equal_sector_density=str(equal_density),
                source_energy_residual=str(energy_residual),
                sign_guard=str(sign_guard),
                energy_only_feasibility=feasibility,
                prior_full_constraint_status=item["status"],
            )
        )
    result = dict(
        records=records,
        scope="Fixed archived geometry, lapse and rates after a hypothetical M0 retuning. "
        "Energy-only nonnegative dust feasibility; no tadpole, perturbation or time-evolution verdict.",
    )
    Path("retuned_orthant.json").write_text(json.dumps(result, indent=2) + "\n")
