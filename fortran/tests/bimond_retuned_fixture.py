"""Reconstruct the separately retuned candidate-0 BIMOND background."""

import json
from pathlib import Path

import mpmath as mp
from bimond_history import SignedRationalInteraction


def retuned_fixture(system):
    params = json.loads(Path("case_00.json").read_text())["parameters"]
    archived = json.loads(Path("retuned_background.json").read_text())["records"][0]
    if archived["status"] != "local_scalar_operator_evaluated":
        raise ValueError("Retuned background is not an admitted local candidate")
    sy = system.symbols
    values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
    if values[sy["a"]] != 1:
        raise ValueError("Equal coordinate mass reconstruction assumes a=1")
    s, q = values[sy["trace_centre"]], values[sy["sq_centre"]]
    hs, hq, hm = (values[sy[name]] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
    shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
    if abs(shift - mp.mpf(archived["shift"])) > mp.mpf("1e-42"):
        raise ValueError("Retuned interaction constant disagrees with the archived result")
    interaction = SignedRationalInteraction(m0=mp.nstr(shift, 75))
    z = system._evaluate("retuned_fixture_z", system.z, values)
    values.update(
        zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), interaction.jet(z), strict=True)
    )
    values[sy["dust_density"]] = values[sy["twin_mass"]] = mp.mpf(0)
    energy0 = system._evaluate("retuned_fixture_energy", system.energy, values)
    density = -energy0 / (1 + values[sy["X"]])
    if density <= 0 or abs(density - mp.mpf(archived["refitted_equal_coordinate_density"])) > mp.mpf("1e-42"):
        raise ValueError("Could not reconstruct the retuned positive dust density")
    params["dust_density"] = params["twin_mass"] = mp.nstr(density, 75)
    return params, interaction, shift
