"""Analytic real and conjugate growth controls for the seven-field modal analysis."""

from types import SimpleNamespace

import mpmath as mp

from verify_bimond_fixed_spectrum import quiet_subspace, spectrum


def control(oscillatory):
    names = ("zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin")
    system = SimpleNamespace(dynamic_fields=names, auxiliary_indices=(1,), fields=("zeta", "S", *names[1:]))
    k = 10
    # No shift. A unit zeta displacement has zero initial rates in both sectors.
    # zeta'' = zeta gives roots +/-1 or zeta'' = 2*zeta' - 2*zeta gives 1 +/- i.
    op = SimpleNamespace(
        kinetic=mp.eye(7),
        kinetic_inverse=mp.eye(7),
        auxiliary_inverse=mp.eye(1),
        stiffness=mp.diag([2 if oscillatory else -1, 4, 9, 16, 25, 36, 49]) * k**2,
        damping=mp.diag([-2 if oscillatory else 0, 0, 0, 0, 0, 0, 0]) * k,
        blocks={"C": mp.zeros(7, 1), "E": mp.zeros(7, 1), "Ay": mp.eye(1)},
        system=system,
    )
    rows, projector = quiet_subspace(op, k)
    assert mp.norm(rows * mp.eye(14)[:, 0]) == 0
    assert mp.norm(projector[:, 0] - mp.eye(14)[:, 0]) == 0
    data = spectrum(op, k, currents=True, excitation=True)
    found = 0
    for (real, imag, _), proj in zip(data["modes"], data["projections"], strict=True):
        if real < mp.mpf("0.5"):
            assert "excitation" not in proj
            continue
        found += 1
        assert mp.almosteq(real, 1) and mp.almosteq(abs(imag), int(oscillatory))
        assert mp.almosteq(proj["ordinary_density_rate"], 3)
        assert mp.almosteq(proj["twin_count_rate"], 3)
        assert mp.almosteq(proj["twin_proper_rate"], 0)
        test = proj["excitation"]
        expected = mp.sqrt(mp.mpf(2) / 3 if oscillatory else mp.mpf(1) / 2)
        assert abs(test["restricted_norm"] - expected) < mp.mpf("1e-40")
        assert abs(abs(test["initial_state"][0]) - 1) < mp.mpf("1e-40")
    assert found == 1 + int(oscillatory)


if __name__ == "__main__":
    with mp.workdps(80):
        for flag in (False, True):
            control(flag)
    print("BIMOND_EXCITATION_CONTROLS_PASS")
