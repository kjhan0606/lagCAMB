"""Local spherical BIMOND inverse problem with nonnegative enclosed twin mass.

Use a common radius unit, acceleration in a0, and masses in a0 R_unit^2/G.
Regular central flux and zero external field are required. No cosmological
background, disc or perturbation calculation is implied.
"""
from dataclasses import dataclass

import mpmath as mp


@dataclass(frozen=True)
class ShellFit:
    feasible: bool
    enclosed: tuple
    conflict: tuple[int, int] | None


def mimic_mass(radius, baryon_mass):
    """Positive-EH twin mass needed for the no-twin simple-nu ordinary force."""
    r, m = mp.mpf(radius), mp.mpf(baryon_mass)
    if not mp.isfinite(r) or not mp.isfinite(m) or r <= 0 or m < 0:
        raise ValueError("Require positive radius and nonnegative baryon mass")
    return m * mp.sqrt(m / (m + 4 * r**2))


def shell_fit(radii, baryons, lower, upper, *, positive_eh: bool) -> ShellFit:
    """Test independent signed ordinary acceleration intervals at ordered radii.

    The smallest allowed enclosed twin mass propagates outwards. An empty
    interval has a same-index conflict. Otherwise a conflict gives the
    tightest preceding lower bound and the incompatible upper bound.
    For near-contact intervals, resolve mass cancellation with a forward
    acceleration check to 16 working-precision epsilons. Repeat at higher
    precision before interpreting numerical boundary cases.
    """
    if type(positive_eh) is not bool:
        raise TypeError("Select an EH branch explicitly")
    rows = [tuple(map(mp.mpf, row)) for row in zip(radii, baryons, lower, upper, strict=True)]
    prev_r = prev_m = mp.mpf(0)
    if not rows:
        raise ValueError("Empty shell sequence")
    for r, mass, lo, hi in rows:
        if not all(map(mp.isfinite, (r, mass, lo, hi))) or r <= prev_r or mass < prev_m or hi < lo:
            raise ValueError("Invalid radii, enclosed baryon masses or acceleration interval")
        prev_r, prev_m = r, mass

    cap = 2 if positive_eh else 1
    current, owner = mp.mpf(0), 0
    result = []
    for i, (r, mass, lo, hi) in enumerate(rows):
        # e is the signed ordinary acceleration excess. The force decreases
        # strictly with twin mass. The asymptotes are open for finite masses.
        left, right = lo - mass / r**2, hi - mass / r**2
        if left >= cap or right <= -cap:
            return ShellFit(False, (), (i, i))

        def inverse(e):
            return mass - r**2 * e * abs(e) / (1 - abs(e) / cap)

        minimum = max(mp.mpf(0), inverse(right)) if right < cap else mp.mpf(0)
        maximum = inverse(left) if left > -cap else mp.inf
        if current > maximum or current < minimum:
            # At a common boundary inversion may subtract nearly equal masses.
            delta = (mass - current) / r**2
            excess = 2 * mp.sign(delta) * cap / (1 + mp.sqrt(1 + 4 * cap**2 / abs(delta))) if delta else 0
            tol = 16 * mp.eps * max(abs(mass / r**2), abs(excess))
            if left - tol <= excess <= right + tol:
                result.append(current)
                continue
        if maximum < minimum:
            return ShellFit(False, (), (i, i))
        if minimum > current:
            current, owner = minimum, i
        if current > maximum:
            return ShellFit(False, (), (owner, i))
        result.append(current)
    return ShellFit(True, tuple(result), None)


def empirical_twin_fraction(x, scale_ratio, *, positive_eh: bool):
    """Twin/baryon enclosed mass ratio for exact matching to the exponential RAR.

    x = g_bar/a0 and scale_ratio = g_dagger/a0. Return None if even a
    vanishing twin mass supplies insufficient ordinary acceleration.
    An allowed value at one radius does not establish shell positivity.
    """
    if type(positive_eh) is not bool:
        raise TypeError("Select an EH branch explicitly")
    x, ratio = mp.mpf(x), mp.mpf(scale_ratio)
    if not all(mp.isfinite(v) and v > 0 for v in (x, ratio)):
        raise ValueError("Expected positive finite acceleration and scale ratio")
    cap = 2 if positive_eh else 1
    t = mp.sqrt(x / ratio)
    # At matched scales the simple branch cancels through first order in t.
    # Retain the quadratic term when the working precision cannot resolve 1+x.
    with mp.extraprec(24 + max(0, -2 * mp.mag(t))):
        a = (mp.sinh(t / 2) / (t / 2)) ** 2
        excess = mp.exp(t) * (a - ratio / cap) - ratio * (1 - mp.mpf(1) / cap)
        if excess < 0:
            return None
        fraction = excess / (ratio + excess)
    return +fraction
