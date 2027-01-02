"""Regular modes and the first nonlinear lapse correction on the shared matter solution.

The only background source is pressureless matter of equal density
in both sectors. The regular relative solution excludes the singular
cosh(x)/x mode at x=0. Its normalization is free. A linear extrapolation
is not a finite-amplitude solution.
"""

from dataclasses import dataclass

import mpmath as mp


def _shape(x):
    """Return log(sinh(x)/x) and its x derivative, including near the origin."""
    if x < 1:
        z = (x / 2) ** 2
        # Remove the constant term before evaluating log1p for very small x.
        excess = x**2 / 6 * mp.hyper([1], [2, mp.mpf("2.5")], z)
        return mp.log1p(excess), x * mp.hyp0f1(mp.mpf("2.5"), z) / (3 * (1 + excess))
    tail = mp.exp(-2 * x)
    return x - mp.log(2 * x) + mp.log1p(-tail), 1 - 1 / x + 2 * tail / (1 - tail)


@dataclass(frozen=True)
class RegularMatterMode:
    """Instantaneous regular solution in units with c=1. Use the SharedDust clock."""

    a: mp.mpf
    h: mp.mpf
    k: mp.mpf
    mass: mp.mpf
    x: mp.mpf
    log_growth: mp.mpf
    slope: mp.mpf

    @classmethod
    def at(cls, model, a):
        if model.vacuum != 0:
            raise ValueError("The regular matter solution requires zero vacuum density")
        a = mp.mpf(a)
        _, h = model.background(a)
        x = 2 * model.k / (a * h)
        return cls(a, h, model.k, model.mass, x, *_shape(x))

    def state(self, mean_potential, number_difference):
        """Return the SharedDust state for amplitudes specified at this epoch."""
        psi, number = mp.mpf(mean_potential), mp.mpf(number_difference)
        if not (mp.isfinite(psi) and mp.isfinite(number)):
            raise ValueError("Require finite mode amplitudes")
        return psi, self.x * self.a * psi / 3, number, self.a * number * self.slope

    def log_gain_from(self, earlier):
        """Natural log of the relative count ratio along the same regular mode."""
        if self.k != earlier.k or self.mass != earlier.mass:
            raise ValueError("The wavenumber and background dust mass must agree")
        return self.log_growth - earlier.log_growth

    def crest_scales(self, a0):
        """Coefficients per unit absolute relative count at a cosine crest.

        The second coefficient compares one odd nonlinear term with the
        explicit linear dust source in the relative lapse equation. It
        is neither a bound on the solution error nor a convergence test.
        """
        a0 = mp.mpf(a0)
        if not mp.isfinite(a0) or a0 <= 0:
            raise ValueError("Require positive finite a0 in inverse time units")
        rate = self.k * self.slope / self.a
        # The local variation involves both the expansion and the spatial curvature of D.
        response = 4 * self.h * rate + (self.k / self.a) ** 2
        return rate / a0, rate * response / (12 * a0 * self.h**2)

    def log_initial_ceiling(self, earlier, a0, ratio):
        """Log initial |D| giving the specified leading lapse ratio at this epoch."""
        ratio = mp.mpf(ratio)
        if self.a < earlier.a or not mp.isfinite(ratio) or not 0 < ratio <= 1:
            raise ValueError("Require a forward interval and a ratio in (0,1]")
        _, coefficient = self.crest_scales(a0)
        return mp.log(ratio / coefficient) - self.log_gain_from(earlier)
