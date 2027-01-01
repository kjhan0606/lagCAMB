"""Scalar dust response for the bare positive-EH BIMOND interaction on a shared flat FLRW solution.

Use identical positive dust densities in the two sectors, M'(0)=1/2,
a constant mixed-volume term a0^2 M(0)=-2 Lambda and no other invariants.
All density parameters here include 8 pi G. Units have c=1. Scalar
amplitudes multiply cos(kz), shifts and velocities multiply sin(kz).
The common metric uses Newtonian gauge. Rates use ordinary proper time.

The four inputs are the mean lapse perturbation, mean canonical momentum
per unit mass, difference in coordinate number contrast and difference
in canonical momentum per unit mass (ordinary minus twin). This local
linear operator does not choose a primordial mode or implement radiation.
"""

from dataclasses import dataclass

import mpmath as mp


def _response(a, h, rho, vacuum, k, psi, momentum, number, relative_momentum):
    """Algebra shared with the exact field-equation check. Domains are checked by SharedDust."""
    z = 4 * vacuum - rho
    determinant = z**2 - 3 * rho**2
    lapse = 2 * rho * z * number / determinant
    volume = -6 * rho**2 * number / determinant
    mobility = (2 * vacuum - rho) / (2 * vacuum + rho)
    relative_velocity = mobility * relative_momentum / a**2
    relative_shift = 2 * rho * relative_momentum / ((2 * vacuum + rho) * a**2)
    psi_dot = rho * momentum / (2 * k) - h * psi
    velocity = momentum / a**2
    mean_number = -2 * k**2 * psi / (rho * a**2) - 3 * h * momentum / k - 3 * psi
    fields = {}
    for name, sign in (("ordinary", 1), ("twin", -1)):
        phi = psi + sign * lapse / 2
        spatial = -psi + sign * volume / 6
        count = mean_number + sign * number / 2
        fields[name] = {
            "phi": phi,
            "zeta": spatial,
            "ell": spatial,
            "shift": sign * relative_shift / 2,
            "coordinate_number": count,
            "proper_density_contrast": count - 3 * spatial,
            "coordinate_velocity": velocity + sign * relative_velocity / 2,
        }
    return (psi_dot, k * psi, -k * relative_velocity, k * lapse), fields


@dataclass(frozen=True)
class SharedDust:
    """Expanding dust solution with mass rho*a^3 per sector and a nonnegative vacuum density."""

    mass: mp.mpf
    vacuum: mp.mpf
    k: mp.mpf

    def __post_init__(self):
        for name in ("mass", "vacuum", "k"):
            value = mp.mpf(getattr(self, name))
            if not mp.isfinite(value) or value < 0 or (name != "vacuum" and not value):
                raise ValueError("Require positive mass and comoving k, and nonnegative vacuum density")
            object.__setattr__(self, name, value)

    def background(self, a):
        """Return (rho,H) at a regular scale factor. A vanishing mobility is allowed."""
        a = mp.mpf(a)
        if not mp.isfinite(a) or a <= 0:
            raise ValueError("Expected a positive scale factor")
        rho = self.mass / a**3
        z = 4 * self.vacuum - rho
        if abs(z**2 - 3 * rho**2) <= 64 * mp.eps * (z**2 + 3 * rho**2):
            raise ValueError("Singular relative lapse and volume constraints")
        return rho, mp.sqrt((rho + self.vacuum) / 3)

    def check_interval(self, start, end):
        """Reject any proposed integration step through a constraint singularity."""
        start, end = mp.mpf(start), mp.mpf(end)
        self.background(start)
        self.background(end)
        if self.vacuum:
            crossing = mp.root(self.mass * (1 + mp.sqrt(3)) / (4 * self.vacuum), 3)
            if min(start, end) <= crossing <= max(start, end):
                raise ValueError("Step crosses the relative constraint singularity")

    def evaluate(self, a, state):
        """Return four proper-time rates and both sets of reconstructed Fourier amplitudes."""
        a = mp.mpf(a)
        rho, h = self.background(a)
        values = tuple(map(mp.mpf, state))
        if len(values) != 4 or not all(map(mp.isfinite, values)):
            raise ValueError("Expected four finite scalar amplitudes")
        return _response(a, h, rho, self.vacuum, self.k, *values)
