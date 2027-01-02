"""Linear relative mode of two equal pressureless BIMOND sectors with a shared vacuum.

All rates use the SharedDust convention. This early branch ends before the
relative lapse response changes sign. No radiation or primordial normalization.
"""

import math
from dataclasses import dataclass

import mpmath as mp
from scipy.integrate import solve_ivp

if __package__:
    from .bimond_dust_growth import _shape
else:
    from bimond_dust_growth import _shape


@dataclass(frozen=True)
class EarlyGrowth:
    """Log count gain and the signed momentum per unit relative count at each endpoint."""

    log_gain: float
    initial_w_over_d: float
    final_w_over_d: float


def early_growth(model, start, end) -> EarlyGrowth:
    """Propagate the regular difference mode without forming exponentially large counts.

    Use t=log(a/start), x=2k sqrt(3a/mass), u=vacuum/rho, and r=W/(aD).
    In these coordinates D cancels from the equation for r. During the
    initial integration select the regular branch at u <= 1e-20 with the
    analytic matter solution. Reset log D at start to avoid cancellation.
    """
    start, end = mp.mpf(start), mp.mpf(end)
    model.check_interval(start, end)
    if end < start or model.vacuum * end**3 >= model.mass / 4:
        raise ValueError("Require a forward interval with vacuum/rho below 1/4")
    span = float(mp.log1p((end - start) / start))
    x = float(2 * model.k * mp.sqrt(3 * start / model.mass))
    u = float(model.vacuum * start**3 / model.mass)
    if not (0 < x < math.inf and 0 <= span < 200 and u >= 0) or (model.vacuum and not u):
        raise ValueError("Interval outside floating point range")
    first = min(0.0, (math.log(1e-20) - math.log(u)) / 3) if u else 0.0
    seed = float(_shape(mp.mpf(x) * mp.exp(first / 2))[1])

    def rhs(t, values):
        r = values[0]
        ratio = u * math.exp(3 * t)
        z = 4 * ratio - 1
        lapse = 2 * z / (z * z - 3)
        mobility = (2 * ratio - 1) / (2 * ratio + 1)
        scale = 0.5 * x * math.exp(t / 2) / math.sqrt(1 + ratio)
        return scale * (lapse + mobility * r * r) - r, -scale * mobility * r

    def advance(lo, hi, r):
        if hi == lo:
            return r, 0.0
        result = solve_ivp(rhs, (lo, hi), (r, 0.0), method="Radau", rtol=2e-11, atol=(1e-14, 1e-14))
        if not result.success:
            raise ArithmeticError(result.message)
        slope, gain = map(float, result.y[:, -1])
        if not (0 < slope < math.inf and 0 < gain < math.inf):
            raise ArithmeticError("The regular growing solution left its domain")
        return slope, gain

    initial, _ = advance(first, 0.0, seed)
    final, gain = advance(0.0, span, initial)
    return EarlyGrowth(gain, float(start * initial), float(end * final))
