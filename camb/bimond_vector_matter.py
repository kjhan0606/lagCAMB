"""Transverse dust coupling for local BIMOND vector diagnostics.

The fields are one transverse Lagrangian displacement and the contravariant
metric shift in the same sector. The mass is the conserved comoving rest
mass, including the gravitational action's 8*pi*G normalization. This is a
quadratic pressureless-dust contribution, not a Boltzmann hierarchy or a
complete physical vector-mode reduction.
"""

import sympy as sp


def transverse_dust_action(mass, scale, lapse, shift, displacement_rate):
    """Return the coefficient of the quadratic transverse particle action.

    Coordinates use a spatially flat FLRW metric with g_0x = scale**2 *
    shift and g_00 = -lapse**2 + scale**2 * shift**2. The dust displacement
    is in x and depends only on time and the longitudinal coordinate z.
    Its Jacobian is one, so mass is constant per comoving label volume.
    """
    return sp.Rational(1, 2) * mass * scale**2 / lapse * (displacement_rate + shift) ** 2
