"""Periodic scalar plane response of the positive-EH, combined-argument BIMOND action.

The two metrics take their local FLRW values. Their connections include the
background rates and finite first spatial derivatives of the eight scalar
fields in bimond_symbolic. This is a frozen, short-wavelength calculation.
There are no perturbation time derivatives, matter equations or transfer
functions in this solver.
"""

from dataclasses import dataclass

import numpy as np


def _connection(scale, lapse, expansion, lapse_rate, offset):
    """Coefficients of Gamma in (1, phi_z, S_z, zeta_z, ell_z, phihat_z, T_z, zetahat_z, ellhat_z)."""
    c = np.zeros((9, 4, 4, 4))
    ratio = (scale / lapse) ** 2
    c[0, 0, 0, 0] = lapse_rate
    for i in (1, 2, 3):
        c[0, 0, i, i] = ratio * expansion
        c[0, i, 0, i] = c[0, i, i, 0] = expansion
    c[offset, 0, 0, 3] = c[offset, 0, 3, 0] = 1
    c[offset, 3, 0, 0] = 1 / ratio
    c[offset + 1, 0, 3, 3] = -ratio
    for i in (1, 2):
        c[offset + 2, i, i, 3] = c[offset + 2, i, 3, i] = 1
        c[offset + 2, 3, i, i] = -1
    c[offset + 3, 3, 3, 3] = 1
    return c


def _invariants(c, scale, lapse):
    """Return symmetric forms for Upsilon, S3 and Sq using diagonal background metrics."""
    g = np.array([-(lapse**2)] + [scale**2] * 3)
    inv = 1 / g
    upper = np.einsum("pamm,m->pa", c, inv)
    lower = np.einsum("pmma->pa", c)
    s1 = np.einsum("paml,qlma,m->pq", c, c, inv)
    s2 = upper @ lower.T
    s3 = (upper * g) @ upper.T
    s4 = (lower * inv) @ lower.T
    s5 = np.einsum("pamn,qamn,a,m,n->pq", c, c, g, inv, inv)
    forms = np.stack([s1 - s2, s3, (3 * s1 - 2 * s2 - s3 - s4 + s5) / 2])
    return (forms + forms.transpose(0, 2, 1)) / 2


def _periodic_inverse(tangents):
    """Check both the local inverses and the response of the mean gradient to a constant flux."""
    try:
        inverse = np.linalg.inv(tangents)
        mean = inverse.mean(axis=0)
        # An indefinite response can cancel between phases even if every
        # local inverse has the same inertia and a small condition number.
        scale = np.linalg.norm(inverse, axis=(1, 2)).mean()
        smallest = np.linalg.svd(mean, compute_uv=False)[-1]
        if not np.isfinite(scale) or not smallest > 1e-11 * scale:
            raise ArithmeticError("Periodic mean-gradient response is unresolved")
        return inverse, np.linalg.inv(mean)
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("Could not invert periodic flux response") from exc


@dataclass(frozen=True)
class PlaneSolution:
    gradients: np.ndarray
    flux_offset: np.ndarray
    argument: np.ndarray
    residual: float
    min_singular: float
    iterations: int


class FrozenPlane:
    """Static derivative action with alpha=beta=1 and M'(Z)=2/(4+sqrt(abs(Z)))."""

    def __init__(self, parameters):
        p = {key: float(value) for key, value in parameters.items()}
        a, b, x, a0 = (p[key] for key in ("a", "b", "X", "a0bar"))
        if not np.isfinite(list(p.values())).all() or min(a, b, x, a0) <= 0 or p["alpha"] != 1 or p["beta"] != 1:
            raise ValueError("Require finite parameters, positive metric scales and alpha=beta=1")
        g = _connection(a, 1, p["U"], 0, 1)
        twin = _connection(b, x, p["V"], p["W"], 5)
        self.eh = a**3 * _invariants(g, a, 1)[0] + x * b**3 * _invariants(twin, b, x)[0]
        forms = _invariants(g - twin, a, 1) / a0**2
        forms[0] = -forms[0] / 2 + p["trace_weight"] * forms[1] + p["sq_weight"] * forms[2]
        self.forms = forms
        self.volume = a0**2 * np.sqrt(x) * (a * b) ** 1.5
        self.centres = np.array([p["trace_centre"], p["sq_centre"]])
        mixed = p["mixed_curvature"]
        self.curvature = np.array([[p["trace_curvature"], mixed], [mixed, p["sq_curvature"]]])
        self.source = np.zeros((8, 2))
        self.source[0, 0], self.source[4, 1] = -1, -x
        self.acceleration_factors = -np.array([1 / a**2, (x / b) ** 2])
        self.nulls = np.zeros((8, 2))
        self.nulls[[3, 7], 0] = 1
        self.nulls[[1, 5], 1] = -self.acceleration_factors
        # Use orthonormal representatives for the two common gauge freedoms.
        self.basis = np.linalg.qr(self.nulls, mode="complete")[0][:, 2:]
        self.base_flux = self._flux(np.zeros((1, 8)), False)[0][0]

    def _flux(self, gradients, tangent):
        v = np.column_stack((np.ones(len(gradients)), gradients))
        values = np.einsum("ni,aij,nj->na", v, self.forms, v)
        derivatives = 2 * np.einsum("aij,nj->nai", self.forms[:, 1:], v)
        z = values[:, 0]
        root = np.sqrt(np.abs(z))
        weights = np.empty_like(values)
        weights[:, 0] = 2 / (4 + root)
        weights[:, 1:] = (values[:, 1:] - self.centres) @ self.curvature
        flux = v @ self.eh[:, 1:] + self.volume * np.einsum("na,nai->ni", weights, derivatives)
        if not tangent:
            return flux, z, None
        if np.any(root == 0):
            raise ValueError("M'' is undefined at Z=0")
        second = -np.sign(z) / (root * (4 + root) ** 2)
        h = 2 * np.einsum("na,aij->nij", weights, self.forms[:, 1:, 1:])
        h += np.einsum("n,ni,nj->nij", second, derivatives[:, 0], derivatives[:, 0])
        h += np.einsum("nai,ab,nbj->nij", derivatives[:, 1:], self.curvature, derivatives[:, 1:])
        return flux, z, self.eh[1:, 1:] + self.volume * h

    def flux(self, gradients, *, tangent=False):
        """Return the eight flux changes, Z and optionally the full tangent at each phase."""
        v = np.asarray(gradients, dtype=float)
        if v.ndim != 2 or v.shape[1] != 8 or not np.isfinite(v).all():
            raise ValueError("Supply eight finite spatial gradients at each point")
        f, z, h = self._flux(v, tangent)
        return f - self.base_flux, z, h

    def linear_response(self):
        """Return k^2 times both lapse responses per unit coordinate mass of each sector."""
        _, _, h = self.flux(np.zeros((1, 8)), tangent=True)
        basis = self.basis
        grad = basis @ np.linalg.solve(basis.T @ h[0] @ basis, basis.T @ self.source)
        if np.max(np.abs(h[0] @ grad - self.source)) > 1e-10:
            raise ValueError("Linear solution fails the unfixed equations")
        return -grad[[0, 4]]

    def periodic(self, masses_over_k, n, previous=None):
        """Continue the regular branch from zero on a uniform grid in Fourier phase.

        A source mu*cos(kz) contributes -mu*sin(kz)/k to the lapse flux.
        The six integration constants enforce zero mean for every gradient.
        The background and every sampled point must stay on the same side of Z=0.
        """
        mu = np.asarray(masses_over_k, dtype=float)
        if mu.shape != (2,) or not np.isfinite(mu).all() or not np.any(mu) or n < 8 or n % 4:
            raise ValueError("Require two finite source amplitudes with nonzero norm and a multiple of four phases")
        basis = self.basis
        rhs = np.sin(2 * np.pi * np.arange(n) / n)[:, None] * (self.source @ mu)
        scale = np.max(np.abs(rhs))
        start = self.forms[0, 0, 0]
        if start == 0:
            raise ValueError("Need a regular nonzero background argument")
        v = np.zeros_like(rhs) if previous is None else previous.gradients.copy()
        if v.shape != rhs.shape:
            raise ValueError("Continuation mesh changed")
        _, _, h0 = self.flux(np.zeros((1, 8)), tangent=True)
        initial_inertia = np.count_nonzero(np.linalg.eigvalsh(basis.T @ h0[0] @ basis) < 0)

        def evaluate(trial, tangent):
            f, z, h = self.flux(trial, tangent=tangent)
            diff = f - rhs
            constant = diff.mean(axis=0)
            error = diff - constant
            return np.max(np.abs(error)) / scale, error, constant, z, h

        for iteration in range(28):
            norm, error, constant, z, h = evaluate(v, True)
            if np.min(z / start) <= 1e-8:
                raise ArithmeticError("Sampled Z approached or crossed zero")
            reduced = basis.T @ h @ basis
            eig = np.linalg.eigvalsh(reduced)
            smallest = np.min(np.abs(eig))
            if smallest < 1e-11 * np.max(np.abs(eig)):
                raise ArithmeticError("Local flux tangent is unresolved")
            if np.any(np.count_nonzero(eig < 0, axis=1) != initial_inertia):
                raise ArithmeticError("Flux tangent changed inertia on the sampled branch")
            inverse, mean_inverse = _periodic_inverse(reduced)
            if norm < 1e-9:
                if np.max(np.abs(v.mean(axis=0))) > 1e-10 * np.max(np.abs(v)):
                    raise ArithmeticError("Nonperiodic solution")
                return PlaneSolution(v, constant, z, float(norm), float(smallest), iteration)
            # Eliminate local gradients first. The remaining system is only 6 by 6.
            correction = np.einsum("nij,nj->ni", inverse, error @ basis)
            offset = mean_inverse @ (correction - v @ basis).mean(axis=0)
            step = (inverse @ offset - correction) @ basis.T
            for power in range(13):
                trial = v + step / 2**power
                trial_norm, _, _, trial_z, _ = evaluate(trial, False)
                if np.min(trial_z / start) > 1e-8 and trial_norm < norm:
                    v = trial
                    break
            else:
                raise ArithmeticError("No resolved Newton step on this branch")
        raise ArithmeticError("Periodic flux equations did not converge")
