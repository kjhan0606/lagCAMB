"""Zero-shear density diagnostics for the post-oscillation pressureless background."""

import numpy as np

from .fdm_continuity import CENTRES, REDSHIFTS


def zero_shear(k, hconf, db, dw, vb, vb_sync, vc):
    """Use dimensionless transfers, with both k and conformal H in inverse Mpc."""
    k, db, dw, vb, vb_sync, vc = [np.asarray(x, float) for x in (k, db, dw, vb, vb_sync, vc)]
    if (k.ndim != 1 or not k.size or np.any(k <= 0) or not np.isfinite(hconf) or hconf <= 0
            or any(x.shape != k.shape or not np.isfinite(x).all() for x in (k, db, dw, vb, vb_sync, vc))):
        raise ValueError("Invalid transfer geometry")
    # V_b = -k(v_b + sigma)/Hconf, V_c = -k sigma/Hconf.
    term = k * vb_sync / hconf
    scale = abs(vb) + abs(term) + abs(vc)
    error = abs(vb + term - vc)
    if np.any(error > 2.e-6 * scale):
        raise ValueError("Inconsistent synchronous shear and Newtonian baryon velocity")
    shift = 3 * (hconf / k)**2 * vc
    if not np.isfinite([shift, error, scale]).all():
        raise ValueError("Nonfinite gauge conversion")
    return db + shift, dw + shift, shift, np.divide(error, scale, where=scale > 0, out=np.zeros_like(error))


def reader_density_frames(result, table):
    if (result.Params.DarkMatter.f_axion, result.Params.DarkMatter.m_axion, result.Params.H0,
            result.Params.omk) != (1, 1.e-22, 67, 0):
        raise ValueError("Expected the flat pure FDM reader fixture")
    k = np.asarray(table.q, float)
    vectors = np.array([[1, 0, 0], [0, 0, 8], [2, -3, 6]])
    target = 2 * np.pi * np.linalg.norm(vectors, axis=1) * .67 / 25
    if (k.ndim != 1 or k.size < 2 or not np.all(np.diff(k) > 0)
            or k[0] > target.min() or k[-1] < target.max()):
        raise ValueError("Unbracketed reader modes")
    rows = []
    for z in CENTRES:
        (index,) = np.flatnonzero(REDSHIFTS == z)
        hconf = result.hubble_parameter(z) / ((1 + z) * 299792.458)

        def field(name):
            values = np.asarray(table.transfer_z(name, index), float)
            if values.shape != k.shape:
                raise ValueError(name)
            return k**2 * values

        db, dw = field("delta_baryon"), field("delta_fdm")
        vc = field("v_newtonian_cdm")
        nb, nw, shift, error = zero_shear(k, hconf, db, dw, field("v_newtonian_baryon"),
                                           field("v_baryon_cdm"), vc)

        def interp(values):
            return np.interp(np.log(target), np.log(k), values)

        # The reader interpolates each stored field first. Compare transforming on the native grid.
        correction = 3 * (hconf / target)**2 * interp(vc)
        for i, vector in enumerate(vectors):
            b, w = interp(db)[i], interp(dw)[i]
            rows.append(dict(z=z, vector=vector.tolist(), k_Mpc_inv=float(target[i]),
                             k_over_Hconf=float(target[i] / hconf), max_shear_residual=float(error.max()),
                             synchronous_baryon=float(b), synchronous_fdm=float(w),
                             common_shift=float(correction[i]), newtonian_baryon=float(b + correction[i]),
                             newtonian_fdm=float(w + correction[i]),
                             native_first_shift=float(interp(shift)[i]),
                             native_first_baryon=float(interp(nb)[i]), native_first_fdm=float(interp(nw)[i])))
    return rows
