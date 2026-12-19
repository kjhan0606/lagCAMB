"""Zero-shear density diagnostics for the post-oscillation pressureless background."""

import numpy as np

from .fdm_continuity import CENTRES, REDSHIFTS, STEP


def zero_shear(k, hconf, db, dw, vb, vb_sync, vc):
    """Use dimensionless transfers, with both k and conformal H in inverse Mpc."""
    k, db, dw, vb, vb_sync, vc = (np.asarray(x, float) for x in (k, db, dw, vb, vb_sync, vc))
    if (
        k.ndim != 1
        or not k.size
        or np.any(k <= 0)
        or not np.isfinite(hconf)
        or hconf <= 0
        or any(x.shape != k.shape or not np.isfinite(x).all() for x in (k, db, dw, vb, vb_sync, vc))
    ):
        raise ValueError("Invalid transfer geometry")
    # V_b = -k(v_b + sigma)/Hconf, V_c = -k sigma/Hconf.
    term = k * vb_sync / hconf
    scale = abs(vb) + abs(term) + abs(vc)
    error = abs(vb + term - vc)
    if np.any(error > 2.0e-6 * scale):
        raise ValueError("Inconsistent synchronous shear and Newtonian baryon velocity")
    shift = 3 * (hconf / k) ** 2 * vc
    if not np.isfinite([shift, error, scale]).all():
        raise ValueError("Nonfinite gauge conversion")
    return db + shift, dw + shift, shift, np.divide(error, scale, where=scale > 0, out=np.zeros_like(error))


def reader_geometry(result):
    if (result.Params.DarkMatter.f_axion, result.Params.DarkMatter.m_axion, result.Params.H0, result.Params.omk) != (
        1,
        1.0e-22,
        67,
        0,
    ):
        raise ValueError("Expected the flat pure FDM reader fixture")
    vectors = np.array([[1, 0, 0], [0, 0, 8], [2, -3, 6]])
    target = 2 * np.pi * np.linalg.norm(vectors, axis=1) * 0.67 / 25
    return vectors, target


def reader_density_frames(result, table):
    vectors, target = reader_geometry(result)
    k = np.asarray(table.q, float)
    if k.ndim != 1 or k.size < 2 or not np.all(np.diff(k) > 0) or k[0] > target.min() or k[-1] < target.max():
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
        nb, nw, shift, error = zero_shear(k, hconf, db, dw, field("v_newtonian_baryon"), field("v_baryon_cdm"), vc)

        def interp(values):
            return np.interp(np.log(target), np.log(k), values)

        # The reader interpolates each stored field first. Compare transforming on the native grid.
        correction = 3 * (hconf / target) ** 2 * interp(vc)
        for i, vector in enumerate(vectors):
            b, w = interp(db)[i], interp(dw)[i]
            rows.append(
                dict(
                    z=z,
                    vector=vector.tolist(),
                    k_Mpc_inv=float(target[i]),
                    k_over_Hconf=float(target[i] / hconf),
                    max_shear_residual=float(error.max()),
                    synchronous_baryon=float(b),
                    synchronous_fdm=float(w),
                    common_shift=float(correction[i]),
                    newtonian_baryon=float(b + correction[i]),
                    newtonian_fdm=float(w + correction[i]),
                    native_first_shift=float(interp(shift)[i]),
                    native_first_baryon=float(interp(nb)[i]),
                    native_first_fdm=float(interp(nw)[i]),
                )
            )
    return rows


def direct_fields(result, extra=()):
    """Test continuity per species at fixed coordinates using direct evolution, without table k² rescaling."""
    vectors, target = reader_geometry(result)
    names = ["a", "H", "etak", "delta_baryon", "delta_fdm", "v_newtonian_cdm", "v_newtonian_baryon", "v_newtonian_fdm"]
    names.extend(extra)
    output = np.asarray(result.get_redshift_evolution(target, REDSHIFTS, vars=names), float)
    if output.shape != (len(target), len(REDSHIFTS), len(names)) or not np.isfinite(output).all():
        raise ValueError("Invalid evolution axes or fields")
    fields = dict(zip(names, output.transpose(2, 0, 1)))
    if np.any(fields["H"] <= 0) or not np.allclose(fields["a"] * (1 + REDSHIFTS), 1, rtol=2e-5, atol=0):
        raise ValueError("Invalid expansion or time ordering")
    return vectors, target, fields


def reader_counts(result):
    return count_rows(*direct_fields(result))


def count_rows(vectors, target, fields):
    k = target[:, None]
    curvature = fields["etak"] / k
    shift = (fields["H"] / k) ** 2 * fields["v_newtonian_cdm"]
    phi = curvature + shift
    weights = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12 * STEP)
    rows = []
    for species in ("baryon", "fdm"):
        sync = fields["delta_" + species]
        newtonian = sync + 3 * shift
        count = sync - 3 * curvature
        scale = abs(sync) + 3 * (abs(curvature) + abs(shift))
        if np.any(abs(newtonian - 3 * phi - count) > 16 * np.finfo(float).eps * scale):
            raise ValueError("Inconsistent coordinate volume conversion")
        for i, vector in enumerate(vectors):
            for j, z in enumerate(CENTRES):
                t = 5 * j + 2
                window = slice(t - 2, t + 3)
                v = float(fields["v_newtonian_" + species][i, t])
                block = count[i, window]
                growth = float(weights @ block)
                change = abs(growth - (block[3] - block[1]) / (2 * STEP))
                # Direct transfer columns pass through single precision Arr in camb_python.f90.
                noise = np.finfo(np.float32).eps * (abs(weights) @ scale[i, window] + abs(v))
                if max(abs(v), abs(growth)) <= noise:
                    status = "unresolved_precision"
                elif change > 0.05 * abs(v) + noise:
                    status = "unresolved_time_step"
                elif abs(growth - v) > 0.05 * abs(v) + noise:
                    status = "mismatch"
                else:
                    status = "consistent"
                rows.append(
                    dict(
                        species=species,
                        vector=vector.tolist(),
                        z=z,
                        k_Mpc_inv=float(target[i]),
                        synchronous=float(sync[i, t]),
                        newtonian=float(newtonian[i, t]),
                        volume_shift=float(-3 * phi[i, t]),
                        count=float(count[i, t]),
                        growth=growth,
                        velocity=v,
                        residual=growth - v,
                        synchronous_residual=float(weights @ sync[i, window] - v),
                        time_step_change=float(change),
                        storage_scale=float(noise),
                        status=status,
                    )
                )
    return rows


def reader_gravity(result):
    """Compare continuum k² potentials (Mpc^-2) for the pure FDM, Lambda, massless-neutrino fixture."""
    if result.Params.num_nu_massive != 0:
        raise ValueError("Massive neutrinos require a separate momentum source")
    rho = np.array([result.grhob, result.grhoc, result.grhog, result.grhornomass], float)
    if not np.isfinite(rho).all() or np.any(rho <= 0):
        raise ValueError("Invalid background densities")
    vectors, target, fields = direct_fields(result, ("Weyl", "delta_photon", "delta_neutrino", "delta_tot_de"))
    counts = count_rows(vectors, target, fields)
    rows = []
    weights = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12 * STEP)
    for i, (vector, k) in enumerate(zip(vectors, target)):
        for j, z in enumerate(CENTRES):
            t = 5 * j + 2

            def value(name):
                return float(fields[name][i, t])

            a, h = value("a"), value("H")
            b, w, g, r = rho / np.array([a, a, a * a, a * a])
            matter = b * value("delta_baryon") + w * value("delta_fdm")
            radiation = g * value("delta_photon") + r * value("delta_neutrino")
            # Transfer_tot_de is the full synchronous density divided by matter background.
            total = (b + w) * value("delta_tot_de")
            norm = (
                b * abs(value("delta_baryon"))
                + w * abs(value("delta_fdm"))
                + g * abs(value("delta_photon"))
                + r * abs(value("delta_neutrino"))
            )
            if abs(total - matter - radiation) > 2e-6 * norm:
                raise ValueError(f"Density budget mismatch at k={k}, z={z}")
            curvature = fields["etak"][i, t - 2 : t + 3] / k
            vc = value("v_newtonian_cdm")
            phi = k * k * curvature[2] + h * h * vc
            psi = 2 * value("Weyl") - phi
            # etak' = dgq/2. Avoid missing photon and neutrino velocities after hierarchy truncation.
            momentum = -3 * h * h * (weights @ curvature)
            fine = -3 * h * h * (curvature[3] - curvature[1]) / (2 * STEP)
            matter_momentum = (
                1.5 * (h / k) ** 2 * (b * (value("v_newtonian_baryon") - vc) + w * (value("v_newtonian_fdm") - vc))
            )
            sync = -0.5 * matter
            count = sync + 1.5 * (b + w) * curvature[2]
            rows.append(
                dict(
                    vector=vector.tolist(),
                    z=z,
                    k_Mpc_inv=float(k),
                    k2_phi=phi,
                    k2_psi=psi,
                    slip_psi_minus_phi=psi - phi,
                    matter_sync=sync,
                    matter_count=count,
                    matter_momentum=matter_momentum,
                    matter_comoving=sync + matter_momentum,
                    radiation_density=-0.5 * radiation,
                    inferred_nonmatter_momentum=momentum - matter_momentum,
                    momentum_step_change=abs(fine - momentum),
                    phi_constraint_residual=phi + 0.5 * total - momentum,
                    sync_minus_psi=sync - psi,
                    count_minus_psi=count - psi,
                )
            )
    return counts, rows
