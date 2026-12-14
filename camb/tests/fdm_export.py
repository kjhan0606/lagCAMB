"""Signed, dimensionless transfers per primordial curvature for the pure FDM reader test."""

from pathlib import Path

import numpy as np

from .fdm_continuity import CENTRES, REDSHIFTS


def export_pure(result, table, directory: Path):
    params = result.Params
    if (params.DarkMatter.f_axion, params.DarkMatter.omega_axion_h2, params.omnuh2, params.omk) != (1, 0, 0, 0):
        raise ValueError("Expected flat baryon + pure FDM test without massive neutrinos")
    k = np.asarray(table.q, dtype=float)
    if k.ndim != 1 or k.size < 2 or not np.isfinite(k).all() or k[0] <= 0 or np.any(np.diff(k) <= 0):
        raise ValueError("Invalid k in inverse Mpc")
    for z in CENTRES:
        (index,) = np.flatnonzero(REDSHIFTS == z)
        fields = {}
        for name in ("delta_baryon", "delta_fdm", "v_newtonian_baryon", "v_newtonian_fdm"):
            values = np.asarray(table.transfer_z(name, index), dtype=float)
            if values.shape != k.shape or not np.isfinite(values).all():
                raise ValueError(name)
            fields[name] = values * k**2
        with (directory / f"signed_z{z}.npz").open("xb") as stream:
            np.savez(
                stream,
                schema="rar_signed_v1",
                k_Mpc_inv=k,
                z=z,
                H_km_s_Mpc=result.hubble_parameter(z),
                H0=params.H0,
                ombh2=params.ombh2,
                fdmh2=params.omch2,
                mass_eV=params.DarkMatter.m_axion,
                **fields,
            )
