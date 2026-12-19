"""Integration test for linear FDM transfers. Run on a CPU compute node."""

import json
import os
import unittest
from pathlib import Path

import numpy as np

import camb
from camb.dark_matter import FuzzyDM

from .fdm_continuity import REDSHIFTS, reader_modes, relative_closure
from .fdm_density_gauge import reader_density_frames, reader_gravity
from .fdm_export import export_pure


class FDMTransferTest(unittest.TestCase):
    def test_density_closure(self):
        baryons, dark = 0.022, 0.12
        for fraction in (0.25, 1.0):
            reference = None
            for absolute in (False, True):
                with self.subTest(fraction=fraction, absolute=absolute):
                    pars = camb.CAMBparams()
                    pars.set_cosmology(H0=67, ombh2=baryons, omch2=dark, mnu=0, num_massive_neutrinos=0)
                    pars.WantCls = False
                    pars.set_matter_power(redshifts=REDSHIFTS.tolist(), kmax=10.0, nonlinear=False)
                    fluid = FuzzyDM()
                    if absolute:
                        fluid.set_params(m_axion=1e-22, omega_axion_h2=dark * fraction)
                    else:
                        fluid.set_params(m_axion=1e-22, f_axion=fraction)
                    pars.DarkMatter = fluid
                    result = camb.get_transfer_functions(pars)
                    table = result.get_matter_transfer_data()
                    self.assertEqual(table.transfer_data.shape[0::2], (17, len(REDSHIFTS)))
                    self.assertTrue(np.isfinite(table.transfer_data).all())
                    np.testing.assert_allclose(result.Params.Transfer.PK_redshifts, REDSHIFTS, atol=1e-10, rtol=0)
                    np.testing.assert_allclose(table.transfer_z("k/h") * 0.67, table.q, rtol=2e-6)
                    for z_index in range(len(REDSHIFTS)):

                        def column(name):
                            return table.transfer_z(name, z_index).astype(float)

                        fdm = column("delta_fdm")
                        self.assertGreater(np.max(np.abs(fdm)), 0)
                        self.assertGreater(np.max(np.abs(column("v_newtonian_fdm"))), 0)
                        mixed = dark * ((1 - fraction) * column("delta_cdm") + fraction * fdm)
                        expected = (baryons * column("delta_baryon") + mixed) / (baryons + dark)
                        for name in ("delta_tot", "delta_nonu"):
                            np.testing.assert_allclose(column(name), expected, rtol=2e-6, atol=1e-5)

                    # Restore dimensionless variables before combining modes with different k.
                    def modes(name):
                        i = camb.model.transfer_names.index(name)
                        return table.transfer_data[i].astype(float) * table.q[:, None] ** 2

                    for other in ("baryon", "cdm"):
                        rows = relative_closure(
                            modes("delta_fdm") - modes("delta_" + other),
                            modes("v_newtonian_fdm") - modes("v_newtonian_" + other),
                            other,
                        )
                        print(json.dumps(dict(fraction=fraction, absolute=absolute, checks=rows)), flush=True)
                    if fraction == 1 and not absolute and "RAR_FDM_EXPORT" in os.environ:
                        directory = Path(os.environ["RAR_FDM_EXPORT"])
                        rows = reader_modes(
                            table.q,
                            modes("delta_baryon"),
                            modes("delta_fdm"),
                            modes("v_newtonian_baryon"),
                            modes("v_newtonian_fdm"),
                        )
                        with (directory / "reader_modes.json").open("x") as stream:
                            json.dump(rows, stream, indent=2, allow_nan=False)
                        self.assertNotIn("mismatch", [item["status"] for item in rows])
                        with (directory / "density_frames.json").open("x") as stream:
                            json.dump(reader_density_frames(result, table), stream, indent=2, allow_nan=False)
                        counts, gravity = reader_gravity(result)
                        with (directory / "coordinate_counts.json").open("x") as stream:
                            json.dump(counts, stream, indent=2, allow_nan=False)
                        with (directory / "gravity_sources.json").open("x") as stream:
                            json.dump(gravity, stream, indent=2, allow_nan=False)
                        export_pure(result, table, directory)
                    if reference is None:
                        reference = table.transfer_data.copy()
                    else:
                        np.testing.assert_allclose(table.transfer_data, reference, rtol=2e-5, atol=1e-5)
