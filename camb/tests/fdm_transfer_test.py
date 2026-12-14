"""Integration test for linear FDM transfers. Run on a CPU compute node."""

import unittest

import numpy as np

import camb
from camb.dark_matter import FuzzyDM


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
                    pars.set_matter_power(redshifts=[99, 49, 19], kmax=5.0, nonlinear=False)
                    fluid = FuzzyDM()
                    if absolute:
                        fluid.set_params(m_axion=1e-22, omega_axion_h2=dark * fraction)
                    else:
                        fluid.set_params(m_axion=1e-22, f_axion=fraction)
                    pars.DarkMatter = fluid
                    result = camb.get_transfer_functions(pars)
                    table = result.get_matter_transfer_data()
                    self.assertEqual(table.transfer_data.shape[0::2], (17, 3))
                    self.assertTrue(np.isfinite(table.transfer_data).all())
                    for z_index in range(3):
                        def column(name):
                            return table.transfer_z(name, z_index).astype(float)

                        fdm = column("delta_fdm")
                        self.assertGreater(np.max(np.abs(fdm)), 0)
                        self.assertGreater(np.max(np.abs(column("v_newtonian_fdm"))), 0)
                        mixed = dark * ((1 - fraction) * column("delta_cdm") + fraction * fdm)
                        expected = (baryons * column("delta_baryon") + mixed) / (baryons + dark)
                        for name in ("delta_tot", "delta_nonu"):
                            np.testing.assert_allclose(column(name), expected, rtol=2e-6, atol=1e-5)
                    if reference is None:
                        reference = table.transfer_data.copy()
                    else:
                        np.testing.assert_allclose(table.transfer_data, reference, rtol=2e-5, atol=1e-5)
