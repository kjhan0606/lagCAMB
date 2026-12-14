"""Synthetic frame changes with independently prescribed shear."""

import unittest
from types import SimpleNamespace

import numpy as np

from .fdm_density_gauge import reader_density_frames, zero_shear


class FrameTest(unittest.TestCase):
    def test_frame_invariance(self):
        k = np.array([.1, .4, 2.])
        h = .002
        sigma = np.array([.004, -.003, .012])
        velocity = np.array([.001, -.005, -.002])
        db, dw = np.array([2., 0., 1.]), np.array([-3., 1., 4.])
        for boost in (0., -sigma, .01):
            # A change of frame adds boost to shear and subtracts it from velocity.
            offset = 3*h*boost/k
            b, w, shift, error = zero_shear(k, h, db+offset, dw+offset, -k*(velocity+sigma)/h,
                                             velocity-boost, -k*(sigma+boost)/h)
            np.testing.assert_allclose(b, db-3*h*sigma/k, atol=1.e-15)
            np.testing.assert_allclose(w, dw-3*h*sigma/k, atol=1.e-15)
            np.testing.assert_allclose(b-w, db-dw)
            self.assertLess(error.max(), 1.e-14)
        with self.assertRaises(ValueError):
            zero_shear(k, h, db, dw, -k*(velocity+sigma)/h, velocity, k*sigma/h)

    def test_reader_order(self):
        params = SimpleNamespace(DarkMatter=SimpleNamespace(f_axion=1, m_axion=1.e-22), H0=67, omk=0)
        result = SimpleNamespace(Params=params, hubble_parameter=lambda z: (1+z)*299.792458)
        k = np.array([.1, .5, 2.])
        fields = dict(delta_baryon=1., delta_fdm=-1., v_newtonian_cdm=2., v_newtonian_baryon=2., v_baryon_cdm=0.)
        table = SimpleNamespace(q=k, transfer_z=lambda name, i: fields[name]/k**2)
        rows = reader_density_frames(result, table)
        self.assertEqual(len(rows), 9)
        for row in rows:
            self.assertAlmostEqual(row["common_shift"], 6.e-6 / row["k_Mpc_inv"]**2)
            self.assertGreater(row["native_first_shift"], row["common_shift"])
            self.assertAlmostEqual(row["newtonian_baryon"]-row["newtonian_fdm"], 2.)
