"""Synthetic frame changes with independently prescribed shear."""

import unittest
from types import SimpleNamespace

import numpy as np

from .fdm_density_gauge import reader_counts, reader_density_frames, reader_gravity, zero_shear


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

    def test_coordinate_counts(self):
        params = SimpleNamespace(DarkMatter=SimpleNamespace(f_axion=1, m_axion=1.e-22), H0=67, omk=0)

        def evolve(k, z, vars):
            a = np.ones_like(k[:, None]) / (1 + z)
            curvature = .3 * a
            b = np.arange(1, 4)[:, None] * a**2
            w = -2 * b
            data = dict(a=a, H=.001 * np.ones_like(a), etak=sign * curvature * k[:, None],
                        delta_baryon=b + 3 * curvature, delta_fdm=w + 3 * curvature,
                        v_newtonian_cdm=10 * a, v_newtonian_baryon=2 * b, v_newtonian_fdm=2 * w)
            return np.stack([data[name] for name in vars], axis=-1)

        result = SimpleNamespace(Params=params, get_redshift_evolution=evolve)
        sign = 1
        rows = reader_counts(result)
        self.assertEqual(len(rows), 18)
        for row in rows:
            self.assertEqual(row["status"], "consistent")
            self.assertAlmostEqual(row["growth"] / row["velocity"], 1, delta=2e-6)
            self.assertAlmostEqual(row["count"], row["velocity"] / 2)
            self.assertAlmostEqual(row["newtonian"] + row["volume_shift"], row["count"])
            self.assertGreater(abs(row["synchronous_residual"]), .008)
        sign = -1
        wrong = reader_counts(result)
        self.assertEqual({r["status"] for r in wrong}, {"mismatch"})
        for j in range(9):
            for entries in (rows, wrong):
                b, w = entries[j], entries[j + 9]
                self.assertAlmostEqual((b["growth"] - w["growth"]) / (b["velocity"] - w["velocity"]), 1, delta=2e-6)
        sign = np.nan
        with self.assertRaises(ValueError):
            reader_counts(result)
        params.omk = .1
        with self.assertRaisesRegex(ValueError, "flat"):
            reader_counts(result)

    def test_poisson_budget(self):
        params = SimpleNamespace(DarkMatter=SimpleNamespace(f_axion=1, m_axion=1.e-22), H0=67, omk=0, num_nu_massive=0)

        def evolve(k, z, vars):
            k = k[:, None]
            a = np.ones_like(k) / (1 + z)
            h = .02
            curvature = -.01 * np.log(a)
            # Matter density source 5, radiation density source -1, both in 8 pi G a² units.
            phi = -2 + 3 * h**2 * .01
            vc = (phi - k**2 * curvature) / h**2
            data = dict(a=a, H=0*a+h, etak=k*curvature, v_newtonian_cdm=vc,
                        delta_baryon=a, delta_fdm=2*a, delta_photon=2*a**2, delta_neutrino=-a**2,
                        v_newtonian_baryon=vc+a*k**2, v_newtonian_fdm=vc-.25*a*k**2,
                        Weyl=0*a+phi+.125, delta_tot_de=(4+offset)*a/3)
            return np.stack([data[name] for name in vars], axis=-1)

        offset = 0
        result = SimpleNamespace(Params=params, grhob=1., grhoc=2., grhog=1., grhornomass=3.,
                                 get_redshift_evolution=evolve)
        counts, rows = reader_gravity(result)
        self.assertEqual((len(counts), len(rows)), (18, 9))
        for row in rows:
            self.assertAlmostEqual(row["matter_sync"], -2.5)
            self.assertAlmostEqual(row["radiation_density"], .5)
            self.assertAlmostEqual(row["matter_momentum"], .0003)
            self.assertAlmostEqual(row["inferred_nonmatter_momentum"], .000012 - .0003)
            self.assertAlmostEqual(row["slip_psi_minus_phi"], .25)
            self.assertAlmostEqual(row["phi_constraint_residual"], 0)
            self.assertAlmostEqual(row["momentum_step_change"], 0)
            self.assertAlmostEqual(row["sync_minus_psi"], -.750012)
            a = 1 / (1 + row["z"])
            self.assertAlmostEqual(row["count_minus_psi"], -.750012 - .045*np.log(a)/a)
        offset = 1
        with self.assertRaisesRegex(ValueError, "Density budget"):
            reader_gravity(result)
        params.num_nu_massive = 1
        with self.assertRaisesRegex(ValueError, "Massive neutrinos"):
            reader_gravity(result)
