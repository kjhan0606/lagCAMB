"""Synthetic round trip through the signed transfer exporter."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import camb
from camb.dark_matter import FuzzyDM

from .fdm_export import export_pure


class ExportTest(unittest.TestCase):
    def test_signed(self):
        params = camb.CAMBparams()
        params.set_cosmology(H0=67, ombh2=0.022, omch2=0.12, mnu=0, num_massive_neutrinos=0)
        fluid = FuzzyDM()
        fluid.set_params(f_axion=1)
        params.DarkMatter = fluid
        result = SimpleNamespace(Params=params, hubble_parameter=lambda z: 100 * z)
        table = SimpleNamespace(q=np.array([0.5, 2.0]), transfer_z=lambda name, index: [index, -1])
        with tempfile.TemporaryDirectory() as tmp:
            export_pure(result, table, Path(tmp))
            for index, z in enumerate((99, 49, 19)):
                with np.load(Path(tmp) / f"signed_z{z}.npz") as data:
                    self.assertEqual(data["H_km_s_Mpc"], 100 * z)
                    np.testing.assert_array_equal(data["v_newtonian_fdm"], [(5 * index + 2) / 4, -4])
            with self.assertRaises(FileExistsError):
                export_pure(result, table, Path(tmp))
            params.DarkMatter.f_axion = 0.25
            with self.assertRaises(ValueError):
                export_pure(result, table, Path(tmp))
