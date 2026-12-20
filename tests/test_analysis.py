import sys
from pathlib import Path
import unittest
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from analysis import load_stacks, photometry_results, aperture_flux, stellar_fwhm, aperture_check


class TestAnalysis(unittest.TestCase):
    def test_uniform_image_aperture(self):
        flux, n, sky = aperture_flux(np.full((61, 61), 100.0), 30, 30)
        self.assertAlmostEqual(flux, 0.)
        self.assertEqual(n, 81)
        self.assertAlmostEqual(sky, 100.)

    def test_known_aperture_signal(self):
        image = np.full((61, 61), 100.0)
        y, x = np.indices(image.shape)
        image[(x-30)**2 + (y-30)**2 <= 25] += 10
        flux, n, _ = aperture_flux(image, 30, 30)
        self.assertEqual(flux, 10*n)

    @classmethod
    def setUpClass(cls):
        if not (ROOT/"data/photometry.csv").exists() or len(list((ROOT/"data/stacks").glob("*.fits"))) != 2:
            cls.has_data = False
            return
        cls.has_data = True
        cls.images, cls.headers = load_stacks(ROOT/"data/stacks")
        cls.df = photometry_results(pd.read_csv(ROOT/"data/photometry.csv"), cls.headers)

    def test_export_derived_values(self):
        if not self.has_data:
            self.skipTest("Observational inputs not distributed")
        self.assertEqual(self.df.loc[self.df.color_reliable, "point"].tolist(), ["C1", "C2", "S1"])
        self.assertAlmostEqual(self.df["B_SNR"].max(), 96.269, places=3)
        np.testing.assert_allclose(self.df.B_minus_R, [.792,.747,.862,-.786,.063,-.406], atol=1e-8)
        self.assertAlmostEqual(self.df.loc[0,"B_rate"],162.645,places=3)
        self.assertAlmostEqual(self.df.loc[1,"R_rate"],647.457,places=3)

    def test_instrumental_magnitude_formula(self):
        if not self.has_data:
            self.skipTest("Observational inputs not distributed")
        for band in ("B", "R"):
            expected = -2.5*np.log10(self.df[f"{band}_rate"]) + 20
            np.testing.assert_allclose(self.df[f"{band}_mag"], expected, rtol=0, atol=.0005)

    def test_fwhm_reproduction(self):
        if not self.has_data:
            self.skipTest("Observational inputs not distributed")
        widths = stellar_fwhm(self.images, self.headers).groupby("band").mean(numeric_only=True)
        self.assertAlmostEqual(widths.loc["B", "mean_arcsec"], 3.39332, places=4)
        self.assertAlmostEqual(widths.loc["R", "mean_arcsec"], 2.849902, places=4)

    def test_nominal_aperture_diagnostic(self):
        if not self.has_data:
            self.skipTest("Observational inputs not distributed")
        check = aperture_check(self.images, self.headers, self.df)
        self.assertEqual(len(check), 12)
        c1 = check[(check.point=="C1") & (check.band=="B")].iloc[0]
        self.assertAlmostEqual(c1.nominal_flux_adu, 11977.51, places=1)
        self.assertNotAlmostEqual(c1.nominal_flux_adu, c1.reported_flux_adu, places=1)


if __name__ == "__main__":
    unittest.main()
