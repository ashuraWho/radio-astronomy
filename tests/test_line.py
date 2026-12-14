import unittest
import numpy as np
from linefit import H2O_GHZ, radio_velocity, switched, fit_line
from reproduce import experiment


class Reduction(unittest.TestCase):
    def test_sign(self):
        self.assertEqual(radio_velocity(H2O_GHZ), 0.0)
        self.assertLess(radio_velocity(H2O_GHZ + 0.001), 0)
        with self.assertRaises(ValueError):
            radio_velocity(0)

    def test_gain(self):
        flux = switched([7, 3], [2, 4], calibrator_jy=6, calibrator_counts=2)
        np.testing.assert_allclose(flux, [15, -3])
        with self.assertRaises(ValueError):
            switched([1], [1], calibrator_jy=6, calibrator_counts=0)

    def test_fit(self):
        fit = experiment()[-1]
        self.assertAlmostEqual(fit.params[1], -44.3, delta=0.03)
        self.assertAlmostEqual(fit.params[2], 0.46, delta=0.025)
        self.assertAlmostEqual(fit.area, 8 * 0.46 * np.sqrt(2 * np.pi), delta=0.35)
        self.assertAlmostEqual(fit.area_scale, 0.05 * fit.area)

    def test_reversed_grid(self):
        f, _, _, y, r = experiment()
        reverse = fit_line(radio_velocity(f[::-1]), y[::-1], (-47, -41))
        np.testing.assert_allclose(reverse.params, r.params, atol=2e-6)

    def test_invalid_window(self):
        with self.assertRaises(ValueError):
            fit_line(np.arange(20), np.ones(20), (1, 12))

    def test_repeated_recovery(self):
        fits = [experiment(i)[-1] for i in range(50)]
        z = np.array(
            [(f.area - 8 * 0.46 * np.sqrt(2 * np.pi)) / f.area_stat for f in fits]
        )
        self.assertLess(abs(z.mean()), 0.5)
        self.assertTrue(0.55 < z.std() < 1.5)
