"""Regression tests from the audit: the band gap.

Every edge is built with a gap put in by hand. Most of these failed on the
code as it was before the audit. The rest cover behaviour that worked but had
no test, or guard against a fix going too far.
"""

import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import uvvis


def edge(gap, power=0.5, low=300.0, high=900.0, points=1201):
    """Wavelength and absorbance, 1 at the highest point. Power 0.5 is a
    direct edge and 2 an indirect one."""
    w = np.linspace(low, high, points)
    energy = uvvis.HC_EV_NM / w
    a = np.clip(energy - gap, 0, None) ** power / energy
    return w, a / a.max() if a.max() > 0 else a


KINDS = (("direct allowed", 0.5), ("indirect allowed", 2.0))


class KnownGaps(unittest.TestCase):

    def test_ideal_edges_are_exact_and_called_reliable(self):
        # The window was a number of points, so it was three times wider in
        # energy at the blue end. A perfect 3.2 eV edge, the gap of TiO2,
        # read 3.18 with a spread of 0.24 and was called unreliable.
        for transition, power in KINDS:
            for gap in (1.6, 2.0, 2.4, 2.8, 3.2, 3.6):
                with self.subTest(transition, gap=gap):
                    got = uvvis.band_gap(*edge(gap, power), transition=transition)
                    self.assertAlmostEqual(got["gap_ev"], gap, delta=0.005)
                    self.assertTrue(got["reliable"], got["note"])

    def test_the_measured_range_does_not_change_the_answer(self):
        for low, high in ((200, 2500), (300, 1100), (250, 800)):
            with self.subTest(low=low, high=high):
                got = uvvis.band_gap(*edge(3.2, low=low, high=high))
                self.assertAlmostEqual(got["gap_ev"], 3.2, delta=0.005)

    def test_noise_widens_the_doubt_and_not_the_error(self):
        # Worked before; guards the way the window is now chosen.
        for transition, power in KINDS:
            w, a = edge(2.4, power)
            for seed in range(15):
                noisy = a + np.random.default_rng(seed).normal(0, 0.02, a.size)
                got = uvvis.band_gap(w, noisy, transition=transition)
                self.assertAlmostEqual(got["gap_ev"], 2.4, delta=0.05)

    def test_an_exponential_tail_does_not_move_the_gap(self):
        # Worked before; had no test. Every real edge has such a tail.
        w, a = edge(2.4)
        energy = uvvis.HC_EV_NM / w
        joined = np.interp(2.43, energy[::-1], a[::-1])
        a = np.where(energy < 2.43, joined * np.exp((energy - 2.43) / 0.06), a)
        self.assertAlmostEqual(uvvis.band_gap(w, a)["gap_ev"], 2.4, delta=0.02)


class NoFalseGaps(unittest.TestCase):

    def test_an_edge_outside_the_range_is_not_a_reliable_gap(self):
        # 1.0 eV is 1240 nm. Measured to 900 nm, it was reported as a gap of
        # 1.00 eV, "well defined", with no data anywhere near the edge.
        for transition, power in KINDS:
            with self.subTest(transition):
                got = uvvis.band_gap(*edge(1.0, power), transition=transition)
                self.assertIsNone(got["gap_ev"])
                self.assertIn("measured range", got["note"])

    def test_featureless_backgrounds(self):
        # A linear one gave a reliable indirect gap of -0.00 eV.
        w = np.linspace(300, 900, 1201)
        for power in (1, 1.5, 2, 3, 4):
            for transition, _ in KINDS:
                with self.subTest(transition, power=power):
                    a = (300 / w) ** power
                    got = uvvis.band_gap(w, a, transition=transition)
                    self.assertIsNone(got["gap_ev"], got["note"])

    def test_a_dye_has_no_band_gap(self):
        w = np.linspace(300, 900, 1201)
        a = np.exp(-((uvvis.HC_EV_NM / w - 3.0) / 0.15) ** 2)
        for transition, _ in KINDS:
            with self.subTest(transition):
                got = uvvis.band_gap(w, a, transition=transition)
                self.assertIsNone(got["gap_ev"])

    def test_a_saturated_detector_is_not_trusted(self):
        # Guards the check for a line that leaves the data. Either the true
        # edge is found or the answer is marked; a firm 2.01 is neither.
        w, a = edge(2.4)
        for top in (0.5, 0.3, 0.1):
            with self.subTest(top=top):
                got = uvvis.band_gap(w, np.minimum(a, top))
                self.assertTrue(not got["reliable"]
                                or abs(got["gap_ev"] - 2.4) < 0.02, got["gap_ev"])


class BackgroundBelowTheEdge(unittest.TestCase):

    def test_an_unsubtracted_background_is_called_out(self):
        # With 5 percent of flat absorption under it, a 2.40 eV indirect edge
        # read 2.30 and was called well defined.
        w, a = edge(2.4, 2.0)
        for level in (0.05, 0.1):
            with self.subTest(level=level):
                got = uvvis.band_gap(w, a + level, transition="indirect allowed")
                self.assertFalse(got["reliable"])
                self.assertIn("Subtract the background", got["note"])

    def test_a_clean_edge_is_not_accused_of_one(self):
        got = uvvis.band_gap(*edge(2.4))
        self.assertNotIn("background", got["note"])


class FromAFile(unittest.TestCase):

    def file(self, y, kind, guessed=False, x=None, xunit=None):
        w, _ = edge(2.4)
        return sio.Spectrum(w if x is None else x, y, kind, guessed=guessed,
                            xunit=xunit)

    def test_transmittance_gives_the_same_gap_as_absorbance(self):
        # The window handed transmittance straight to the Tauc plot. A sample
        # of 2.40 eV read "1.07 eV", with the edge "well defined".
        w, a = edge(2.4)
        for y, kind, guessed in ((a, "absorbance", False),
                                 (10 ** -a, "transmittance", False),
                                 (10 ** -a, "absorbance", True),
                                 (a, "transmittance", True)):
            with self.subTest(kind=kind, guessed=guessed):
                got = uvvis.band_gap(*uvvis.from_spectrum(
                    self.file(y, kind, guessed)))
                self.assertAlmostEqual(got["gap_ev"], 2.4, delta=0.01)

    def test_uvvis_in_wavenumbers_is_converted(self):
        w, a = edge(2.4)
        sp = self.file(a, "absorbance", x=1e7 / w, xunit="cm-1")
        got = uvvis.band_gap(*uvvis.from_spectrum(sp))
        self.assertAlmostEqual(got["gap_ev"], 2.4, delta=0.01)

    def test_an_infrared_file_has_no_band_gap(self):
        # Real toluene was given a gap of 0.26 eV.
        x = np.linspace(400, 4000, 1201)
        for unit in ("cm-1", None):
            with self.subTest(unit=unit), self.assertRaises(sio.SpectrumError):
                uvvis.from_spectrum(
                    self.file(np.ones(1201), "absorbance", x=x, xunit=unit))


if __name__ == "__main__":
    unittest.main(verbosity=2)
