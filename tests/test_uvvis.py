"""Tests for the Tauc analysis.

The band gap is checked against spectra built with a gap put in by hand,
so the expected answer is known before the code runs.
"""

import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import uvvis
from spectrum_io import SpectrumError


def synthetic_edge(gap_ev, transition="direct allowed", noise=0.0,
                   lo_nm=300.0, hi_nm=900.0, seed=0):
    """A spectrum with an absorption edge at a known gap.

    Built by inverting the Tauc relation: above the gap the ordinate rises
    linearly with energy, below it there is nothing.
    """
    wavelength = np.linspace(lo_nm, hi_nm, 1200)
    energy = uvvis.HC_EV_NM / wavelength
    n = uvvis.TRANSITIONS[transition]
    above = np.clip(energy - gap_ev, 0, None)
    absorbance = (above ** n) / energy          # so that (a*E)^(1/n) = E - Eg
    if noise:
        absorbance = absorbance + np.random.default_rng(seed).normal(
            0, noise, absorbance.size)
    return wavelength, absorbance


class EnergyConversion(unittest.TestCase):

    def test_a_known_wavelength(self):
        # 400 nm is close to 3.1 eV, the figure everyone carries around.
        self.assertAlmostEqual(float(uvvis.to_energy(400.0)), 3.0996, places=3)

    def test_round_trip(self):
        w = np.array([300.0, 550.0, 800.0])
        np.testing.assert_allclose(uvvis.HC_EV_NM / uvvis.to_energy(w), w)

    def test_zero_wavelength_is_refused(self):
        with self.assertRaises(SpectrumError):
            uvvis.to_energy([0.0, 400.0])


class BandGap(unittest.TestCase):

    def test_a_direct_gap_is_recovered(self):
        for want in (1.8, 2.4, 3.2):
            w, a = synthetic_edge(want)
            got = uvvis.band_gap(w, a)
            self.assertIsNotNone(got["gap_ev"])
            self.assertLess(abs(got["gap_ev"] - want), 0.05,
                            f"wanted {want}, got {got['gap_ev']:.3f}")

    def test_an_indirect_gap_is_recovered_with_the_right_exponent(self):
        w, a = synthetic_edge(2.0, transition="indirect allowed")
        got = uvvis.band_gap(w, a, transition="indirect allowed")
        self.assertLess(abs(got["gap_ev"] - 2.0), 0.05)

    def test_the_wrong_exponent_gives_a_worse_answer(self):
        # Not a disaster, but it should not quietly agree.
        w, a = synthetic_edge(2.0, transition="indirect allowed")
        right = uvvis.band_gap(w, a, transition="indirect allowed")
        wrong = uvvis.band_gap(w, a, transition="direct allowed")
        self.assertIsNotNone(right["gap_ev"])
        # The wrong exponent either misses the gap or finds no edge at all.
        # Both are acceptable; quietly agreeing with the right answer is not.
        if wrong["gap_ev"] is not None:
            self.assertGreater(abs(wrong["gap_ev"] - 2.0), 0.1)

    def test_a_noisy_edge_is_still_found(self):
        # Real spectra are noisy. A fit threshold tight enough to reject
        # them makes the module useless outside a simulation.
        w, a = synthetic_edge(2.4, noise=0.03, seed=9)
        got = uvvis.band_gap(w, a)
        self.assertIsNotNone(got["gap_ev"], got["note"])
        # Tightened from 0.25, which is wider than most differences between
        # materials anyone measures.
        self.assertLess(abs(got["gap_ev"] - 2.4), 0.10)

    def test_a_clean_edge_is_called_reliable(self):
        w, a = synthetic_edge(2.4)
        got = uvvis.band_gap(w, a)
        self.assertTrue(got["reliable"])
        self.assertLess(got["spread_ev"], 0.10)

    def test_the_window_that_was_fitted_is_reported(self):
        w, a = synthetic_edge(2.4)
        got = uvvis.band_gap(w, a)
        lo, hi = got["window"]
        self.assertLess(lo, hi)
        self.assertGreater(hi, got["gap_ev"])

    def test_an_unknown_transition_is_refused_by_name(self):
        w, a = synthetic_edge(2.0)
        with self.assertRaises(SpectrumError) as cm:
            uvvis.band_gap(w, a, transition="sideways")
        self.assertIn("sideways", str(cm.exception))

    def test_a_spectrum_with_no_edge_is_not_given_a_gap(self):
        w = np.linspace(300.0, 900.0, 1200)
        a = np.full_like(w, 0.4)             # flat: no edge anywhere
        got = uvvis.band_gap(w, a)
        self.assertIsNone(got["gap_ev"])
        self.assertIn("not sit above a knee", got["note"])

    def test_an_edge_near_the_top_of_the_range_is_still_found(self):
        # Only about 0.9 eV of spectrum sits above a 3.2 eV gap here, which
        # is less than the default fitting window. Narrowing the window is
        # better than refusing, as long as the caveat is stated.
        w, a = synthetic_edge(3.2)
        got = uvvis.band_gap(w, a)
        self.assertIsNotNone(got["gap_ev"])
        self.assertLess(abs(got["gap_ev"] - 3.2), 0.10)

    def test_a_short_spectrum_is_refused_with_a_useful_message(self):
        w = np.linspace(400.0, 410.0, 25)
        a = np.linspace(0.1, 0.9, 25)
        with self.assertRaises(SpectrumError) as cm:
            uvvis.band_gap(w, a, window_ev=2.0)
        self.assertIn("wider wavelength range", str(cm.exception))


class Honesty(unittest.TestCase):

    def test_the_reported_fit_quality_is_the_raw_one_not_the_smoothed_one(self):
        # The edge is located on a smoothed copy so that noise cannot hide
        # it, but the R-squared shown to the user must describe the real
        # measurement. A noisy spectrum should therefore report a visibly
        # worse fit than a clean one, not the same near-perfect figure.
        clean = uvvis.band_gap(*synthetic_edge(2.4))
        noisy = uvvis.band_gap(*synthetic_edge(2.4, noise=0.02, seed=3))
        self.assertIsNotNone(noisy["gap_ev"])
        self.assertLess(noisy["r2"], clean["r2"] - 0.01)

    def test_the_report_never_gives_a_bare_number(self):
        # The whole point of the module: a gap always travels with its
        # fitting window and its sensitivity.
        text = uvvis.report(uvvis.band_gap(*synthetic_edge(2.4)))
        self.assertIn("eV", text)
        self.assertIn("fitted from", text)
        self.assertIn("window", text.lower())

    def test_an_unreliable_gap_says_not_to_quote_one_value(self):
        result = dict(gap_ev=2.4, spread_ev=0.3, r2=0.99,
                      window=(2.5, 2.9), alternatives=[2.2, 2.5],
                      reliable=False, transition="direct allowed",
                      note="moves a lot", slope=1.0, intercept=-2.4)
        text = uvvis.report(result)
        self.assertIn("overstate", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
