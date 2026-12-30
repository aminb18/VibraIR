"""Tests for the reading, preparation and peak-finding layers.

Every test states the answer independently of the code under test: a
synthetic spectrum whose bands were placed by hand, or a JCAMP file whose
decoded values were worked out from the format's own rules.
"""

import os
import sys
import unittest
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import prepare
import peaks


def gaussian(x, centre, height, fwhm):
    sigma = fwhm / 2.3548200450309493
    return height * np.exp(-0.5 * ((x - centre) / sigma) ** 2)


def synthetic(bands, x=None, noise=0.0, baseline=None, seed=0):
    """An absorbance spectrum built from (centre, height, fwhm) triples."""
    if x is None:
        x = np.arange(400.0, 4000.0, 1.0)
    y = np.zeros_like(x)
    for centre, height, fwhm in bands:
        y += gaussian(x, centre, height, fwhm)
    if baseline is not None:
        y = y + baseline(x)
    if noise:
        y = y + np.random.default_rng(seed).normal(0, noise, x.size)
    return sio.Spectrum(x, y, "absorbance", title="synthetic")


class ReadingText(unittest.TestCase):

    def _write(self, text, suffix=".csv"):
        fh = tempfile.NamedTemporaryFile("w", suffix=suffix, delete=False)
        fh.write(text)
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return fh.name

    def test_comma_separated_with_header(self):
        rows = "\n".join(f"{400+i},{0.1*i:.4f}" for i in range(50))
        path = self._write("wavenumber,absorbance\n" + rows + "\n")
        sp = sio.read(path)
        self.assertEqual(sp.x.size, 50)
        self.assertAlmostEqual(sp.x[0], 400.0)

    def test_tab_and_space_separated_both_work(self):
        for sep in ("\t", "  "):
            rows = "\n".join(f"{400+i}{sep}{0.01*i:.4f}" for i in range(50))
            sp = sio.read(self._write(rows, ".txt"))
            self.assertEqual(sp.x.size, 50)

    def test_descending_wavenumber_is_flipped(self):
        # Instruments commonly write high wavenumber first.
        rows = "\n".join(f"{4000-i},{0.01*i:.4f}" for i in range(50))
        sp = sio.read(self._write(rows))
        self.assertLess(sp.x[0], sp.x[-1])
        # and the y values must travel with their own x
        self.assertAlmostEqual(sp.y[0], 0.49, places=6)

    def test_percent_transmittance_is_scaled_to_fraction(self):
        rows = "\n".join(f"{400+i},{95.0 - 0.1*i:.3f}" for i in range(50))
        sp = sio.read(self._write(rows))
        self.assertEqual(sp.kind, "transmittance")
        self.assertLessEqual(sp.y.max(), 1.0)

    def test_absorbance_is_not_mistaken_for_transmittance(self):
        rows = "\n".join(f"{400+i},{0.02:.4f}" for i in range(50))
        sp = sio.read(self._write(rows))
        self.assertEqual(sp.kind, "absorbance")

    def test_too_few_rows_is_refused_with_a_clear_message(self):
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self._write("400,1\n401,2\n"))
        self.assertIn("two-column", str(cm.exception))


class ReadingJcamp(unittest.TestCase):

    def _write(self, text):
        fh = tempfile.NamedTemporaryFile("w", suffix=".jdx", delete=False)
        fh.write(text)
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return fh.name

    def test_plain_numbers(self):
        # The figures beside the data used to run 400, 410 ... 590 under a
        # header promising 400 to 990 for 60 points, so the file contradicted
        # itself and the test only passed because the reader never compared
        # the two. Three points per line at 10 cm-1 make lines 30 apart.
        lines = "\n".join(f"{400+i*30} {i} {i+1} {i+2}" for i in range(0, 20))
        path = self._write(
            "##TITLE=plain\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##FIRSTX=400\n##LASTX=990\n##XFACTOR=1\n##YFACTOR=1\n"
            "##XYDATA=(X++(Y..Y))\n" + lines + "\n##END=\n")
        sp = sio.read(path)
        self.assertEqual(sp.y.size, 60)
        self.assertEqual(sp.kind, "absorbance")
        self.assertAlmostEqual(sp.x[0], 400.0)
        self.assertAlmostEqual(sp.x[-1], 990.0)

    # The compressed forms are tested on the decoder itself. A whole file
    # needs hundreds of points before it counts as a spectrum, which would
    # bury the three or four values each of these rules is about.

    def test_squeezed_form(self):
        # @=0, A-I = +1..+9, a-i = -1..-9. A digit after the letter extends
        # the number, so "A1" is 11 and "b" alone is -2.
        x, ys = sio._decode_asdf("400 A1 B C b")
        self.assertEqual(x, 400.0)
        np.testing.assert_allclose(ys, [11, 2, 3, -2])

    def test_difference_form_accumulates(self):
        # "A0" is 10: A is +1 and the following digit extends it.
        # Then J=+1, K=+2, j=-1.
        _, ys = sio._decode_asdf("400 A0 J K j")
        np.testing.assert_allclose(ys, [10, 11, 13, 12])

    def test_duplicate_repeats_the_value_in_squeezed_form(self):
        # C=3, then V=4 means four of them in all, then A=1.
        _, ys = sio._decode_asdf("400 C V A")
        np.testing.assert_allclose(ys, [3, 3, 3, 3, 1])

    def test_duplicate_after_a_difference_repeats_the_step(self):
        # 10, then +2 (K), then U=3 repeats that step to three in all:
        # the series keeps climbing rather than flattening.
        _, ys = sio._decode_asdf("400 A0 K U")
        np.testing.assert_allclose(ys, [10, 12, 14, 16])

    def test_a_difference_before_any_value_is_refused(self):
        with self.assertRaises(sio.SpectrumError):
            sio._decode_asdf("400 J K")

    def test_squeezed_file_end_to_end(self):
        # 300 points through the real reader, to check the decoder is
        # actually wired into it and the header is honoured.
        rows = "\n".join(f"{400+i*3} C D E" for i in range(100))
        path = self._write(
            "##TITLE=sqz\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##FIRSTX=400\n##LASTX=697\n##XFACTOR=1\n##YFACTOR=1\n"
            "##XYDATA=(X++(Y..Y))\n" + rows + "\n##END=\n")
        sp = sio.read(path)
        self.assertEqual(sp.y.size, 300)
        np.testing.assert_allclose(sp.y[:3], [3, 4, 5])

    def test_yfactor_is_applied(self):
        path = self._write(
            "##TITLE=yf\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##XFACTOR=1\n##YFACTOR=0.001\n##XYDATA=(X++(Y..Y))\n"
            + "\n".join(f"{400+i} 1000 2000" for i in range(10)) + "\n##END=\n")
        sp = sio.read(path)
        self.assertAlmostEqual(sp.y[0], 1.0)
        self.assertAlmostEqual(sp.y[1], 2.0)

    def test_percent_transmittance_header_is_scaled(self):
        path = self._write(
            "##TITLE=t\n##XUNITS=1/CM\n##YUNITS=TRANSMITTANCE\n"
            "##XFACTOR=1\n##YFACTOR=1\n##XYDATA=(X++(Y..Y))\n"
            + "\n".join(f"{400+i} 90 95" for i in range(10)) + "\n##END=\n")
        sp = sio.read(path)
        self.assertEqual(sp.kind, "transmittance")
        self.assertAlmostEqual(sp.y.max(), 0.95)

    def test_a_file_with_no_data_block_says_so(self):
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self._write("##TITLE=empty\n##END=\n"))
        self.assertIn("no spectrum data", str(cm.exception))


class Conversions(unittest.TestCase):

    def test_absorbance_and_transmittance_round_trip(self):
        sp = synthetic([(1700, 0.8, 20)])
        back = prepare.to_absorbance(prepare.to_transmittance(sp))
        np.testing.assert_allclose(back.y, sp.y, atol=1e-9)

    def test_known_value(self):
        # 10% transmittance is exactly 1 absorbance unit.
        sp = sio.Spectrum(np.arange(400.0, 450.0), np.full(50, 0.1), "transmittance")
        self.assertAlmostEqual(prepare.to_absorbance(sp).y[0], 1.0)

    def test_zero_transmittance_does_not_produce_infinity(self):
        y = np.full(50, 0.5)
        y[10] = 0.0                      # a saturated band
        sp = sio.Spectrum(np.arange(400.0, 450.0), y, "transmittance")
        a = prepare.to_absorbance(sp)
        self.assertTrue(np.all(np.isfinite(a.y)))
        self.assertEqual(a.y.size, 50)   # the point is kept, not dropped


class Baseline(unittest.TestCase):

    def test_a_sloping_baseline_is_removed_and_the_band_survives(self):
        sp = synthetic([(1700, 1.0, 25)], baseline=lambda x: 0.4 + 0.0002 * x)
        flat = prepare.baseline_als(sp, smoothness=1e6)
        # away from the band the spectrum should sit near zero
        off = flat.y[(flat.x > 2500) & (flat.x < 3000)]
        self.assertLess(np.abs(np.mean(off)), 0.05)
        # and the band must still be there, close to its original height
        top = flat.y[np.argmin(np.abs(flat.x - 1700))]
        self.assertGreater(top, 0.85)

    def test_a_curved_baseline_is_removed(self):
        sp = synthetic([(1050, 0.9, 30)],
                       baseline=lambda x: 1.2 * np.exp(-((x - 400) / 1500.0) ** 2))
        flat = prepare.baseline_als(sp, smoothness=1e6)
        off = flat.y[(flat.x > 2000) & (flat.x < 2200)]
        self.assertLess(np.abs(np.mean(off)), 0.05)

    def test_a_broad_band_survives_baseline_correction(self):
        # The test that matters most here. A hydrogen-bonded O-H band is
        # hundreds of wavenumbers wide and looks exactly like baseline
        # drift to this algorithm. With the stiffness usually quoted for
        # the method, almost all of it is subtracted away and the program
        # reports the single most diagnostic band in infrared as absent.
        sp = synthetic([(3400, 0.55, 450), (1710, 1.0, 30)],
                       baseline=lambda x: 0.08 + 0.00004 * x)
        flat = prepare.baseline_als(sp)
        broad = flat.y[np.argmin(np.abs(flat.x - 3400))]
        sharp = flat.y[np.argmin(np.abs(flat.x - 1710))]
        self.assertGreater(broad / sharp, 0.45,
                           "the broad band was eaten by the baseline fit")
        # and the drift must still be gone where there are no bands
        clear = flat.y[(flat.x > 2000) & (flat.x < 2200)]
        self.assertLess(abs(np.mean(clear)), 0.02)

    def test_a_broad_band_is_reported_as_strong_when_it_is(self):
        sp = synthetic([(3400, 0.55, 450), (1710, 1.0, 30)],
                       baseline=lambda x: 0.08 + 0.00004 * x)
        found = peaks.find_bands(prepare.baseline_als(sp))
        oh = [b for b in found if abs(b.position - 3400) < 60]
        self.assertTrue(oh, "the O-H band was not found at all")
        self.assertNotEqual(oh[0].strength, "weak")
        self.assertEqual(oh[0].shape, "broad")

    def test_noise_estimate_tracks_the_noise_added(self):
        for level in (0.001, 0.01):
            sp = synthetic([(1700, 1.0, 25)], noise=level, seed=1)
            got = prepare.noise_level(sp)
            # Tightened from 0.4 to 2.5: the scale-factor mistake the code
            # warns about is a factor of 2.2 and would have passed.
            self.assertGreater(got, level * 0.8)
            self.assertLess(got, level * 1.25)


class FindingBands(unittest.TestCase):

    def test_three_bands_are_found_at_the_right_places(self):
        sp = synthetic([(3400, 0.6, 300), (1700, 1.0, 25), (1100, 0.5, 40)])
        found = peaks.find_bands(sp)
        got = sorted(b.position for b in found)
        self.assertEqual(len(found), 3)
        for want, have in zip([1100, 1700, 3400], got):
            self.assertLess(abs(want - have), 5)

    def test_width_separates_a_broad_band_from_a_sharp_one(self):
        sp = synthetic([(3400, 0.8, 350), (1700, 0.8, 20)])
        by_pos = {round(b.position, -2): b for b in peaks.find_bands(sp)}
        self.assertEqual(by_pos[3400].shape, "broad")
        self.assertEqual(by_pos[1700].shape, "sharp")

    def test_relative_intensity_is_against_the_tallest_band(self):
        sp = synthetic([(1700, 1.0, 25), (1100, 0.25, 25)])
        found = sorted(peaks.find_bands(sp), key=lambda b: b.position)
        self.assertAlmostEqual(found[0].relative, 0.25, delta=0.05)
        self.assertAlmostEqual(found[1].relative, 1.0, delta=0.01)
        self.assertEqual(found[1].strength, "strong")
        self.assertEqual(found[0].strength, "medium")

    def test_works_on_transmittance_without_being_told(self):
        # The bands point down in transmittance. A finder that forgets to
        # convert reports the gaps instead, so this is the test that catches
        # the most damaging silent error in the whole module.
        sp = synthetic([(1700, 1.0, 25), (1100, 0.6, 30)])
        t = prepare.to_transmittance(sp)
        found = sorted(b.position for b in peaks.find_bands(t))
        self.assertEqual(len(found), 2)
        self.assertLess(abs(found[0] - 1100), 5)
        self.assertLess(abs(found[1] - 1700), 5)

    def test_noise_alone_produces_no_bands(self):
        x = np.arange(400.0, 4000.0, 1.0)
        y = np.random.default_rng(3).normal(0, 0.002, x.size)
        sp = sio.Spectrum(x, y, "absorbance")
        self.assertEqual(peaks.find_bands(sp), [])

    def test_a_flat_spectrum_produces_no_bands(self):
        x = np.arange(400.0, 4000.0, 1.0)
        sp = sio.Spectrum(x, np.full(x.size, 0.3), "absorbance")
        self.assertEqual(peaks.find_bands(sp), [])

    def test_real_bands_survive_realistic_noise(self):
        sp = synthetic([(3400, 0.6, 300), (1700, 1.0, 25), (1100, 0.5, 40)],
                       noise=0.004, seed=7)
        found = peaks.find_bands(sp)
        positions = sorted(b.position for b in found)
        for want in (1100, 1700, 3400):
            self.assertTrue(any(abs(want - p) < 8 for p in positions),
                            f"lost the band at {want}: found {positions}")

    def test_two_close_bands_are_not_merged(self):
        sp = synthetic([(2920, 0.8, 18), (2850, 0.7, 18)])
        found = peaks.find_bands(sp)
        self.assertEqual(len(found), 2)

    def test_minimum_separation_is_in_wavenumbers_not_points(self):
        # Same bands, half the point spacing: the answer must not change.
        coarse = synthetic([(2920, 0.8, 18), (2850, 0.7, 18)],
                           x=np.arange(400.0, 4000.0, 2.0))
        fine = synthetic([(2920, 0.8, 18), (2850, 0.7, 18)],
                         x=np.arange(400.0, 4000.0, 0.5))
        self.assertEqual(len(peaks.find_bands(coarse)),
                         len(peaks.find_bands(fine)))


if __name__ == "__main__":
    unittest.main(verbosity=2)
