"""Regression tests from the audit: reading files, preparing, finding bands.

Most of these failed on the
code as it was before the audit. The rest cover behaviour that worked but had
no test, or guard against a fix going too far.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import prepare
import peaks
import plotting


def band(x, centre, height, fwhm):
    return height * np.exp(-4 * np.log(2) * ((x - centre) / fwhm) ** 2)


def spectrum(bands, step=1.0, noise=0.0, seed=0, low=400.0, high=4000.0):
    x = np.arange(low, high, step)
    y = sum((band(x, *b) for b in bands), np.zeros_like(x))
    if noise:
        y = y + np.random.default_rng(seed).normal(0, noise, x.size)
    return sio.Spectrum(x, y, "absorbance")


class FileCase(unittest.TestCase):

    def write(self, text, suffix=".jdx", encoding="latin-1"):
        fd, path = tempfile.mkstemp(suffix=suffix)
        with os.fdopen(fd, "w", encoding=encoding) as fh:
            fh.write(text)
        self.addCleanup(os.unlink, path)
        return path


# ------------------------------------------------------- a JCAMP encoder
# Written from the published rules of the format and sharing nothing with the
# decoder, so that agreement between the two means something.

def _lead(n, positive, zero, negative):
    s = str(abs(n))
    if n == 0:
        return zero
    return (positive if n > 0 else negative)[int(s[0]) - 1] + s[1:]


def sqz(n):
    return _lead(n, "ABCDEFGHI", "@", "abcdefghi")


def dif(n):
    return _lead(n, "JKLMNOPQR", "%", "jklmnopqr")


def dup(n):
    s = str(n)
    return "STUVWXYZs"[int(s[0]) - 1] + s[1:]


def encode(xs, ys, form, per_line=8):
    """Data lines for whole-number x and y in one of the format's forms."""
    lines, start = [], 0
    while start < len(ys):
        row = ys[start:start + per_line]
        if form == "FIX":
            lines.append(" ".join(map(str, [xs[start], *row])))
        elif form == "PAC":
            lines.append(str(xs[start]) + "".join(f"{v:+d}" for v in row))
        elif form == "SQZ":
            lines.append(str(xs[start]) + "".join(map(sqz, row)))
        else:
            steps = [b - a for a, b in zip(row, row[1:])]
            body, i = "", 0
            while i < len(steps):
                run = 1
                while form == "DIFDUP" and i + run < len(steps) \
                        and steps[i + run] == steps[i]:
                    run += 1
                body += dif(steps[i]) + (dup(run) if run > 1 else "")
                i += run
            lines.append(str(xs[start]) + sqz(row[0]) + body)
            if len(row) > 1 and start + per_line < len(ys) + 1:
                start += len(row) - 1        # the last value is restated
                if start == len(ys) - 1:
                    lines.append(str(xs[start]) + sqz(ys[start]))
                    break
                continue
        start += per_line
    return "\n".join(lines)


def jcamp(body, form="(X++(Y..Y))", **headers):
    head = {"TITLE": "t", "DATA TYPE": "INFRARED SPECTRUM", "XUNITS": "1/CM",
            "YUNITS": "ABSORBANCE", "XFACTOR": 1, "YFACTOR": 1}
    head.update(headers)
    return ("\n".join(f"##{k}={v}" for k, v in head.items() if v is not None)
            + f"\n##XYDATA={form}\n{body}\n##END=\n")


class EveryJcampEncodingGivesTheSameSpectrum(FileCase):

    def test_the_five_forms_agree(self):
        # Values up to 60000 so that every leading digit occurs. A leading 5
        # is written E, and "400E12" used to be read as 4e14 with the first
        # value lost. Real difference-coded files were refused because of it.
        rng = np.random.default_rng(5)
        ys = [int(v) for v in rng.integers(-60000, 60000, 300)]
        ys[40:60] = [500] * 20                   # a flat run, for DUP
        xs = list(range(400, 700))
        for form in ("FIX", "PAC", "SQZ", "DIF", "DIFDUP"):
            with self.subTest(form):
                sp = sio.read(self.write(jcamp(
                    encode(xs, ys, form), FIRSTX=400, LASTX=699, NPOINTS=300)))
                np.testing.assert_allclose(sp.y, ys)
                np.testing.assert_allclose(sp.x, xs)

    def test_a_corrupted_difference_line_is_refused(self):
        # The restated value exists to catch this. It used to be kept as one
        # extra point, shifting the rest of the spectrum along the axis.
        ys = [100 + 3 * i for i in range(60)]
        lines = encode(list(range(400, 460)), ys, "DIF").splitlines()
        lines[3] = lines[3].replace("A", "B", 1)
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self.write(jcamp("\n".join(lines))))
        self.assertIn("consistency check", str(cm.exception))

    def test_unreadable_characters_are_not_skipped(self):
        body = "\n".join(f"{400 + i} 1 2" for i in range(20)) + "\n420 1 &&2"
        with self.assertRaises(sio.SpectrumError):
            sio.read(self.write(jcamp(body)))

    def test_a_missing_value_mark_drops_the_point_and_says_so(self):
        body = "\n".join(f"{400 + 3 * i}A1B2C3" for i in range(20))
        body = body.replace("403A1B2C3", "403A1?C3")
        sp = sio.read(self.write(jcamp(body, FIRSTX=400, LASTX=459)))
        self.assertEqual(sp.x.size, 59)
        self.assertNotIn(404.0, sp.x)
        self.assertTrue(any("missing" in n for n in sp.notes))


class JcampHeaders(FileCase):

    BODY = "\n".join(f"{800 + 4 * i} 1 2" for i in range(50))

    def test_firstx_is_already_in_real_units(self):
        # XFACTOR scales the figures in the data block only. Applying it to
        # FIRSTX as well moved a 400-499 spectrum to 200-250.
        body = "\n".join(f"{800 + 4 * i} 1 2" for i in range(50))
        sp = sio.read(self.write(jcamp(body, XFACTOR=0.5, FIRSTX=400, LASTX=499)))
        self.assertAlmostEqual(sp.x[0], 400.0)
        self.assertAlmostEqual(sp.x[-1], 499.0)

    def test_wavenumber_as_a_unit_name_is_not_micrometres(self):
        # The word contains "UM", and x was replaced by 10000/x.
        sp = sio.read(self.write(jcamp(self.BODY, XUNITS="Wavenumber",
                                       FIRSTX=800, LASTX=998)))
        self.assertAlmostEqual(sp.x[0], 800.0)
        self.assertEqual(sp.xunit, "cm-1")

    def test_micrometres_are_converted(self):
        # Worked before; had no test. 10 um is 1000 cm-1 by definition.
        body = "\n".join(f"{(500 + 5 * i) / 100} 1" for i in range(101))
        sp = sio.read(self.write(jcamp(body, XUNITS="MICROMETERS",
                                       FIRSTX=5, LASTX=10)))
        self.assertAlmostEqual(sp.x[0], 1000.0)
        self.assertAlmostEqual(sp.x[-1], 2000.0)

    def test_nanometres_are_kept_and_recorded(self):
        sp = sio.read(self.write(jcamp(self.BODY, XUNITS="NANOMETERS",
                                       **{"DATA TYPE": "UV/VIS SPECTRUM"})))
        self.assertEqual(sp.xunit, "nm")

    def test_a_range_that_disagrees_with_the_data_is_not_believed(self):
        sp = sio.read(self.write(jcamp(self.BODY, FIRSTX=4000, LASTX=400)))
        self.assertAlmostEqual(sp.x[0], 800.0)
        self.assertAlmostEqual(sp.x[-1], 998.0)
        self.assertTrue(any("does not match" in n for n in sp.notes))

    def test_without_a_declared_range_every_point_gets_its_place(self):
        body = encode(list(range(400, 460)), [10 + i for i in range(60)], "DIF")
        sp = sio.read(self.write(jcamp(body)))
        np.testing.assert_allclose(sp.x, np.arange(400, 460))

    def test_paired_points_are_read_as_pairs(self):
        # (XY..XY) data was read as one x followed by many y, mixing the
        # wavenumbers in with the absorbances.
        x = np.arange(400, 460)
        body = "\n".join(f"{a}, {a / 1000}; {a + 1}, {(a + 1) / 1000}"
                         for a in x[::2])
        sp = sio.read(self.write(jcamp(body, form="(XY..XY)")))
        np.testing.assert_allclose(sp.x, x)
        np.testing.assert_allclose(sp.y, x / 1000)

    def test_an_empty_title_does_not_swallow_the_next_line(self):
        sp = sio.read(self.write(jcamp(self.BODY, TITLE="")))
        self.assertEqual(sp.title, "")

    def test_comments_are_not_part_of_a_value(self):
        sp = sio.read(self.write(jcamp(self.BODY, YFACTOR="0.5 $$ scale")))
        self.assertAlmostEqual(sp.y[0], 0.5)

    def test_headers_come_from_the_block_that_holds_the_data(self):
        first = jcamp(self.BODY, TITLE="one", YFACTOR=0.5)
        second = jcamp(self.BODY, TITLE="two", YFACTOR=9)
        text = "##TITLE=folder\n##DATA TYPE=LINK\n##BLOCKS=2\n" + first + second
        sp = sio.read(self.write(text + "##END=\n"))
        self.assertEqual(sp.title, "one")
        self.assertAlmostEqual(sp.y[0], 0.5)
        self.assertTrue(any("2 spectra" in n for n in sp.notes))

    def test_a_truncated_file_is_noted(self):
        sp = sio.read(self.write(jcamp(self.BODY, NPOINTS=500)))
        self.assertTrue(any("500" in n and "100" in n for n in sp.notes))

    def test_other_techniques_are_refused_by_name(self):
        for kind in ("NMR SPECTRUM", "MASS SPECTRUM", "RAMAN SPECTRUM"):
            with self.subTest(kind), self.assertRaises(sio.SpectrumError) as cm:
                sio.read(self.write(jcamp(self.BODY, **{"DATA TYPE": kind})))
            self.assertIn(kind, str(cm.exception))

    def test_a_header_that_should_be_a_number_is_named(self):
        # Showed a Python traceback.
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self.write(jcamp(self.BODY, YFACTOR="N/A")))
        self.assertIn("YFACTOR", str(cm.exception))

    def test_small_percent_transmittance_is_scaled(self):
        # A sample transmitting under 2 percent was read as a fraction.
        body = "\n".join(f"{800 + 4 * i} 1.5 1.0" for i in range(50))
        sp = sio.read(self.write(jcamp(body, YUNITS="% TRANSMITTANCE")))
        self.assertAlmostEqual(sp.y[0], 0.015)

    def test_a_gas_is_recognised(self):
        self.assertTrue(sio.read(self.write(jcamp(self.BODY, STATE="gas"))).gas)
        self.assertFalse(sio.read(self.write(jcamp(self.BODY, STATE="LIQUID"))).gas)


class TextFiles(FileCase):

    def test_decimal_commas(self):
        # "4000,5;0,98" was read as x = 4000, y = 5.
        for sep in (";", "\t", " "):
            rows = [f"{400.5 + i:.1f}{sep}{0.01 * i + 0.123:.3f}".replace(".", ",")
                    for i in range(40)]
            with self.subTest(sep=sep):
                sp = sio.read(self.write("\n".join(rows), ".csv"))
                self.assertAlmostEqual(sp.x[0], 400.5)
                self.assertAlmostEqual(sp.y[0], 0.123)

    def test_commas_for_both_jobs_are_refused(self):
        rows = "\n".join(f"{400 + i},5,0,{100 + i}" for i in range(40))
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self.write(rows, ".csv"))
        self.assertIn("decimal", str(cm.exception))

    def test_comma_with_a_space_still_separates_columns(self):
        # Worked before; guards the decimal comma rule.
        rows = "\n".join(f"{400 + i}, {0.01 * i:.2f}" for i in range(40))
        sp = sio.read(self.write(rows, ".csv"))
        self.assertAlmostEqual(sp.y[1], 0.01)

    def test_a_jcamp_file_named_txt_is_read_as_jcamp(self):
        # One value per line was kept and the rest thrown away.
        path = self.write(jcamp("\n".join(f"{400 + 2 * i} {i} {i + 1}"
                                          for i in range(50))), ".txt")
        self.assertEqual(sio.read(path).x.size, 100)

    def test_strongly_absorbing_percent_transmittance(self):
        # Its median is low, so it was taken for an absorbance of 90.
        x = np.arange(400, 2000)
        t = np.where(x < 1300, 5.0, 90.0)
        rows = "\n".join(f"{a},{b}" for a, b in zip(x, t))
        self.assertEqual(sio.read(self.write(rows, ".csv")).kind, "transmittance")

    def test_absorbance_on_a_raised_baseline(self):
        # A flat offset of 0.7 made it "transmittance", bands upside down.
        x = np.arange(400.0, 4000.0)
        y = 0.7 + band(x, 1700, 0.5, 30)
        rows = "\n".join(f"{a},{b:.5f}" for a, b in zip(x, y))
        sp = sio.read(self.write(rows, ".csv"))
        self.assertEqual(sp.kind, "absorbance")
        self.assertTrue(sp.guessed)

    def test_a_column_that_is_not_an_axis_is_refused(self):
        rng = np.random.default_rng(1)
        rows = "\n".join(f"{a:.4f},{b:.4f}" for a, b in rng.random((50, 2)))
        with self.assertRaises(sio.SpectrumError) as cm:
            sio.read(self.write(rows, ".csv"))
        self.assertIn("order", str(cm.exception))

    def test_a_byte_order_mark_does_not_cost_the_first_point(self):
        rows = "\n".join(f"{400 + i},{0.01 * i:.2f}" for i in range(40))
        sp = sio.read(self.write(rows, ".csv", encoding="utf-8-sig"))
        self.assertEqual(sp.x.size, 40)


class BaselineDefaults(unittest.TestCase):

    def test_a_400_wide_band_survives_at_any_point_spacing(self):
        # At 0.25 cm-1 spacing 39 percent of this band was removed.
        for step in (0.25, 0.5, 1.0, 2.0, 4.0):
            sp = spectrum([(3400, 0.6, 400), (1710, 1.0, 30)], step=step)
            sp = sp.with_y(sp.y + 0.08 + 0.00004 * sp.x, "absorbance")
            flat = prepare.baseline_als(sp)
            kept = flat.y[np.argmin(np.abs(flat.x - 3400))] / 0.6
            clear = flat.y[(flat.x > 1900) & (flat.x < 2300)]
            with self.subTest(step=step):
                self.assertGreater(kept, 0.95)
                self.assertLess(np.max(np.abs(clear)), 0.005)


class SmoothingAndNoise(unittest.TestCase):

    def test_smoothing_does_not_turn_noise_into_bands(self):
        # Over a hundred "bands" appeared in pure noise with Smooth ticked.
        for seed in range(5):
            sp = spectrum([], noise=0.002, seed=seed)
            self.assertEqual(peaks.find_bands(prepare.smooth(sp)), [])

    def test_oversampled_noise_is_not_bands(self):
        # A real instrument samples finer than it resolves.
        for seed in range(5):
            sp = spectrum([], noise=0.002, seed=seed)
            y = np.convolve(sp.y, np.ones(5) / 5, "same")
            self.assertEqual(peaks.find_bands(sp.with_y(y, "absorbance")), [])

    def test_noise_beside_one_band_is_not_more_bands(self):
        extra = sum(len(peaks.find_bands(
            spectrum([(1700, 1.0, 25)], noise=0.01, seed=s))) - 1
            for s in range(40))
        self.assertEqual(extra, 0)

    def test_smoothing_keeps_a_band_at_coarse_spacing(self):
        # Eleven points at 4 cm-1 are 44 cm-1 and cut this band to 0.74.
        sp = spectrum([(1700, 1.0, 16)], step=4.0)
        self.assertGreater(prepare.smooth(sp).y.max(), 0.80)

    def test_smoothing_needs_enough_points(self):
        # Worked before; had no test.
        sp = spectrum([(1700, 1.0, 20)], low=1690, high=1705)
        with self.assertRaises(sio.SpectrumError):
            prepare.smooth(sp, window=100)

    def test_a_saturated_band_stays_one_band(self):
        # Below 1 percent transmittance only noise is left, and its logarithm
        # split the top of the band into several.
        for seed in range(10):
            sp = spectrum([(1700, 4.0, 40), (1200, 0.6, 40)])
            t = 10.0 ** -sp.y + np.random.default_rng(seed).normal(
                0, 0.002, sp.y.size)
            raw = sio.Spectrum(sp.x, t, "transmittance")
            flat = prepare.baseline_als(raw)
            self.assertEqual(len(peaks.find_bands(flat)), 2)
            self.assertTrue(any("SATURATED" in n for n in flat.notes))


class FindingBands(unittest.TestCase):

    def test_a_narrow_band_is_found_at_coarse_spacing(self):
        # A nitrile 8 cm-1 wide vanished at 4 cm-1 spacing, after which the
        # report said there was no nitrile.
        for step in (1.0, 2.0, 3.0, 4.0):
            found = peaks.find_bands(
                spectrum([(1700, 1.0, 25), (2240, 0.5, 8)], step=step))
            self.assertTrue(any(abs(b.position - 2240) < 5 for b in found), step)

    def test_a_feature_too_weak_to_list_is_remembered(self):
        found = peaks.find_bands(spectrum([(1700, 1.0, 25), (2240, 0.01, 12)]))
        self.assertEqual([round(b.position) for b in found], [1700])
        self.assertEqual([round(b.position) for b in found.faint], [2240])

    def test_width_is_right_on_an_uneven_axis(self):
        # Even steps in micrometres are uneven in wavenumbers. Using one
        # typical step for all gave 43 here.
        x = 1e4 / np.linspace(2.5, 25, 4000)[::-1]
        sp = sio.Spectrum(x, band(x, 700, 1.0, 40), "absorbance")
        self.assertAlmostEqual(peaks.find_bands(sp)[0].fwhm, 40, delta=1)


class Drawing(unittest.TestCase):
    """plotting.py had no tests at all."""

    def test_infrared_runs_from_high_to_low(self):
        ax = plotting.plot_spectrum(spectrum([(1700, 1.0, 30)]))
        left, right = ax.get_xlim()
        self.assertGreater(left, right)
        self.assertIn("Wavenumber", ax.get_xlabel())

    def test_uvvis_runs_from_low_to_high_in_nanometres(self):
        sp = spectrum([(500, 1.0, 30)], low=300, high=900)
        ax = plotting.plot_spectrum(sp, wavelength=True)
        left, right = ax.get_xlim()
        self.assertLess(left, right)
        self.assertIn("nm", ax.get_xlabel())

    def test_labels_are_the_strongest_bands(self):
        sp = spectrum([(1700, 1.0, 30), (1200, 0.5, 30), (800, 0.2, 30)])
        ax = plotting.plot_spectrum(sp, bands=peaks.find_bands(sp), label_count=2)
        self.assertEqual({t.get_text() for t in ax.texts}, {"1700", "1200"})

    def test_band_table_lists_every_band_and_its_width(self):
        text = plotting.bands_table(peaks.find_bands(
            spectrum([(1700, 1.0, 30), (1200, 0.5, 60)])))
        rows = [line.split() for line in text.splitlines()[1:]]
        self.assertEqual([(r[0], r[2]) for r in rows],
                         [("1700", "30"), ("1200", "60")])

    def test_save_plot_writes_an_image(self):
        with tempfile.TemporaryDirectory() as folder:
            path = plotting.save_plot(spectrum([(1700, 1.0, 30)]),
                                      os.path.join(folder, "a.png"))
            with open(path, "rb") as fh:
                self.assertEqual(fh.read(4), b"\x89PNG")


if __name__ == "__main__":
    unittest.main(verbosity=2)
