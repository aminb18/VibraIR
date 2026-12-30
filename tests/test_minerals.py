"""The program against measured mineral spectra.

Everything else in this suite is synthetic: bands placed by hand at
positions taken from the literature. These are real measurements — ATR
infrared spectra from the RRUFF project, included in `tests/real` with
their original headers naming the sample and its confirmed identity.

They matter more than the synthetic tests because they are the only
place the inorganic rules meet data nobody tuned them on. Every defect
listed below was found by running these files, not by reading the code:

  - all 830 RRUFF files were refused outright, because the reader sent
    anything with ##KEY=VALUE headers to the JCAMP parser and never
    fell back when the file turned out to hold plain columns
  - brucite, portlandite and eight calcites were named as nothing,
    because the only hydroxide conclusion demanded interlayer water and
    there was no carbonate-mineral conclusion at all
  - measured hydrotalcite came out as anhydrous as well as hydrated,
    because its interlayer water band sits at 1591 and the rule began
    at 1600
  - brucite's metal-oxygen band sits at 391, below the rule's floor
"""

import glob
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import prepare
import peaks
import interpret

REAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "real")


def mineral(name):
    hits = sorted(glob.glob(os.path.join(REAL, name + "__*")))
    if not hits:
        raise unittest.SkipTest(f"no measured spectrum for {name}")
    return hits


def read_one(path):
    return interpret.interpret(
        peaks.find_bands(prepare.baseline_als(sio.read(path))))


def concluded(reading):
    return [c["concludes"] for c in reading.conclusions]


class TheFilesCanBeRead(unittest.TestCase):

    def test_every_included_file_opens(self):
        files = sorted(glob.glob(os.path.join(REAL, "*.txt")))
        self.assertTrue(files, "the measured spectra are missing")
        for path in files:
            with self.subTest(os.path.basename(path).split("__")[0]):
                sp = sio.read(path)
                self.assertGreater(sp.x.size, 500)

    def test_headers_do_not_make_it_a_jcamp_file(self):
        # These carry ##NAMES=, ##RRUFFID= and so on, then plain comma
        # separated pairs. Treating the headers as proof of JCAMP and
        # refusing when no data block follows locked out every one.
        sp = sio.read(mineral("Hydrotalcite")[0])
        self.assertEqual(sp.kind, "absorbance")
        self.assertGreater(sp.x.max(), 3500)


class WhatTheMineralsAre(unittest.TestCase):
    """Each of these has an identity confirmed by X-ray diffraction."""

    def test_hydrotalcite_is_a_carbonate_layered_hydroxide(self):
        # The mineral form of the material this program was written for.
        got = concluded(read_one(mineral("Hydrotalcite")[0]))
        self.assertTrue(any("interlayer carbonate" in c for c in got), got)

    def test_hydrotalcite_is_not_called_anhydrous(self):
        got = concluded(read_one(mineral("Hydrotalcite")[0]))
        self.assertNotIn("anhydrous metal hydroxide", got)

    def test_brucite_is_an_anhydrous_hydroxide(self):
        for path in mineral("Brucite"):
            with self.subTest(os.path.basename(path).split("__")[1]):
                got = concluded(read_one(path))
                self.assertTrue(any("anhydrous metal hydroxide" in c
                                    for c in got), got)

    def test_the_hydroxide_claim_stays_open_about_wet_oxides(self):
        # Infrared cannot separate a structural hydroxyl from moisture on
        # an oxide surface. Measured against 825 confirmed formulas the
        # wrong answers were almost all bare oxides with water vapour in
        # the beam, so the conclusion names both readings rather than
        # asserting the one it cannot prove.
        got = concluded(read_one(mineral("Brucite")[0]))
        claim = [c for c in got if "anhydrous" in c][0]
        self.assertIn("surface hydroxyl", claim)

    def test_calcite_is_a_carbonate_mineral(self):
        for path in mineral("Calcite"):
            with self.subTest(os.path.basename(path).split("__")[1]):
                self.assertIn("carbonate mineral", concluded(read_one(path)))

    def test_other_carbonates_are_recognised_too(self):
        for name in ("Dolomite", "Aragonite", "Malachite"):
            try:
                paths = mineral(name)
            except unittest.SkipTest:
                continue
            with self.subTest(name):
                self.assertIn("carbonate mineral", concluded(read_one(paths[0])))


class WhatTheyAreNot(unittest.TestCase):
    """False positives matter more here than misses."""

    def test_no_carbonate_is_called_a_layered_hydroxide(self):
        for name in ("Calcite", "Dolomite", "Aragonite"):
            try:
                paths = mineral(name)
            except unittest.SkipTest:
                continue
            for path in paths:
                with self.subTest(os.path.basename(path).split("__")[0]):
                    for c in concluded(read_one(path)):
                        self.assertNotIn("layered hydroxide", c)

    def test_nitrate_is_not_called_a_carbonate_mineral(self):
        for path in mineral("Nitratine"):
            with self.subTest(os.path.basename(path).split("__")[1]):
                self.assertNotIn("carbonate mineral", concluded(read_one(path)))

    def test_gypsum_is_not_called_a_hydroxide(self):
        for path in mineral("Gypsum"):
            with self.subTest(os.path.basename(path).split("__")[1]):
                for c in concluded(read_one(path)):
                    self.assertNotIn("hydroxide", c)

    def test_nothing_measured_is_called_an_organic_compound(self):
        organic = ("carboxylic acid", "ester", "aldehyde", "amide",
                   "nitro group", "terminal alkyne", "sulfone")
        for path in sorted(glob.glob(os.path.join(REAL, "*.txt"))):
            with self.subTest(os.path.basename(path).split("__")[0]):
                for c in concluded(read_one(path)):
                    for word in organic:
                        self.assertNotIn(word, c)


if __name__ == "__main__":
    unittest.main(verbosity=2)
