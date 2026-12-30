"""Tests for the written reading.

Mostly these check that the prose does not say something the structured
reading contradicts. Generated text is easy to make fluent and hard to
make honest, and a sentence that contradicts the table above it destroys
more trust than a missing feature ever would.
"""

import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import peaks
import interpret
import narrate


def read_of(bands, noise=0.003, seed=4):
    x = np.arange(400.0, 4000.0, 1.0)
    y = np.zeros_like(x)
    for c, h, w in bands:
        y += h * np.exp(-0.5 * ((x - c) / (w / 2.3548200450309493)) ** 2)
    y += np.random.default_rng(seed).normal(0, noise, x.size)
    return interpret.interpret(peaks.find_bands(sio.Spectrum(x, y, "absorbance")))


ACID = [(3000, .45, 600), (2950, .30, 60), (1710, 1.0, 30),
        (1420, .30, 45), (1290, .40, 40), (930, .25, 90)]
ALKANE = [(2950, 1.0, 60), (2870, .7, 55), (1465, .40, 40), (1378, .30, 35)]
LDH = [(3450, .85, 420), (1630, .28, 75), (1362, .72, 95),
       (872, .14, 40), (650, .45, 85), (445, .52, 70)]


class NoSelfContradiction(unittest.TestCase):

    def test_an_acid_is_not_said_to_rule_out_acids(self):
        # The absence test used to look only at peak positions. An acid
        # O-H is centred near 3000 and spans 2500 to 3300, so the program
        # concluded "carboxylic acid" and then announced that the spectrum
        # ruled out carboxylic acids, in the same paragraph.
        text = narrate.narrate(read_of(ACID))
        self.assertIn("carboxylic acid", text)
        self.assertNotIn("Rules out", text)

    def test_a_broad_band_counts_as_covering_the_region_it_spans(self):
        r = read_of(ACID)
        self.assertFalse(any("O-H or N-H" in a for a in r.absences))

    def test_a_narrow_band_does_not_cover_a_distant_region(self):
        # A hydrocarbon really has no O-H, and the program should say so.
        r = read_of(ALKANE)
        self.assertTrue(any("O-H or N-H" in a for a in r.absences))


class ArtefactsAreNotOverclaimed(unittest.TestCase):

    def test_a_plain_hydrocarbon_is_not_flagged_as_a_nujol_mull(self):
        # Nujol's bands are an alkane's bands. A rule that flags them
        # marks every hydrocarbon spectrum as contaminated.
        r = read_of(ALKANE)
        self.assertEqual(r.artefacts, [])
        self.assertNotIn("Nujol", narrate.narrate(r))

    def test_atmospheric_co2_is_still_flagged(self):
        r = read_of(LDH + [(2349, .10, 18)])
        text = narrate.narrate(r)
        self.assertIn("carbon dioxide", text)
        self.assertIn("not from the compound", text)


class TheProseSaysSomethingUseful(unittest.TestCase):

    def test_a_clear_sample_is_named_in_the_first_sentence(self):
        first = narrate.narrate(read_of(LDH)).split(".")[0]
        self.assertIn("layered hydroxide", first)

    def test_an_unclear_sample_is_admitted_rather_than_guessed(self):
        text = narrate.narrate(read_of([(1620, .5, 60), (1100, .6, 80)]))
        self.assertIn("No single compound class", text)

    def test_an_empty_spectrum_gets_an_honest_answer(self):
        text = narrate.narrate(interpret.interpret([]))
        self.assertIn("no bands", text)
        self.assertIn("did not work", text)

    def test_the_doubt_raised_is_a_real_alternative_not_a_synonym(self):
        # Structural hydroxyl against hydrogen-bonded O-H is the same bond
        # under two names. Raising it as a doubt wastes the reader.
        text = narrate.narrate(read_of(LDH))
        self.assertIn("to be careful about", text)
        sentence = text.split("to be careful about")[1].split(".")[0]
        pair = ("hydroxyl" in sentence and "O-H" in sentence)
        self.assertFalse(pair, f"synonym raised as a doubt: {sentence}")

    def test_the_acid_doubt_is_the_ketone_which_is_a_real_rival(self):
        text = narrate.narrate(read_of(ACID))
        self.assertIn("ketone", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
