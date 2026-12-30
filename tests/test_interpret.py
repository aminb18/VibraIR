"""Tests for the rule engine.

Each test builds a spectrum from the bands a named compound class actually
gives, and checks the program reaches the right conclusion. The expected
answers come from the chemistry, not from running the code and recording
whatever it said.
"""

import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import peaks
import interpret
from rules_data import ALL_RULES, COMBINATIONS


def spectrum_of(bands, noise=0.0, seed=0):
    """Absorbance spectrum from (centre, height, fwhm) triples."""
    x = np.arange(400.0, 4000.0, 1.0)
    y = np.zeros_like(x)
    for centre, height, fwhm in bands:
        sigma = fwhm / 2.3548200450309493
        y += height * np.exp(-0.5 * ((x - centre) / sigma) ** 2)
    if noise:
        y = y + np.random.default_rng(seed).normal(0, noise, x.size)
    return sio.Spectrum(x, y, "absorbance")


def read_of(bands, **kw):
    sp = spectrum_of(bands, **kw)
    return interpret.interpret(peaks.find_bands(sp))


def concluded(reading):
    return {c["concludes"] for c in reading.conclusions}


class RuleTableIsWellFormed(unittest.TestCase):

    def test_every_rule_has_the_required_fields(self):
        for rule in ALL_RULES:
            for field in ("id", "low", "high", "assigns", "confounders",
                          "source"):
                self.assertIn(field, rule, f"{rule.get('id')} lacks {field}")

    def test_every_rule_names_at_least_one_confounder(self):
        # The design rule for the whole program: an assignment offered
        # without its alternatives is how a reader ends up confidently wrong.
        for rule in ALL_RULES:
            self.assertTrue(rule["confounders"],
                            f"{rule['id']} names no confounder")

    def test_ranges_are_the_right_way_round_and_plausible(self):
        for rule in ALL_RULES:
            self.assertLess(rule["low"], rule["high"], rule["id"])
            self.assertGreaterEqual(rule["low"], 350, rule["id"])
            self.assertLessEqual(rule["high"], 4000, rule["id"])

    def test_rule_ids_are_unique(self):
        ids = [r["id"] for r in ALL_RULES]
        self.assertEqual(len(ids), len(set(ids)))

    def test_every_combination_refers_to_rules_that_exist(self):
        known = {r["id"] for r in ALL_RULES}
        for combo in COMBINATIONS:
            # A requirement may be a choice of several rules.
            needed = [r for need in combo["requires"]
                      for r in (need if isinstance(need, tuple) else (need,))]
            for ref in needed + combo["outranks"] + list(combo.get("unless", ())):
                self.assertIn(ref, known,
                              f"{combo['id']} refers to unknown rule {ref}")

    def test_no_combination_outranks_a_rule_it_requires(self):
        for combo in COMBINATIONS:
            overlap = set(combo["requires"]) & set(combo["outranks"])
            self.assertFalse(overlap, f"{combo['id']} outranks its own {overlap}")


class OrganicCompounds(unittest.TestCase):

    def test_carboxylic_acid_is_recognised(self):
        r = read_of([(3000, 0.45, 600),    # very broad acid O-H
                     (2950, 0.30, 60),
                     (1710, 1.00, 30),
                     (1420, 0.30, 45),
                     (1290, 0.40, 40)])
        self.assertIn("carboxylic acid", concluded(r))

    def test_a_ketone_is_not_called_an_acid(self):
        # Same carbonyl, no broad O-H. The program must not reach further
        # than the evidence.
        r = read_of([(2950, 0.40, 60), (1715, 1.00, 30), (1250, 0.30, 40)])
        self.assertNotIn("carboxylic acid", concluded(r))
        texts = [a.text for a in r.assignments]
        self.assertTrue(any("ketone" in t for t in texts))

    def test_the_acid_conclusion_supersedes_the_bare_ketone_guess(self):
        r = read_of([(3000, 0.45, 600), (1710, 1.00, 30), (1290, 0.40, 40)])
        ketone = [a for a in r.assignments if a.id == "CO_KETONE"]
        self.assertTrue(ketone)
        self.assertEqual(ketone[0].demoted_by, "carboxylic acid")

    def test_aldehyde_is_recognised_by_its_ch_doublet(self):
        r = read_of([(2950, 0.40, 60), (2820, 0.12, 25), (2720, 0.12, 25),
                     (1725, 1.00, 30)])
        self.assertIn("aldehyde", concluded(r))

    def test_amide_is_recognised_by_the_pair(self):
        r = read_of([(3300, 0.35, 120), (1650, 1.00, 45), (1550, 0.60, 45)])
        self.assertIn("amide", concluded(r))

    def test_nitro_group_needs_both_bands(self):
        both = read_of([(2950, 0.3, 60), (1530, 0.9, 40), (1350, 1.0, 40)])
        self.assertIn("nitro group", concluded(both))
        one = read_of([(2950, 0.3, 60), (1530, 0.9, 40)])
        self.assertNotIn("nitro group", concluded(one))

    def test_terminal_alkyne(self):
        r = read_of([(3300, 0.8, 20), (2950, 0.4, 60), (2120, 0.25, 20)])
        self.assertIn("terminal alkyne", concluded(r))

    def test_aromatic_ring_from_the_pair(self):
        r = read_of([(3050, 0.3, 40), (1600, 0.6, 30), (1480, 0.5, 30),
                     (730, 0.7, 30), (690, 0.6, 30)])
        self.assertIn("aromatic ring", concluded(r))


class InorganicMaterials(unittest.TestCase):

    def test_a_layered_double_hydroxide_is_recognised(self):
        # The spectrum Amin measures every week: structural hydroxyl, a
        # carbonate interlayer, water, and the metal-oxygen lattice.
        r = read_of([(3450, 0.80, 400),    # structural OH
                     (1630, 0.30, 70),     # interlayer water
                     (1360, 0.70, 90),     # carbonate
                     (870, 0.15, 40),      # carbonate out of plane
                     (650, 0.45, 80),      # M-O
                     (450, 0.50, 70)])     # M-O
        got = concluded(r)
        self.assertIn("layered hydroxide with interlayer carbonate", got)

    def test_metal_oxide_without_carbonate_is_not_called_carbonate(self):
        r = read_of([(3430, 0.5, 400), (1628, 0.25, 70),
                     (600, 0.8, 90), (440, 0.7, 80)])
        got = concluded(r)
        # This test is named for a metal oxide and used to demand that it be
        # called a hydroxide. An oxide with adsorbed water gives exactly
        # these bands, so the conclusion has to allow for it.
        self.assertTrue(any("metal hydroxide" in c and "oxide carrying adsorbed "
                            "water" in c for c in got), got)
        self.assertNotIn("layered hydroxide with interlayer carbonate", got)

    def test_nitrate_and_carbonate_are_both_offered_in_their_shared_region(self):
        # They overlap near 1384 and the program must not pick one silently.
        r = read_of([(3450, 0.8, 400), (1630, 0.3, 70), (1384, 0.9, 35),
                     (650, 0.4, 80)])
        here = [a.text for a in r.assignments
                if abs(a.band.position - 1384) < 25]
        self.assertTrue(any("nitrate" in t for t in here))
        self.assertTrue(any("carbonate" in t for t in here))


class Artefacts(unittest.TestCase):

    def test_atmospheric_co2_is_flagged_as_not_the_sample(self):
        r = read_of([(2950, 0.5, 60), (2349, 0.4, 20), (1715, 1.0, 30)])
        self.assertTrue(r.artefacts)
        self.assertTrue(any("carbon dioxide" in a.text for a in r.artefacts))

    def test_a_nitrile_is_not_mistaken_for_co2(self):
        r = read_of([(2950, 0.5, 60), (2240, 0.6, 20)])
        texts = [a.text for a in r.assignments]
        self.assertTrue(any("nitrile" in t for t in texts))
        self.assertFalse(any("carbon dioxide" in a.text for a in r.artefacts))


class Absences(unittest.TestCase):

    def test_no_carbonyl_is_reported(self):
        r = read_of([(2950, 1.0, 60), (1460, 0.4, 40), (1380, 0.3, 35)])
        self.assertTrue(any("No carbonyl" in t for t in r.absences))

    def test_a_carbonyl_present_means_no_such_statement(self):
        r = read_of([(2950, 0.5, 60), (1715, 1.0, 30)])
        self.assertFalse(any("No carbonyl" in t for t in r.absences))

    def test_a_dry_hydrocarbon_is_reported_as_having_no_oh(self):
        r = read_of([(2950, 1.0, 60), (1460, 0.4, 40)])
        self.assertTrue(any("No O-H or N-H" in t for t in r.absences))


class ContextFromTheWholeSpectrum(unittest.TestCase):

    def test_water_outranks_alkene_once_the_sample_reads_as_inorganic(self):
        # 1630 could be an alkene, an N-H bend or water. In a spectrum that
        # already reads as a layered hydroxide it is water, and a report
        # that puts alkene first is the kind that loses a reader's trust.
        r = read_of([(3450, 0.85, 420), (1630, 0.28, 75), (1362, 0.72, 95),
                     (650, 0.45, 85), (445, 0.52, 70)])
        here = [a for a in r.assignments if abs(a.band.position - 1630) < 20]
        self.assertTrue(here)
        self.assertIn("water", here[0].text)
        organic = [a for a in here if a.rule["family"] == "organic"]
        self.assertTrue(organic, "the organic candidates should still be offered")
        for a in organic:
            self.assertNotEqual(a.confidence, "likely")

    def test_the_demotion_says_why(self):
        r = read_of([(3450, 0.85, 420), (1630, 0.28, 75), (1362, 0.72, 95),
                     (650, 0.45, 85), (445, 0.52, 70)])
        organic = [a for a in r.assignments if a.rule["family"] == "organic"]
        self.assertTrue(any("reads as inorganic" in " ".join(a.reasons)
                            for a in organic))

    def test_an_organic_sample_is_not_demoted_by_its_own_conclusion(self):
        r = read_of([(3000, 0.45, 600), (2950, 0.3, 60), (1710, 1.0, 30),
                     (1290, 0.4, 40)])
        acid = [a for a in r.assignments if a.id == "CO_ACID"]
        self.assertTrue(acid)
        self.assertEqual(acid[0].confidence, "likely")

    def test_nothing_is_demoted_when_no_family_was_decided(self):
        r = read_of([(2950, 1.0, 60), (1460, 0.4, 40)])
        for a in r.assignments:
            self.assertFalse(any("reads as" in x for x in a.reasons))

    def test_a_partnerless_sulfone_is_not_offered_confidently(self):
        # One band at 1340 in an inorganic powder matched SO2 at full
        # confidence before the partner requirement was added.
        r = read_of([(3450, 0.85, 420), (1630, 0.28, 75), (1340, 0.72, 95),
                     (650, 0.45, 85)])
        so2 = [a for a in r.assignments if a.id == "SO2_ASYM"]
        self.assertTrue(so2, "the band did not match, so this tested nothing")
        for a in so2:
            self.assertEqual(a.confidence, "tentative")


class Honesty(unittest.TestCase):

    def test_every_assignment_carries_its_confounders(self):
        r = read_of([(3400, 0.6, 350), (1710, 1.0, 30), (1250, 0.4, 40)])
        for a in r.assignments:
            self.assertTrue(a.rule["confounders"],
                            f"{a.id} was offered with no alternatives")

    def test_a_band_of_the_wrong_shape_is_offered_with_lower_confidence(self):
        # A sharp band at 3400 is far more likely N-H than a hydrogen
        # bonded O-H, and the engine should say so by its confidence.
        sharp = read_of([(3400, 0.8, 20), (1500, 0.3, 40)])
        broad = read_of([(3400, 0.8, 350), (1500, 0.3, 40)])
        sharp_oh = [a for a in sharp.assignments if a.id == "OH_BONDED"]
        broad_oh = [a for a in broad.assignments if a.id == "OH_BONDED"]
        self.assertTrue(broad_oh)
        self.assertEqual(broad_oh[0].confidence, "likely")
        self.assertTrue(sharp_oh, "the sharp band was not offered as O-H at all")
        self.assertNotEqual(sharp_oh[0].confidence, "likely")

    def test_the_report_names_what_else_a_band_could_be(self):
        r = read_of([(3400, 0.7, 350), (1630, 0.3, 70), (600, 0.6, 90)])
        text = interpret.report(r)
        self.assertIn("could also be", text)

    def test_the_report_runs_without_error_on_an_empty_spectrum(self):
        r = interpret.interpret([])
        # This used to assert that an empty spectrum "RULES OUT" things. A
        # measurement that recorded nothing excludes nothing: that report told
        # a student with a blank disc that the sample held no carbonyl, no
        # O-H, no nitrile and no C-H.
        text = interpret.report(r)
        self.assertNotIn("RULES OUT", text)
        self.assertIn("nothing can be ruled out", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
