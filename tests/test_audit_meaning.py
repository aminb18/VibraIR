"""Regression tests from the audit: what the program claims about a sample.

Band positions are literature values for the named substance, rounded to the
nearest ten or so. Most of these failed on the
code as it was before the audit. The rest cover behaviour that worked but had
no test, or guard against a fix going too far.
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
from rules_data import ALL_RULES, ABSENCES, COMBINATIONS


def spectrum(bands, noise=0.001, seed=0, low=400.0, high=4000.0, step=1.0,
             gas=False):
    x = np.arange(low, high, step)
    y = np.random.default_rng(seed).normal(0, noise, x.size) if noise \
        else np.zeros_like(x)
    for centre, height, fwhm in bands:
        y += height * np.exp(-4 * np.log(2) * ((x - centre) / fwhm) ** 2)
    kw = {"gas": True} if gas else {}
    return sio.Spectrum(x, y, "absorbance", **kw)


def read(bands, **kw):
    return interpret.interpret(peaks.find_bands(spectrum(bands, **kw)))


def names(reading):
    return [c["concludes"] for c in reading.conclusions]


def says(reading, word):
    return any(word in n for n in names(reading))


# What each sample must not be called. Each one gives some of the bands of
# the thing it is not.
INNOCENT = {
    "silica gel, damp": (
        [(3430, .45, 400), (1635, .15, 70), (1095, 1.0, 120), (800, .25, 40),
         (467, .5, 40)], ["alcohol"]),
    "chalk in a damp KBr disc": (
        [(3440, .5, 350), (1630, .15, 70), (1425, 1.0, 110), (875, .4, 12),
         (712, .15, 8)], ["layered hydroxide", "metal hydroxide", "aromatic"]),
    "hexylamine": (
        [(3370, .12, 50), (3290, .10, 45), (2957, .75, 22), (2927, 1.0, 25),
         (2855, .7, 20), (1610, .35, 50), (1466, .45, 18), (1378, .2, 12),
         (815, .55, 110)], ["aromatic", "metal hydroxide"]),
    "sodium acetate": (
        [(1570, 1.0, 50), (1445, .75, 30), (1415, .6, 22), (1010, .15, 15),
         (925, .2, 15), (650, .4, 15)], ["aromatic", "nitro"]),
    "4-ethyltoluene": (
        [(3020, .3, 30), (2965, .8, 25), (2870, .4, 25), (1516, .5, 10),
         (1455, .5, 25), (1377, .2, 10), (815, 1.0, 12)], ["nitro"]),
    "acetone, liquid": (
        [(3005, .1, 20), (1715, 1.0, 22), (1420, .2, 25), (1363, .6, 12),
         (1222, .45, 15), (1092, .06, 12), (530, .25, 12)],
        ["ester", "acid", "sulfone"]),
    "long-chain ketone with a crowded C-H stretch": (
        [(2925, .9, 130), (1715, .9, 20), (1465, .3, 18), (1130, .1, 30)],
        ["carboxylic acid", "ester"]),
    "tert-butyl ester": (
        [(2978, .5, 25), (1735, 1.0, 20), (1367, .75, 12), (1255, .65, 25),
         (1150, .95, 25), (848, .25, 12)], ["sulfone"]),
    "urea-like solid with no amide II": (
        [(3440, .8, 60), (3345, .8, 60), (1680, 1.0, 40), (1625, .8, 35),
         (1465, .9, 45), (1150, .4, 30)], ["amide"]),
    "hydrocarbon with a trace of oxidation": (
        [(2925, 1.0, 230), (1712, .05, 25), (1465, .4, 20), (1378, .2, 12)],
        ["carboxylic acid"]),
    "gypsum": (
        [(3540, .5, 90), (3405, .55, 90), (1685, .15, 25), (1622, .35, 25),
         (1140, 1.0, 70), (1115, .9, 40), (670, .4, 15), (602, .5, 15)],
        ["alcohol", "sulfone"]),
    "ester in a damp KBr disc": (
        [(3440, .4, 350), (1635, .12, 80), (2960, .4, 25), (1740, 1.0, 20),
         (1240, .9, 30), (1050, .4, 20)], ["alcohol"]),
}


class InnocentSamplesAreLeftAlone(unittest.TestCase):

    def test_none_is_called_what_it_is_not(self):
        for sample, (bands, wrong) in INNOCENT.items():
            reading = read(bands)
            for word in wrong:
                with self.subTest(sample=sample, wrongly_called=word):
                    self.assertFalse(says(reading, word), names(reading))

    def test_nothing_innocent_is_called_contaminated(self):
        minerals = {
            "kaolinite": [(3695, .5, 12), (3669, .3, 12), (3652, .3, 12),
                          (3620, .5, 10), (1035, 1.0, 40), (1010, .9, 30),
                          (914, .6, 20), (540, .7, 30), (470, .8, 30)],
            "brucite": [(3698, 1.0, 14), (560, .6, 90), (440, .7, 80)],
            "BHT, a hindered phenol": [(3640, .5, 10), (2958, 1.0, 30),
                                       (1435, .6, 15), (1230, .4, 15)],
            "carbon dioxide itself": [(2360, 1.0, 22), (2338, .95, 22),
                                      (667, .6, 8)],
            "gypsum": INNOCENT["gypsum"][0],
        }
        for sample, bands in minerals.items():
            with self.subTest(sample):
                self.assertEqual([a.id for a in read(bands).artefacts], [])


class TheRealThingIsStillNamed(unittest.TestCase):
    """The other half: tightening must not silence a true answer.

    These guard against overcorrection. Most of them worked before.
    """

    CASES = {
        "carboxylic acid": [(3000, .45, 500), (1710, 1.0, 35), (1412, .3, 30),
                            (1290, .5, 45), (935, .3, 70)],
        "aldehyde": [(2960, .5, 40), (2820, .15, 35), (2720, .18, 32),
                     (1728, 1.0, 20)],
        "aldehyde ": [(3065, .15, 20), (2820, .25, 35), (2738, .25, 32),
                      (1703, 1.0, 18), (1598, .4, 10), (1204, .5, 12)],
        "amide": [(3300, .5, 90), (2950, .2, 40), (1652, 1.0, 45),
                  (1560, .8, 50), (1300, .3, 25)],
        "ester": [(2985, .3, 25), (1742, 1.0, 20), (1240, .95, 35),
                  (1048, .4, 20)],
        "nitro group": [(3080, .1, 20), (1523, 1.0, 20), (1347, .95, 14),
                        (852, .4, 10), (702, .5, 10)],
        "sulfone": [(3010, .1, 20), (1310, .95, 25), (1142, 1.0, 20),
                    (930, .3, 15)],
        "aromatic ring": [(3030, .3, 25), (1605, .3, 10), (1495, .5, 10),
                          (728, 1.0, 12), (694, .7, 10)],
        "terminal alkyne": [(3310, .7, 25), (2960, .9, 25), (2119, .15, 10),
                            (630, .8, 60)],
        "alcohol": [(3340, .8, 280), (2970, .6, 30), (1380, .2, 40),
                    (1050, 1.0, 25), (880, .3, 15)],
        "layered hydroxide with interlayer carbonate": [
            (3450, .8, 400), (1630, .3, 70), (1360, .7, 90), (650, .5, 80)],
    }

    def test_each_class_is_recognised(self):
        for name, bands in self.CASES.items():
            with self.subTest(name.strip()):
                self.assertTrue(says(read(bands), name.strip()),
                                names(read(bands)))

    def test_damp_oxide_is_not_flatly_called_a_hydroxide(self):
        r = read([(3420, .6, 380), (1630, .25, 65), (560, 1.0, 160)])
        self.assertTrue(any("oxide carrying adsorbed water" in n
                            for n in names(r)))

    def test_real_water_vapour_is_still_flagged(self):
        # Line positions of the strongest vapour lines. Worked before.
        lines = [(p, .1, 7) for p in (3854, 3838, 3821, 3802, 3750, 3736,
                                      3711, 3690, 3676, 3649, 3629)]
        r = read([(2950, 1.0, 40)] + lines)
        self.assertEqual({a.id for a in r.artefacts}, {"H2O_VAPOUR_HIGH"})


class ConclusionsAndExclusionsAgree(unittest.TestCase):

    # The words by which each exclusion would contradict each class.
    CLASHES = {"carboxylic acid": "carboxylic acid", "aldehyde": "aldehyde",
               "ester": "ester", "amide": "amide", "alcohol": "alcohol",
               "terminal alkyne": "alkyne"}

    def clashes(self, reading):
        excluded = " ".join(reading.absences)
        # the one sentence that mentions a class in order NOT to exclude it
        excluded = excluded.replace("Tertiary amines and amides", "")
        return [n for n in names(reading)
                if n in self.CLASHES and self.CLASHES[n] in excluded]

    def test_an_acid_whose_oh_stays_below_3100(self):
        r = read([(2925, .9, 130), (1700, .9, 25)])
        self.assertEqual(self.clashes(r), [])

    def test_an_amide_without_nh(self):
        r = read([(1650, 1.0, 40), (1550, .7, 40), (2950, .4, 40)])
        self.assertEqual(self.clashes(r), [])

    def test_random_spectra_never_contradict_themselves(self):
        # 170 of 3000 such spectra did.
        pool = [(3000, 600), (2950, 130), (3300, 20), (3400, 300), (1710, 30),
                (1650, 40), (1550, 40), (1745, 25), (1200, 40), (1100, 60),
                (2720, 25), (2120, 15), (600, 80), (1360, 60), (1530, 40),
                (1630, 60)]
        bad = []
        for seed in range(600):
            rng = np.random.default_rng(seed)
            chosen = rng.choice(len(pool), rng.integers(2, 8), replace=False)
            r = read([(pool[i][0] + rng.normal(0, 12), rng.uniform(.03, 1),
                       pool[i][1] * rng.uniform(.6, 1.5)) for i in chosen],
                     seed=seed, step=2.0)
            if self.clashes(r):
                bad.append((seed, names(r), r.absences))
        self.assertEqual(bad, [])

    def test_every_exclusion_guards_a_conclusion_that_exists(self):
        known = {c["id"] for c in COMBINATIONS}
        for gap in ABSENCES:
            self.assertLessEqual(set(gap["excludes"]), known)

    def test_two_classes_do_not_share_one_carbonyl(self):
        r = read([(1735, 1.0, 20), (2720, .2, 25), (2820, .2, 25),
                  (1150, .7, 40)])
        self.assertTrue(says(r, "aldehyde"))
        self.assertFalse(says(r, "ester"))


class NothingIsRuledOutWithoutLooking(unittest.TestCase):

    def test_a_region_that_was_not_measured(self):
        r = read([(700, 1.0, 40)], low=400, high=1500)
        self.assertEqual(r.absences, [])

    def test_a_blank_measurement(self):
        self.assertEqual(read([]).absences, [])

    def test_a_noisy_measurement(self):
        # Noise at 2 percent hides a weak nitrile, so its absence means
        # nothing. A carbonyl would still tower over it.
        r = read([(2950, 1.0, 60)], noise=0.02)
        self.assertFalse(any("nitrile" in a for a in r.absences))
        self.assertTrue(any("carbonyl" in a for a in r.absences))

    def test_a_weak_nitrile_is_not_ruled_out(self):
        # Seen at 1.2 percent, not listed because the list stops at 2.
        r = read([(1700, 1.0, 25), (2240, .012, 12)], noise=0.0002)
        self.assertFalse(any("nitrile" in a for a in r.absences))

    def test_tertiary_amines_are_not_ruled_out_by_a_missing_nh(self):
        r = read([(2970, 1.0, 40), (1070, .5, 25)])
        text = next(a for a in r.absences if "N-H" in a)
        self.assertIn("with hydrogen on the nitrogen", text)
        self.assertIn("not ruled out", text)

    def test_an_aldehyde_ch_counts_as_a_ch(self):
        r = read([(1725, 1.0, 20), (2720, .2, 25), (2820, .2, 25)])
        self.assertFalse(any("No C-H" in a for a in r.absences))


class EachRuleOnItsOwn(unittest.TestCase):

    def test_no_rule_matches_outside_its_range(self):
        # Worked before; had no test.
        for rule in ALL_RULES:
            for at in (rule["low"] - 3, rule["high"] + 3):
                with self.subTest(rule["id"], at=at):
                    got = interpret._match_one(peaks.Band(at, 1, 1.0, 300), rule)
                    self.assertIsNone(got)

    def test_a_strict_rule_refuses_the_wrong_shape(self):
        for rule in ALL_RULES:
            if rule.get("shape_required"):
                # A rule may allow several shapes. Pick a width that is
                # outside all of them, not just outside the first.
                allowed = rule["shape"]
                allowed = (allowed,) if isinstance(allowed, str) else allowed
                width = 10 if "broad" in allowed else 300
                if "sharp" not in allowed and "medium" not in allowed:
                    width = 10
                middle = (rule["low"] + rule["high"]) / 2
                with self.subTest(rule["id"]):
                    self.assertIsNone(interpret._match_one(
                        peaks.Band(middle, 1, 0.5, width), rule))

    def test_an_ordinary_ester_is_not_a_likely_anhydride(self):
        r = read([(1745, 1.0, 20), (1240, .9, 30)])
        for a in r.assignments:
            if "anhydride" in a.text:
                self.assertEqual(a.confidence, "tentative")

    def test_an_anhydride_pair_is_offered(self):
        r = read([(1820, 1.0, 25), (1755, .6, 25), (1100, .8, 50)])
        found = [a for a in r.assignments if "anhydride" in a.text]
        self.assertEqual(len(found), 2)
        self.assertTrue(all(a.confidence != "tentative" for a in found))

    def test_a_conjugated_ketone_is_offered_as_a_ketone(self):
        # Acetophenone, 1685: only acid and amide were offered.
        r = read([(1685, 1.0, 18), (1265, .8, 15)])
        self.assertTrue(any(a.id == "CO_KETONE" for a in r.assignments))

    def test_calcite_is_offered_as_a_carbonate(self):
        # 1425 fell outside the table altogether.
        r = read([(1425, 1.0, 100), (875, .4, 12), (712, .15, 8)])
        found = [a for a in r.assignments
                 if abs(a.band.position - 1425) < 5 and "carbonate" in a.text]
        self.assertTrue(found)
        self.assertEqual(found[0].confidence, "likely")


    def test_a_fat_at_720_is_given_the_right_alternative(self):
        # A measured butter spread was offered an aromatic ring or a metal
        # oxide at 721, and nothing else.
        r = read([(2922, 1.0, 34), (1743, 1.0, 20), (721, .27, 20)])
        here = [a for a in r.assignments if abs(a.band.position - 721) < 5]
        self.assertTrue(any("CH2 rocking" in c for a in here
                            for c in a.rule["confounders"]))


class EvidenceIsKeptToItsOwnBand(unittest.TestCase):

    def test_a_separate_ketone_is_not_superseded_by_an_ester(self):
        # A keto ester has two carbonyls. The ester explains one of them.
        r = read([(1748, 1.0, 14), (1715, .9, 14), (1240, .9, 30)])
        self.assertTrue(says(r, "ester"))
        ketone = [a for a in r.assignments
                  if a.id == "CO_KETONE" and a.band.position < 1730]
        self.assertTrue(ketone)
        self.assertIsNone(ketone[0].demoted_by)

    def test_an_alkene_beside_a_ring_is_not_superseded(self):
        # Styrene: the vinyl C=C at 1630 is not one of the ring bands.
        r = read([(3060, .3, 25), (1630, .3, 10), (1600, .2, 8),
                  (1495, .5, 8), (908, .8, 12), (775, 1.0, 14)])
        self.assertTrue(says(r, "aromatic"))
        alkene = [a for a in r.assignments if a.id == "CC_ALKENE"]
        self.assertTrue(alkene)
        self.assertIsNone(alkene[0].demoted_by)


class SpecialConditions(unittest.TestCase):

    ACETONE_GAS = [(3017, .05, 36), (2970, .26, 20), (1739, 1.0, 40),
                   (1366, .82, 30), (1218, .74, 21), (895, .05, 40)]

    def test_acetone_gas_is_not_an_ester(self):
        # Measured values from the NIST file, which was read as an ester.
        r = read(self.ACETONE_GAS, gas=True)
        self.assertFalse(says(r, "ester"))
        self.assertIn("gas", narrate.narrate(r))

    def test_vapour_lines_are_not_ring_bands(self):
        vapour = [(p, .3, 7) for p in (3854, 3838, 3821, 3802, 3750, 3736)]
        r = read(vapour + [(3050, .5, 30), (1600, .8, 10), (1475, .8, 10)])
        self.assertFalse(says(r, "aromatic"))


class TheProse(unittest.TestCase):

    def test_every_conclusion_is_mentioned(self):
        # Only the first and last were, with the rest dropped unseen.
        r = read([(3300, .5, 90), (3060, .3, 25), (1742, 1.0, 14),
                  (1655, 1.0, 20), (1600, .5, 10), (1550, .8, 25),
                  (1495, .6, 10), (1240, .9, 30)])
        self.assertGreaterEqual(len(names(r)), 3)
        text = narrate.narrate(r)
        for name in names(r):
            self.assertIn(name, text)

    def test_a_layered_hydroxide_is_named_once_and_specifically(self):
        text = narrate.narrate(read([(3450, .8, 400), (1630, .3, 70),
                                     (1360, .7, 90), (650, .5, 80)]))
        self.assertTrue(text.startswith(
            "This reads as a layered hydroxide with interlayer carbonate."))

    def test_organic_and_inorganic_together_are_questioned(self):
        r = read([(3450, .9, 300), (1645, .4, 40), (3060, .3, 25),
                  (1600, .5, 10), (1495, .6, 10), (650, 1.0, 80)])
        self.assertEqual({c["implies"] for c in r.conclusions},
                         {"organic", "inorganic"})
        self.assertIn("mixture or a hybrid", narrate.narrate(r))


if __name__ == "__main__":
    unittest.main(verbosity=2)
