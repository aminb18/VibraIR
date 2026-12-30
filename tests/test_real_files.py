"""The program on measured spectra, whose identity is known.

The files are not included: NIST holds rights in them. Get the collection
used in the audit, which includes files from the NIST Chemistry WebBook, with
    git clone https://github.com/nzhagen/jcamp
and point SPECTRA_REAL_FILES at its data/infrared_spectra folder.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import spectrum_io as sio
import prepare
import peaks
import interpret

FOLDER = os.environ.get("SPECTRA_REAL_FILES", "")

# What the compound contains, of the classes the program can name.
TRUTH = {
    "toluene": {"aromatic ring"}, "chlorobenzene": {"aromatic ring"},
    "m-xylene": {"aromatic ring"}, "ethyl benzene": {"aromatic ring"},
    "p-xylene": {"aromatic ring"}, "benzene": {"aromatic ring"},
    "ethanol2": {"alcohol"}, "ethanol": {"alcohol"}, "methanol": {"alcohol"},
    "1-butanol": {"alcohol"}, "isopropyl alcohol": {"alcohol"},
    "isopropanol_ASDF": {"alcohol"},
    "ethyl acetate": {"ester"}, "ethyl acrylate": {"ester"},
    "vinyl acetate": {"ester"},
    "acetone": set(), "2-butanone": set(), "acetonitrile": set(),
    "acrylonitrile": set(), "trans-butene": set(), "cis-butene": set(),
    "ammonia": set(), "ozone": set(), "sulfur dioxide": set(),
    "hydrogen sulfide": set(), "propane": set(), "n-heptane": set(),
    "carbon dioxide": set(), "water": set(), "1,2-dichloroethane": set(),
    "methyl tert-butyl ether": set(), "propylene oxide": set(),
}
MUST_BE_NAMED = ("toluene", "chlorobenzene", "m-xylene", "ethyl benzene",
                 "ethanol2")
HAS = {"carbonyl": {"acetone", "2-butanone", "ethyl acetate", "ethyl acrylate",
                    "vinyl acetate"},
       "nitrile": {"acetonitrile", "acrylonitrile"},
       "O-H": {n for n, t in TRUTH.items() if "alcohol" in t}
       | {"ammonia", "water"}}


@unittest.skipUnless(os.path.isdir(FOLDER), "SPECTRA_REAL_FILES is not set")
class MeasuredSpectra(unittest.TestCase):

    def read(self, name):
        raw = sio.read(os.path.join(FOLDER, name + ".jdx"))
        return interpret.interpret(
            peaks.find_bands(prepare.baseline_als(raw)))

    def test_no_compound_is_called_something_it_is_not(self):
        for name, truth in TRUTH.items():
            with self.subTest(name):
                said = {c["concludes"] for c in self.read(name).conclusions}
                self.assertLessEqual(said, truth)

    def test_the_clear_cases_are_named(self):
        for name in MUST_BE_NAMED:
            with self.subTest(name):
                said = {c["concludes"] for c in self.read(name).conclusions}
                self.assertEqual(said, TRUTH[name])

    def test_nothing_that_is_there_is_ruled_out(self):
        for group, owners in HAS.items():
            for name in owners:
                with self.subTest(name, group=group):
                    self.assertFalse(any(
                        a.startswith("No ") and group in a.split(".")[0]
                        for a in self.read(name).absences))

    def test_every_file_reads_or_is_refused_in_words(self):
        for name in sorted(os.listdir(FOLDER)):
            with self.subTest(name):
                try:
                    sp = sio.read(os.path.join(FOLDER, name))
                except sio.SpectrumError:
                    continue
                self.assertTrue((sp.x[1:] > sp.x[:-1]).all())


if __name__ == "__main__":
    unittest.main(verbosity=2)
