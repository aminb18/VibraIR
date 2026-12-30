"""The window itself, driven without a person.

Skipped where there is no tkinter or no display. On Linux without a screen:
    xvfb-run -a python -m pytest tests/test_app.py
"""

import os
import sys
import tempfile
import inspect
import re
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import tkinter as tk
    tk.Tk().destroy()
    import app
    WHY_NOT = None
except (ImportError, RuntimeError) as exc:       # tk.TclError is a RuntimeError
    WHY_NOT = str(exc)
except Exception as exc:                         # older Pythons: no such base
    if type(exc).__name__ != "TclError":
        raise
    WHY_NOT = str(exc)


@unittest.skipIf(WHY_NOT, f"no window can be opened: {WHY_NOT}")
class TheWindow(unittest.TestCase):

    def setUp(self):
        self.root = tk.Tk()
        self.root.report_callback_exception = self.fail_on_callback
        self.addCleanup(self.root.destroy)
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = folder.name
        self.errors = []
        patch = mock.patch.object(app.messagebox, "showerror",
                                  lambda _title, text: self.errors.append(text))
        patch.start()
        self.addCleanup(patch.stop)
        self.app = app.App(self.root)
        self.root.update()

        x = np.arange(400.0, 4000.0, 2.0)
        self.ester = self.write("ester.csv", x, sum(
            h * np.exp(-4 * np.log(2) * ((x - c) / w) ** 2) for c, h, w in
            ((2980, .3, 30), (1742, 1, 20), (1240, .95, 35), (1050, .4, 20))))
        self.alkane = self.write("alkane.csv", x, sum(
            h * np.exp(-4 * np.log(2) * ((x - c) / w) ** 2) for c, h, w in
            ((2925, 1, 40), (1465, .3, 15))))
        nm = np.linspace(300, 900, 601)
        energy = 1239.841984 / nm
        a = 2 * np.clip(energy - 2.4, 0, None) ** 0.5 / energy
        self.uv = self.write("film.csv", nm, 100 * 10 ** -a)
        self.bad = os.path.join(self.folder, "bad.csv")
        with open(self.bad, "w") as fh:
            fh.write("this is\nnot a spectrum\n")

    def fail_on_callback(self, _kind, exc, _trace):
        self.errors.append(f"callback raised {exc!r}")

    def write(self, name, x, y):
        path = os.path.join(self.folder, name)
        np.savetxt(path, np.column_stack([x, y]), delimiter=",")
        return path

    def open(self, path):
        with mock.patch.object(app.filedialog, "askopenfilename",
                               lambda **_: path):
            self.app.open_file()
        self.root.update()

    def reading(self):
        return self.app.reading_box.get("1.0", "end")

    def test_open_then_open_another(self):
        self.open(self.ester)
        self.assertIn("ester", self.reading())
        self.assertEqual(len(self.app.table.get_children()), 4)
        self.open(self.alkane)
        self.assertNotIn("reads as an ester", self.reading())
        self.assertEqual(len(self.app.table.get_children()), 2)
        self.assertIn("alkane.csv", self.root.title())
        self.assertEqual(self.errors, [])

    def test_every_control(self):
        self.open(self.ester)
        for baseline in (False, True):
            for smooth in (True, False):
                for axis in ("transmittance", "absorbance"):
                    self.app.baseline_on.set(baseline)
                    self.app.smooth_on.set(smooth)
                    self.app.axis.set(axis)
                    self.assertTrue(self.app.refresh())
                    self.root.update()
                    status = self.app.status.cget("text")
                    self.assertEqual("SMOOTHED" in status, smooth)
                    self.assertEqual("baseline removed" in status, baseline)
                    self.assertEqual(self.app.ax.get_ylabel().lower(), axis)
        self.assertEqual(self.errors, [])

    def test_a_file_that_fails_leaves_the_last_one_alone(self):
        self.open(self.ester)
        before = (self.root.title(), self.reading(), self.app.raw)
        self.open(self.bad)
        self.open(os.path.join(self.folder, "missing.csv"))
        self.assertEqual(len(self.errors), 2)
        self.assertNotIn("Traceback", "".join(self.errors))
        self.assertEqual(before, (self.root.title(), self.reading(), self.app.raw))

    def test_a_file_that_reads_but_cannot_be_used_is_not_taken_up(self):
        self.open(self.ester)
        self.app.technique.set("UV-Vis")
        self.app.refresh()
        raw, title = self.app.raw, self.root.title()
        self.open(self.alkane)                   # infrared, in UV-Vis mode
        self.assertEqual(len(self.errors), 1)
        self.assertIs(self.app.raw, raw)
        self.assertEqual(self.root.title(), title)

    def test_uvvis_reads_percent_transmittance_and_shows_nanometres(self):
        self.app.technique.set("UV-Vis")
        self.open(self.uv)
        self.assertIn("Band gap: 2.40 eV (direct", self.reading())
        self.assertIn("nm", self.app.ax.get_xlabel())
        self.assertEqual(self.errors, [])

    def test_the_wrong_technique_clears_the_screen_and_says_why(self):
        self.open(self.ester)
        self.app.technique.set("UV-Vis")
        self.app.refresh()
        self.assertIn("cannot be read this way", self.reading())
        self.assertEqual(self.app.table.get_children(), ())
        self.app.technique.set("infrared")
        self.app.refresh()
        self.assertIn("ester", self.reading())

    def test_what_is_copied_is_what_is_shown(self):
        # In UV-Vis mode the infrared reading was copied. In either mode the
        # copy left out that the spectrum had been smoothed.
        self.app.technique.set("UV-Vis")
        self.open(self.uv)
        self.app.copy_reading()
        self.assertIn("Band gap", self.root.clipboard_get())
        self.app.technique.set("infrared")
        self.app.smooth_on.set(True)
        self.open(self.ester)
        self.app.copy_reading()
        copied = self.root.clipboard_get()
        self.assertIn("SMOOTHED", copied)
        self.assertIn(self.reading().strip()[:200], copied)
        self.app.copy_bands()
        self.assertIn("1742", self.root.clipboard_get())

    def test_saving_a_figure_that_cannot_be_saved_says_so(self):
        # Nothing at all happened: the error went to an unseen console.
        self.open(self.ester)
        for name, works in (("a.png", True), ("no/such/folder/a.png", False),
                            ("a.xyz", False)):
            path = os.path.join(self.folder, name)
            before = len(self.errors)
            with mock.patch.object(app.filedialog, "asksaveasfilename",
                                   lambda p=path, **_: p):
                self.app.save_figure()
            self.assertEqual(os.path.exists(path), works)
            self.assertEqual(len(self.errors) - before, 0 if works else 1)

    def test_the_reading_stays_visible_in_a_small_window(self):
        # The plot kept its full size and pushed the text out.
        self.open(self.ester)
        self.root.geometry("900x500")
        self.root.update()
        self.assertGreater(self.app.reading_box.winfo_height(), 60)
        label = self.app.ax.xaxis.label.get_window_extent()
        self.assertGreaterEqual(label.y0, 0)

    def test_buttons_do_nothing_before_a_file_is_open(self):
        # Worked before; had no test.
        self.app.copy_bands()
        self.app.copy_reading()
        self.app.save_figure()
        self.assertFalse(self.app.refresh())
        self.open("")                            # the dialog was cancelled
        self.assertEqual(self.errors, [])


if __name__ == "__main__":
    unittest.main(verbosity=2)


HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def source_of(name):
    """The file as text. app.py imports tkinter, so it cannot be imported
    where there is none, and these checks are exactly the ones that must
    run in that case."""
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return fh.read()


class DrawingCodeRunsWithoutADisplay(unittest.TestCase):
    """Catches version faults the skipped window tests cannot.

    app.py once built its figure with Figure(layout="tight"), a keyword
    matplotlib only grew in 3.6. Every test in this file skipped for want
    of tkinter, so nothing failed, and the program raised on the first
    line of the first window a user opened. None of that code needs a
    display: these checks read the source and build the same objects.
    """

    def test_every_figure_in_the_code_can_actually_be_built(self):
        # Checking keywords against the signature is useless here:
        # Figure takes **kwargs and accepts anything at that level, then
        # raises deeper in. So the figures are really constructed, with
        # the arguments the source gives them. On a matplotlib without
        # layout= this fails, which is what Amin's machine did.
        import ast
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib.figure import Figure

        built = 0
        for name in ("app.py", "plotting.py"):
            tree = ast.parse(source_of(name))
            for node in ast.walk(tree):
                if not isinstance(node, ast.Call):
                    continue
                if getattr(node.func, "id", None) != "Figure":
                    continue
                kwargs = {}
                for kw in node.keywords:
                    try:
                        kwargs[kw.arg] = ast.literal_eval(kw.value)
                    except ValueError:
                        pass            # not a literal; nothing to check
                with self.subTest(f"{name}: Figure(**{kwargs})"):
                    Figure(**kwargs)
                    built += 1
        self.assertGreater(built, 0, "no Figure call was found to check")

    def test_the_toolbar_keyword_is_guarded(self):
        # pack_toolbar arrived in matplotlib 3.4. The call must either be
        # accepted or caught, never left to raise in the user's face.
        text = source_of("app.py")
        if "pack_toolbar" in text:
            self.assertIn("except TypeError", text,
                          "pack_toolbar is used with no fallback")

    def test_no_newer_matplotlib_keywords_are_used(self):
        for name in ("app.py", "plotting.py"):
            text = source_of(name)
            for keyword in ("layout=", "set_layout_engine",
                            "constrained_layout"):
                with self.subTest(f"{name}: {keyword}"):
                    self.assertNotIn(keyword, text)
