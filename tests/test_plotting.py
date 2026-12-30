"""The figure itself: margins that hold, and the Tauc plot.

Two defects prompted these.

The window never called any layout routine, though a comment claimed the
layout was redone at every draw. Matplotlib's default margins are a
fraction of the figure, so on the short canvas the window actually had,
the x-axis label fell below the bottom edge and was simply not drawn. At
the default window size the label was missing outright.

And the band gap was read off a Tauc plot that was never drawn. The
number arrived with nothing to check it against, while the README and
the CV both said the program drew one.
"""

import os
import sys
import unittest

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import plotting
import uvvis
from spectrum_io import Spectrum

HC = 1239.841984


def edge(gap=2.40, lo=200, hi=800, noise=0.0):
    """A clean direct-allowed absorption edge at `gap`."""
    wl = np.arange(lo, hi + 1, 1.0)
    e = HC / wl
    a = 2.6 * np.sqrt(np.clip(e - gap, 0, None)) / e + 0.045
    if noise:
        a = a + np.random.default_rng(3).normal(0, noise, a.size)
    return wl, a


def ir_spectrum():
    x = np.arange(400.0, 4000.0, 2.0)
    y = 0.8 * np.exp(-0.5 * ((x - 1700) / 20) ** 2)
    return Spectrum(x, y, "absorbance", title="", source="t")


class Margins(unittest.TestCase):

    def test_the_x_label_stays_inside_a_short_figure(self):
        # The defect: on a short canvas the label went below the figure.
        for height in (1.4, 1.8, 2.4, 3.2, 4.6):
            with self.subTest(height_inches=height):
                fig = Figure(figsize=(9, height), dpi=100)
                ax = fig.add_subplot(111)
                plotting.plot_spectrum(ir_spectrum(), ax=ax)
                plotting.fit_layout(fig)
                fig.canvas.draw()
                self.assertGreaterEqual(
                    ax.xaxis.label.get_window_extent().y0, 0,
                    "the x-axis label is below the bottom of the figure")

    def test_the_y_label_stays_inside_a_narrow_figure(self):
        for width in (3.0, 4.5, 6.0, 9.0):
            with self.subTest(width_inches=width):
                fig = Figure(figsize=(width, 4.6), dpi=100)
                ax = fig.add_subplot(111)
                plotting.plot_spectrum(ir_spectrum(), ax=ax)
                plotting.fit_layout(fig)
                fig.canvas.draw()
                self.assertGreaterEqual(
                    ax.yaxis.label.get_window_extent().x0, 0)

    def test_fit_layout_gives_up_rather_than_looping(self):
        # A figure too small for any label must still return, not hang.
        fig = Figure(figsize=(0.6, 0.4), dpi=100)
        ax = fig.add_subplot(111)
        plotting.plot_spectrum(ir_spectrum(), ax=ax)
        self.assertIs(plotting.fit_layout(fig), fig)


class TaucPlot(unittest.TestCase):

    def setUp(self):
        self.wl, self.ab = edge()
        self.result = uvvis.band_gap(self.wl, self.ab,
                                     transition="direct allowed")

    def test_the_curve_drawn_is_the_one_the_gap_came_from(self):
        ax = plotting.plot_tauc(self.wl, self.ab, self.result)
        energy, y = uvvis.tauc(self.wl, self.ab, "direct allowed")
        drawn = ax.lines[0].get_data()
        np.testing.assert_allclose(drawn[0], energy)
        np.testing.assert_allclose(drawn[1], y)

    def test_the_extrapolation_meets_the_axis_at_the_reported_gap(self):
        ax = plotting.plot_tauc(self.wl, self.ab, self.result)
        gap = self.result["gap_ev"]
        hits = [ln for ln in ax.lines
                if ln.get_linestyle() == "--" and len(ln.get_xdata()) == 2]
        self.assertTrue(hits, "the extrapolated line was not drawn")
        xs, ys = hits[0].get_xdata(), hits[0].get_ydata()
        self.assertAlmostEqual(min(xs), gap, places=6)
        self.assertAlmostEqual(min(ys), 0.0, places=6)

    def test_the_gap_is_written_on_the_plot(self):
        ax = plotting.plot_tauc(self.wl, self.ab, self.result)
        gap = self.result["gap_ev"]
        texts = [t.get_text() for t in ax.texts]
        self.assertIn("%.2f eV" % gap, texts)

    def test_the_view_opens_on_the_edge_not_the_far_tail(self):
        # Unzoomed, the high-energy tail flattened the edge into the axis.
        ax = plotting.plot_tauc(self.wl, self.ab, self.result)
        lo, hi = ax.get_xlim()
        gap = self.result["gap_ev"]
        self.assertLess(lo, gap, "the gap is off the left of the view")
        self.assertGreater(hi, gap, "the gap is off the right of the view")
        self.assertLess(hi - lo, 3.0, "the view is still the whole curve")

    def test_the_ordinate_label_follows_the_transition(self):
        for transition, mark in (("direct allowed", "2"),
                                 ("indirect allowed", "1/2")):
            with self.subTest(transition=transition):
                r = uvvis.band_gap(self.wl, self.ab, transition=transition)
                ax = plotting.plot_tauc(self.wl, self.ab, r)
                self.assertIn(mark, ax.get_ylabel())

    def test_a_spectrum_with_no_edge_still_draws(self):
        # No gap to mark: the curve must appear rather than the call failing.
        wl = np.arange(200, 801, 1.0)
        flat = np.full(wl.size, 0.2)
        r = uvvis.band_gap(wl, flat, transition="direct allowed")
        self.assertIsNone(r["gap_ev"])
        ax = plotting.plot_tauc(wl, flat, r)
        self.assertTrue(ax.lines)
        self.assertEqual([t.get_text() for t in ax.texts], [])

    def test_the_drawn_gap_matches_the_reported_one_on_noisy_data(self):
        wl, ab = edge(gap=2.75, noise=0.004)
        r = uvvis.band_gap(wl, ab, transition="direct allowed")
        if r["gap_ev"] is None:
            self.skipTest("no edge found in this noisy case")
        ax = plotting.plot_tauc(wl, ab, r)
        marked = [t.get_text() for t in ax.texts]
        self.assertIn("%.2f eV" % r["gap_ev"], marked)


if __name__ == "__main__":
    unittest.main()
