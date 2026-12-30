"""Finding bands, and describing them the way an interpretation needs.

A peak finder that returns positions only is not enough here. Width and
relative intensity carry as much meaning as position: a broad band at 3300
and a sharp one at the same place come from different chemistry, and every
correlation table in the field is written in terms of strong, medium and
weak. So each band is described by all three.
"""

import numpy as np
from scipy.signal import find_peaks, peak_widths

from prepare import to_absorbance, noise_level


class Band:
    """One absorption band.

    position   wavenumber at the top, cm-1
    height     absorbance above the local baseline
    relative   height as a fraction of the strongest band in the spectrum
    fwhm       full width at half maximum, cm-1
    shape      "sharp", "medium" or "broad"
    strength   "strong", "medium" or "weak"
    """

    def __init__(self, position, height, relative, fwhm):
        self.position = float(position)
        self.height = float(height)
        self.relative = float(relative)
        self.fwhm = float(fwhm)

    @property
    def shape(self):
        # Thresholds in wavenumbers. A C-H stretch is tens of cm-1 wide; a
        # hydrogen-bonded O-H runs to several hundred.
        if self.fwhm < 30:
            return "sharp"
        if self.fwhm < 120:
            return "medium"
        return "broad"

    @property
    def strength(self):
        if self.relative >= 0.65:
            return "strong"
        if self.relative >= 0.25:
            return "medium"
        return "weak"

    def __repr__(self):
        return (f"Band({self.position:.0f} cm-1, {self.strength}, "
                f"{self.shape}, fwhm {self.fwhm:.0f})")


class BandList(list):
    """The bands found, with what the search was able to see.

    A list of bands cannot say whether a region is empty or was never
    measured, nor whether a weak band there would have been noticed. Both
    are needed before anyone may say that something is absent.

    low, high    the range measured, cm-1
    detection    the weakest band that would have been found, as a fraction
                 of the strongest; infinite if the spectrum is only noise
    faint        features that clear the noise but were left out for being
                 too weak or too narrow, as Bands
    gas          whether the file says the sample was a gas
    """

    def __init__(self, bands=(), low=0.0, high=0.0, detection=np.inf, faint=(),
                 gas=False):
        super().__init__(bands)
        self.low = float(low)
        self.high = float(high)
        self.detection = float(detection)
        self.faint = list(faint)
        self.gas = gas


def find_bands(sp, min_relative=0.02, noise_multiple=7.0, min_separation=8.0,
               min_fwhm=4.0):
    """Find the absorption bands in a spectrum. Returns a BandList.

    Works on absorbance, so a transmittance spectrum is converted first:
    in transmittance the bands point down, and a finder run on it reports
    the flat stretches between them.

    A band is kept if it clears every test: taller than `noise_multiple`
    times the estimated noise, at least `min_relative` of the spectrum's
    range, and at least `min_fwhm` wide. What clears the noise but fails one
    of the others is recorded in the result as a faint feature.

    Where the defaults come from:

    noise_multiple  Height here is prominence, measured from the valley
                    beside a peak, so scatter reaches about twice as far as
                    its standard deviation suggests. On 3600 points of
                    noise, false bands per spectrum were 2.7 at 5 times, 0.15
                    at 6 and none in 20 spectra at 7. A real band 20 cm-1
                    wide is found about half the time when it stands 6 times
                    above the noise and every time from 8.
    min_relative    A convention, not a measurement. It keeps the list
                    readable, and it does lose real bands: anything under 2
                    percent of the range, a weak nitrile beside a strong
                    carbonyl for one. That is why faint features are kept.
    min_fwhm        Bands of liquids and solids are wider than about 5
                    cm-1. Single rotational lines of a gas are narrower and
                    are left out on purpose.

    `min_separation` is in wavenumbers, converted to points from the actual
    spacing of the file, so it behaves the same at any resolution.
    """
    sp = to_absorbance(sp)
    x, y = sp.x, sp.y
    empty = BandList(low=x[0], high=x[-1], gas=sp.gas)

    span = np.max(y) - np.min(y)
    if span <= 0:
        return empty

    # A spectrum whose whole range is a few multiples of its own noise holds
    # no bands, only scatter. The range of normal noise is 7 to 9 standard
    # deviations over 1000 to 100 000 points, so 10 sits just above it.
    noise = noise_level(sp)
    if span < noise * 10:
        return empty

    above_noise = noise * noise_multiple
    floor = max(above_noise, span * min_relative)

    step = float(np.median(np.diff(x)))
    distance = max(1, int(round(min_separation / step)))

    idx, props = find_peaks(y, prominence=max(above_noise, span * 1e-3),
                            distance=distance)
    if idx.size == 0:
        return empty

    widths, _, left, right = peak_widths(y, idx, rel_height=0.5)
    prominences = props["prominences"]
    # Measured on the real axis, which need not be evenly spaced: a file in
    # micrometres is not, once converted.
    points = np.arange(x.size)
    fwhms = np.interp(right, points, x) - np.interp(left, points, x)

    # A band covering fewer than three points could be one bad point, so it
    # has to stand twice as far out of the noise. Refusing it outright loses
    # every nitrile measured at 4 cm-1 spacing.
    keep = ((prominences >= floor) & (fwhms >= min_fwhm)
            & ((widths >= 3) | (prominences >= 2 * above_noise)))
    if not keep.any():
        return empty
    tallest = float(np.max(prominences[keep]))

    def describe(which):
        return [Band(x[k], p, p / tallest, w) for k, p, w in
                zip(idx[which], prominences[which], fwhms[which])]

    return BandList(describe(keep), low=x[0], high=x[-1],
                    detection=floor / tallest, faint=describe(~keep), gas=sp.gas)
