"""Getting a spectrum ready to read: axis conversion, baseline, normalising.

Nothing here invents data. Every function returns a new Spectrum and says
in its docstring what it changed, because a reading drawn from a spectrum
that was quietly altered is worth nothing.
"""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.signal import savgol_filter

from spectrum_io import SpectrumError

# Below 1 percent transmittance (absorbance 2) a band is saturated: little
# but detector noise and stray light is left, and its logarithm wanders. At
# the old floor of 0.0001, a flat-topped band with 0.2 percent noise split
# into several. The true height is unknown either way. The figure of 1
# percent is a working limit, and a good instrument can do better.
_FLOOR = 1e-2


def to_absorbance(sp):
    """Convert transmittance to absorbance: A = -log10(T).

    Already-absorbance spectra are returned unchanged. Points at or below
    zero transmittance are clipped to a floor rather than dropped, so the
    x axis stays intact, and the clipping is added to the notes.
    """
    if sp.kind == "absorbance":
        return sp
    t = np.clip(sp.y, _FLOOR, None)
    out = sp.with_y(-np.log10(t), "absorbance")
    if np.any(sp.y < _FLOOR):
        out.notes.append("SATURATED \u2014 bands below 1% transmittance are "
                         "cut off and look weaker than they are")
    return out


def to_transmittance(sp):
    """Convert absorbance to transmittance: T = 10^-A."""
    if sp.kind == "transmittance":
        return sp
    return sp.with_y(10.0 ** (-sp.y), "transmittance")


# Spacing of the points that carry the fitted baseline, cm-1. The stiffest
# structure the default lets through is hundreds of cm-1 wide, so this loses
# nothing, and it keeps the equations well conditioned however finely the
# instrument sampled.
_KNOT_SPACING = 8.0


def baseline_als(sp, smoothness=1e10, asymmetry=0.01, iterations=10):
    """Remove a sloping or curved baseline, leaving the bands.

    Asymmetric least squares: fit a smooth curve that is pulled towards the
    low side of the data, so that absorption bands sit above it rather than
    dragging it up with them. Works on absorbance; a transmittance spectrum
    is converted first and handed back as absorbance.

    `smoothness` sets how stiff the baseline is. Too small and it follows
    the bands and removes them; too large and it cannot follow a real drift.
    It is defined for a spectrum sampled every 1 cm-1 and converted for any
    other spacing. The textbook form penalises curvature per point, so the
    same figure is 256 times softer when the spacing is four times finer:
    at 0.25 cm-1 it used to remove 39 percent of a 400 cm-1 wide band that
    it left alone at 1 cm-1.

    The default is far higher than the figure usually quoted for this
    method, and deliberately so. Infrared bands are wide: a hydrogen-bonded
    O-H stretch can span four hundred wavenumbers, which a baseline stiff
    enough for Raman or chromatography treats as drift and subtracts away.
    Measured on a band 400 cm-1 wide at 3400 over a straight slope, 1e5
    keeps 3 percent of the height, 1e8 keeps 73, 1e9 keeps 92 and 1e10
    keeps 97, with the slope removed to within 0.001 absorbance.

    The price is that it cannot follow a strongly curved background: a hump
    1.2 absorbance high and 1500 cm-1 wide leaves up to 0.25 behind near the
    ends of the spectrum. Lower it only for a spectrum like that, and check
    afterwards that the broad bands are still there.
    """
    sp = to_absorbance(sp)
    x, y = sp.x, sp.y

    # The baseline is a chain of straight segments between evenly spaced
    # knots. Row i of B says how point i sits between its two knots.
    n_knots = max(4, int(np.ceil((x[-1] - x[0]) / _KNOT_SPACING)) + 1)
    knot_gap = (x[-1] - x[0]) / (n_knots - 1)
    place = (x - x[0]) / knot_gap
    left = np.minimum(place.astype(int), n_knots - 2)
    part = place - left
    rows = np.arange(x.size)
    B = sparse.csc_matrix(
        (np.concatenate([1 - part, part]),
         (np.concatenate([rows, rows]), np.concatenate([left, left + 1]))),
        shape=(x.size, n_knots))

    # Curvature penalty, and the fit weighted by the stretch of axis each
    # point stands for. Together they make the result independent of spacing.
    D = sparse.diags([1.0, -2.0, 1.0], [0, 1, 2],
                     shape=(n_knots - 2, n_knots), format="csc")
    penalty = smoothness / knot_gap ** 3 * (D.T @ D)
    share = np.gradient(x)

    w = np.ones(x.size)
    z = y
    for _ in range(iterations):
        weighted = B.T @ sparse.diags(w * share)
        z = B @ spsolve((weighted @ B + penalty).tocsc(), weighted @ y)
        w = np.where(y > z, asymmetry, 1 - asymmetry)

    return sp.with_y(y - z, "absorbance")


def smooth(sp, window=11.0, order=3):
    """Savitzky-Golay smoothing. `window` is in x units, cm-1 for infrared.

    Use sparingly. A window wide enough to tidy a noisy spectrum is also
    wide enough to erase the shoulder that separates a primary amine from a
    secondary one, and the result looks cleaner while saying less. The
    window warns when this is switched on, in the status line and at the top
    of the copied reading.

    The window is a width rather than a number of points. Eleven points is
    harmless at 1 cm-1 spacing, but at 4 cm-1 it is 44 cm-1 wide and
    flattens real bands.
    """
    step = float(np.median(np.diff(sp.x)))
    points = max(int(round(window / step)) | 1, (order + 2) | 1)
    if points > sp.y.size:
        raise SpectrumError("the smoothing window is wider than the spectrum")
    return sp.with_y(savgol_filter(sp.y, points, order), sp.kind)


# How far apart, in cm-1, noise in neighbouring points can still be related.
# It covers an instrument resolution of 8 cm-1 and the default smoothing.
_NOISE_REACH = 8.0


def noise_level(sp):
    """Estimate the noise, for deciding which peaks are real.

    Taken from the median absolute second difference, which is dominated by
    scatter rather than by the bands themselves, and scaled to an
    approximate standard deviation.

    The difference is taken over several distances and the largest answer
    kept. Neighbouring points of a real spectrum are not independent: the
    instrument samples finer than it resolves, and smoothing relates points
    further still. Differences between immediate neighbours then see almost
    nothing. On smoothed noise that understated the noise eightfold, and the
    peak finder reported over a hundred bands in a spectrum holding none.
    """
    sp = to_absorbance(sp)
    y = sp.y
    step = float(np.median(np.diff(sp.x)))
    furthest = max(1, min(int(round(_NOISE_REACH / step)), (y.size - 1) // 4))
    worst = 0.0
    for lag in np.unique(np.geomspace(1, furthest, 6).round().astype(int)):
        d2 = y[2 * lag:] - 2 * y[lag:-lag] + y[:-2 * lag]
        # MAD is 0.6745 of the standard deviation for normal scatter, so the
        # scale factor multiplies.
        mad = np.median(np.abs(d2 - np.median(d2)))
        worst = max(worst, float(mad * 1.4826 / np.sqrt(6.0)))
    return worst
