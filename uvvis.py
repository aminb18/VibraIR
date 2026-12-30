"""UV-Vis: the Tauc plot and the band gap.

The band gap is read by extrapolating the straight part of a Tauc plot to
the energy axis. Which straight part is a judgement the user makes, and the
answer moves with it — the same weakness that makes Tafel slopes in
electrochemistry unreproducible. So this module reports the sensitivity
alongside the number, and the number alone is never offered.
"""

import numpy as np
from scipy.signal import savgol_filter

from spectrum_io import SpectrumError

# Planck's constant times the speed of light, in electronvolt nanometres.
HC_EV_NM = 1239.841984


# Exponent in (alpha h nu)^(1/n) against h nu, by transition type.
TRANSITIONS = {
    "direct allowed": 0.5,
    "indirect allowed": 2.0,
    "direct forbidden": 1.5,
    "indirect forbidden": 3.0,
}


def to_energy(wavelength_nm):
    """Wavelength in nanometres to photon energy in electronvolts."""
    w = np.asarray(wavelength_nm, dtype=float)
    if np.any(w <= 0):
        raise SpectrumError("a wavelength of zero or less cannot be converted")
    return HC_EV_NM / w


def tauc(wavelength_nm, absorbance, transition="direct allowed"):
    """Return (energy in eV, the Tauc ordinate) for a spectrum.

    Absorbance stands in for the absorption coefficient, which is what
    almost every paper does for a powder or a film of unknown thickness.
    That makes the ordinate arbitrary in scale: it changes the intercept
    not at all and the axis label completely, so the gap is unaffected but
    the y values mean nothing on their own.
    """
    if transition not in TRANSITIONS:
        raise SpectrumError(
            f"unknown transition type {transition!r}; expected one of "
            + ", ".join(sorted(TRANSITIONS)))

    energy = to_energy(wavelength_nm)
    a = np.asarray(absorbance, dtype=float)
    if energy.size != a.size:
        raise SpectrumError("wavelength and absorbance differ in length")

    n = TRANSITIONS[transition]
    y = (np.clip(a, 0, None) * energy) ** (1.0 / n)

    order = np.argsort(energy)
    return energy[order], y[order]


def from_spectrum(sp):
    """Return (wavelength in nm, absorbance) for a Spectrum.

    A Tauc plot needs absorbance. Fed transmittance, it finds a rising edge
    in the wrong place and fits it just as well. When the file does not say
    which it holds, the edge itself settles it: a semiconductor absorbs at
    the short-wavelength end and transmits at the long one.
    """
    if sp.xunit == "cm-1":
        if sp.x[-1] <= 9000:       # longer than 1100 nm throughout
            raise SpectrumError(
                "this file is in wavenumbers and lies in the infrared. A band "
                "gap needs a UV-Vis measurement.")
        wavelength, y = 1e7 / sp.x[::-1], sp.y[::-1]
    else:
        if sp.xunit is None and sp.x[-1] > 3300:
            raise SpectrumError(
                f"the x column runs to {sp.x[-1]:.0f}, which is a range of "
                "wavenumbers and not of UV-Vis wavelengths in nanometres")
        wavelength, y = sp.x, sp.y

    kind = sp.kind
    if sp.guessed:
        fifth = max(1, y.size // 5)
        rises_to_blue = np.mean(y[:fifth]) > np.mean(y[-fifth:])
        kind = "absorbance" if rises_to_blue else "transmittance"
    if kind == "transmittance":
        y = -np.log10(np.clip(y, 1e-4, None))
    return wavelength, y


def _fit_line(x, y):
    """Least squares line through a window. Returns slope, intercept, r2."""
    if x.size < 3:
        return None
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return slope, intercept, r2


def _fit_all(x, y, width, errors=False):
    """Fit a line through every window `width` wide, all at once.

    Returns (starts, slopes, r2), or (slopes, standard errors) if `errors`.
    Only windows that lie inside the data and hold five points are included.
    """
    a = np.arange(x.size)
    b = np.searchsorted(x, x + width)
    keep = (x + width <= x[-1] + 1e-9) & (b - a >= 5)
    a, b = a[keep], b[keep]
    u, v = x - x.mean(), y - y.mean()

    def total(values):
        running = np.concatenate([[0.0], np.cumsum(values)])
        return running[b] - running[a]

    n = (b - a).astype(float)
    xx = total(u * u) - total(u) ** 2 / n
    xy = total(u * v) - total(u) * total(v) / n
    yy = np.maximum(total(v * v) - total(v) ** 2 / n, 0.0)
    slopes = xy / xx
    left_over = np.maximum(yy - slopes * xy, 0.0)
    if errors:
        return slopes, np.sqrt(left_over / (n - 2) / xx)
    r2 = np.where(yy > 1e-12 * max(float(np.max(v * v)), 1e-300),
                  1.0 - left_over / np.where(yy > 0, yy, 1.0), 0.0)
    return x[a], slopes, r2


def _no_gap(transition, note):
    return dict(gap_ev=None, spread_ev=None, r2=None, window=None,
                alternatives=[], reliable=False, transition=transition,
                note=note)


# Below a real edge the ordinate is nearly flat. Below the point where the
# line through a featureless background meets the axis it still climbs.
# Measured as a fraction of the line's own slope: backgrounds rising as the
# energy to the power 1 to 6 gave 0.27 to 0.48; edges with an exponential
# tail up to 0.1 eV wide gave 0.01 to 0.23. The line has to go between, and
# there is little room on either side. An indirect edge with a tail of 0.15
# eV (0.27) is refused, and a steep exponential background (0.21) gets
# through, though its window spread then marks it unreliable.
_KNEE_RATIO = 0.25

# How far, as a fraction of the ordinate at the top of the window, the data
# may stray from the line between the gap and the window. It catches a
# saturated detector: with the top 70 percent of the absorbance cut off, a
# 2.40 eV edge otherwise reads as a firm 2.01. The figure is a judgement.
_MAX_STRAY = 0.15

# The largest movement allowed before a gap is called unreliable. Even a
# perfect edge moves by a quarter of the fitting window when the window is
# slid half a width down across the knee: 0.09 eV for 0.35 eV. The limit
# is set just above that, so it is a consequence of the window and has to
# change with it.
_SPREAD_PER_WINDOW = 0.10 / 0.35

# A raw R-squared below this is called a poor fit. A convention; nothing in
# the method fixes it.
_MIN_RAW_R2 = 0.90


def band_gap(wavelength_nm, absorbance, transition="direct allowed",
             window_ev=0.35, min_r2=0.98):
    """Find the band gap, and say how firmly the data fixes it.

    The steepest straight stretch of the Tauc plot is found automatically,
    fitted, and extrapolated to the energy axis. The same fit is then
    repeated over windows shifted up and down, and the line is also
    intersected with the level below the edge instead of with zero. The
    spread of all these answers is reported. A gap whose value moves by a
    tenth of an electronvolt when the window moves slightly has not really
    been measured, and the caller is told so rather than handed a single
    number.

    window_ev   Wide enough to hold a useful number of points at 5 nm
                spacing, and narrow enough to fit between an edge at 3.6 eV
                and the 300 nm end of many measurements. A choice, not a
                constant of nature, which is why it is varied afterwards.
    min_r2      Judged on the smoothed curve, where it only has to tell a
                straight stretch from a bend. Any figure from 0.95 to 0.99
                gives the same gap to 0.01 eV on a clean edge.

    Returns a dict with: gap_ev, spread_ev, r2, window, alternatives,
    reliable, transition, and a note in plain words.
    """
    energy, y = tauc(wavelength_nm, absorbance, transition)

    if energy.size < 20:
        raise SpectrumError("too few points for a Tauc analysis")
    if energy[-1] - energy[0] <= window_ev:
        raise SpectrumError(
            "the spectrum covers less than one fitting window; a wider "
            "wavelength range is needed")

    # Windows are measured in energy and not in points. Even steps in
    # wavelength are uneven in energy, so a fixed number of points covers
    # 0.2 eV at the red end and 1 eV at the blue end of the same spectrum.
    def window(start, width):
        """The slice of points from energy `start` over `width` eV."""
        a, b = np.searchsorted(energy, [start, start + width])
        whole = start >= energy[0] - 1e-9 and start + width <= energy[-1] + 1e-9
        return slice(a, b) if whole and b - a >= 5 else None

    # The edge is located on a lightly smoothed copy and then fitted on the
    # raw data. Noise stops a straight line from being recognised at all,
    # but it should only widen the uncertainty in the answer, never hide the
    # edge. Smoothing serves the search; the number comes from the
    # measurement. The smoothing covers a third of a window, so it cannot
    # round off a knee by more than that.
    per_window = energy.size * window_ev / (energy[-1] - energy[0])
    span = max(5, int(per_window / 3) | 1)
    searched = savgol_filter(y, span, 3) if y.size > span else y

    # The edge is the steepest well-fitted stretch, over windows from half to
    # twice the usual width. "Steepest" is judged after taking off three
    # standard errors of the slope, the usual margin. Noise makes some narrow
    # stretch look steeper than the edge by chance, and picking that pushes
    # the gap up. A clean edge has no error to take off and is unaffected.
    fits = []
    for width in window_ev * np.array([1.0, 0.7, 0.5, 1.5, 2.0]):
        starts, slopes, straightness = _fit_all(energy, searched, width)
        raw_slopes, errors = _fit_all(energy, y, width, errors=True)
        sure = np.minimum(slopes, raw_slopes) - 3 * errors
        good = (straightness >= min_r2) & (sure > 0)
        fits += zip(sure[good], errors[good], [width] * int(good.sum()),
                    starts[good])

    best = None
    if fits:
        # Several windows are as steep as the steepest, within its error.
        # Of those keep the best determined, then the one nearest the usual
        # width, then the lowest: its line has least far to be extended.
        sure, error = max(fits)[:2]
        fits = [f for f in fits if f[0] >= 0.998 * sure - 2 * error]
        limit = 1.05 * min(f[1] for f in fits) + 1e-3 * sure
        fits = [f for f in fits if f[1] <= limit]
        best = min(fits, key=lambda f: (abs(f[2] - window_ev), f[3]))

    if best is None:
        return _no_gap(
            transition,
            "No straight stretch steep enough to be an absorption edge "
            "was found. Either the edge lies outside the measured "
            "range, or the spectrum is too noisy to fit.")

    _, _, width, start = best
    part = window(start, width)
    slope, intercept, r2 = _fit_line(energy[part], y[part])
    gap = -intercept / slope

    # An edge has a knee: below the gap the ordinate is nearly flat, above it
    # the ordinate climbs. A smooth background with no edge has none, but it
    # still contains stretches that fit a line with an excellent R-squared.
    # So the flatness below the gap must be seen, and that takes data there.
    # Without any, an edge below the measured range passed as a firm gap.
    tail = window(gap - window_ev / 2, window_ev / 2)
    if tail is None:
        return _no_gap(
            transition,
            f"The line meets the axis at {gap:.2f} eV, and the measurement "
            f"holds too little below that to show the absorption falling "
            f"away. The edge lies at or beyond the end of the measured range. "
            f"Measure to longer wavelengths.")
    tail_slope, tail_intercept, _ = _fit_line(energy[tail], y[tail])
    # Scatter tilts a short flat stretch, so three standard errors come off.
    bend = y[tail] - tail_slope * energy[tail] - tail_intercept
    tail_error = np.sqrt(np.sum(bend ** 2) / max(bend.size - 2, 1)
                         / np.sum((energy[tail] - energy[tail].mean()) ** 2))
    if abs(tail_slope) - 3 * tail_error > _KNEE_RATIO * slope:
        return _no_gap(
            transition,
            "The straightest rising stretch of this Tauc plot does not "
            "sit above a knee: the absorption does not fall away below "
            "the extrapolated energy. That is what a featureless "
            "background looks like, not an absorption edge. Check that "
            "the edge is inside the measured range and that the "
            "baseline was subtracted.")

    # An edge leads into a continuum. If the absorption comes back down to
    # half its height, this is the side of an absorption band, a dye for one,
    # and has no gap to report.
    height = np.clip(searched, 0, None) ** TRANSITIONS[transition] / energy
    top = np.argmax(np.where(energy >= start, height, 0))
    if np.min(height[top:]) < 0.5 * height[top]:
        return _no_gap(
            transition,
            "The absorption rises and then falls again, so this is an "
            "absorption band and not an edge. A band gap cannot be read "
            "from it.")

    # The line has to describe the data all the way down to the gap. Once a
    # detector saturates, the ordinate still climbs with the energy alone,
    # beautifully straight, and extrapolates to a gap that is not there.
    between = (energy > gap + window_ev / 2) & (energy < start)
    strays = 0.0
    if between.any():
        line = slope * energy[between] + intercept
        strays = (np.max(np.abs(searched[between] - line))
                  / (slope * (start + width) + intercept))

    # Now the honest part: move the window and see whether the answer holds.
    alternatives = []
    for shift in (-0.5, -0.25, 0.25, 0.5):
        part = window(start + shift * window_ev, width)
        if part is None:
            continue
        moved_slope, moved_intercept, _ = _fit_line(energy[part], y[part])
        # A line that falls, or meets the axis outside the measurement, has
        # left the edge and says nothing about where it is.
        if moved_slope > 0 and \
                energy[0] <= -moved_intercept / moved_slope <= energy[-1]:
            alternatives.append(-moved_intercept / moved_slope)
    moved = len(alternatives)

    # Extrapolating to zero assumes the sample absorbs nothing below its
    # edge. Scattering and thick samples leave a background there, which
    # drags the answer down however good the fit. Where the line crosses that
    # background is the other standard reading of the plot, so the distance
    # between the two belongs in the uncertainty.
    limit = _SPREAD_PER_WINDOW * window_ev
    level_gap = (tail_intercept - intercept) / (slope - tail_slope)
    background = level_gap - gap > limit / 2
    alternatives.append(level_gap)

    lo = min(alternatives + [gap])
    hi = max(alternatives + [gap])
    spread = hi - lo

    # Four things have to hold before a gap is called reliable: there must
    # have been room to move the window, the answer must not move with it,
    # and the line must describe the data, inside the window and below it. A noisy edge can be
    # stable and badly fitted at once, and saying "well defined" about it
    # would be false comfort.
    reliable = (moved >= 2 and spread <= limit and r2 >= _MIN_RAW_R2
                and strays <= _MAX_STRAY)
    if reliable:
        note = (f"The edge is well defined: shifting the fitting window "
                f"moves the gap by {spread:.02f} eV at most.")
    elif spread > limit:
        note = (f"The gap is not firmly fixed by this data. Shifting the "
                f"fitting window gives anything from {lo:.2f} to {hi:.2f} eV. "
                f"Report the range, or measure a wider wavelength range, "
                f"rather than quoting {gap:.2f} eV alone.")
    elif strays > _MAX_STRAY:
        note = ("The line leaves the measured points between the fitting "
                "window and the energy axis, so this figure is not the edge "
                "in the data. A saturated detector or a second absorption "
                "does this. Measure a thinner or more dilute sample.")
    elif moved < 2:
        note = ("There is too little spectrum around the edge to move the "
                "fitting window, so nothing shows whether this figure is "
                "stable.")
    else:
        note = (f"The position of the edge is stable against moving the "
                f"fitting window, by {spread:.02f} eV at most, but the line "
                f"fits the measured points poorly (R\u00b2 = {r2:.2f}). The "
                f"spectrum is noisy enough that the gap should be quoted "
                f"with that in mind.")

    if background:
        note += (f" The absorption does not fall to zero below the edge. "
                 f"Measured from that background instead, the gap is "
                 f"{level_gap:.2f} eV. Subtract the background and repeat.")
    if width > window_ev:
        note += (" The spectrum is noisy, so a wider fitting window than "
                 "usual was needed.")
    if width < window_ev:
        note += (" The measured range holds little spectrum above the edge, "
                 "so a narrower fitting window than usual was used; a "
                 "measurement extending further into the ultraviolet would "
                 "fix the gap more firmly.")

    return dict(gap_ev=float(gap), spread_ev=float(spread), r2=float(r2),
                window=(float(start), float(start + width)),
                alternatives=[float(a) for a in alternatives],
                reliable=bool(reliable), note=note, transition=transition,
                slope=float(slope), intercept=float(intercept))


def report(result):
    """The band gap result as plain text."""
    if result["gap_ev"] is None:
        return result["note"]
    out = [f"Band gap: {result['gap_ev']:.2f} eV "
           f"({result['transition']} transition)"]
    lo, hi = result["window"]
    out.append(f"  fitted from {lo:.2f} to {hi:.2f} eV, "
               f"R\u00b2 = {result['r2']:.4f}")
    out.append(f"  {result['note']}")
    if not result["reliable"]:
        out.append("  Quoting a single value here would overstate what the "
                   "measurement supports.")
    return "\n".join(out)
