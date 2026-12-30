"""Drawing the spectrum with its bands labelled.

Kept apart from the GUI so a report can be produced from a script, and so
the drawing can be tested without a display.
"""

from matplotlib.figure import Figure

from prepare import to_absorbance, to_transmittance


def plot_spectrum(sp, bands=None, axis="absorbance", label_count=12,
                  title=None, ax=None, wavelength=False):
    """Draw a spectrum, wavenumber descending as the field always prints it.

    With `wavelength` the x axis is nanometres and runs upwards, which is
    how UV-Vis is printed.

    `bands` are labelled at their tops, strongest first up to `label_count`
    so a crowded fingerprint region does not turn into a wall of text.
    """
    sp = to_absorbance(sp) if axis == "absorbance" else to_transmittance(sp)

    if ax is None:
        ax = Figure(figsize=(9, 5)).add_subplot()

    ax.plot(sp.x, sp.y, linewidth=0.9, color="#1a1a1a")
    ax.set_xlabel("Wavelength (nm)" if wavelength else "Wavenumber (cm$^{-1}$)")
    ax.set_ylabel("Absorbance" if axis == "absorbance" else "Transmittance")
    if not wavelength:
        ax.invert_xaxis()       # the convention: high wavenumber on the left
    ax.set_title(title if title is not None else (sp.title or ""))

    if bands:
        chosen = sorted(bands, key=lambda b: -b.relative)[:label_count]
        span = sp.y.max() - sp.y.min()
        for b in chosen:
            k = int((abs(sp.x - b.position)).argmin())
            y = sp.y[k]
            offset = 0.04 * span * (1 if axis == "absorbance" else -1)
            ax.annotate(f"{b.position:.0f}",
                        xy=(b.position, y),
                        xytext=(b.position, y + offset),
                        ha="center", fontsize=8, color="#444444",
                        arrowprops=dict(arrowstyle="-", lw=0.5,
                                        color="#999999"))
        ax.margins(y=0.15)

    ax.grid(True, linewidth=0.3, alpha=0.4)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


_TAUC_ORDINATE = {
    "direct allowed":     r"$(\alpha h\nu)^{2}$",
    "indirect allowed":   r"$(\alpha h\nu)^{1/2}$",
    "direct forbidden":   r"$(\alpha h\nu)^{2/3}$",
    "indirect forbidden": r"$(\alpha h\nu)^{1/3}$",
}


def plot_tauc(wavelength_nm, absorbance, result, ax=None, title=None):
    """Draw the Tauc plot the band gap was read from.

    The program worked the gap out from this plot all along but never drew
    it, so the number arrived with nothing to check it against. A Tauc plot
    is the figure people put in papers, and it is also the only honest way
    to show a fitted extrapolation: the reader can see whether the stretch
    that was fitted is really straight.

    `result` is what uvvis.band_gap returned. A result with no gap in it is
    still drawn, minus the fitted line.
    """
    import uvvis                                  # here, to keep imports flat

    transition = result.get("transition", "direct allowed")
    energy, y = uvvis.tauc(wavelength_nm, absorbance, transition)

    if ax is None:
        ax = Figure(figsize=(9, 5)).add_subplot()
    ax.plot(energy, y, lw=1.0, color="#222222")

    gap = result.get("gap_ev")
    window = result.get("window")
    slope, intercept = result.get("slope"), result.get("intercept")
    if gap is not None and slope is not None and window is not None:
        top = slope * window[1] + intercept
        # from the gap, where the line meets the axis, up through the
        # fitted stretch: the extrapolation is the claim being made
        ax.plot([gap, window[1]], [0.0, top], lw=1.4, ls="--",
                color="#BA7517", zorder=4)
        inside = (energy >= window[0]) & (energy <= window[1])
        ax.plot(energy[inside], y[inside], lw=2.6, color="#BA7517",
                alpha=0.55, zorder=3)
        ax.plot([gap], [0.0], marker="o", ms=6, mfc="white",
                mec="#BA7517", mew=1.8, zorder=5)
        ax.annotate(f"{gap:.2f} eV", xy=(gap, 0.0), xytext=(4, 14),
                    textcoords="offset points", fontsize=9, color="#8a560f")

    ax.axhline(0.0, lw=0.6, color="#999999")
    ax.set_xlabel("Photon energy (eV)")
    ax.set_ylabel(_TAUC_ORDINATE.get(transition, r"$(\alpha h\nu)^{1/n}$")
                  + "  (arbitrary units)")
    ax.set_title(title or ("Tauc plot \u2014 " + transition), fontsize=10)
    ax.margins(y=0.08)
    ax.set_ylim(bottom=min(0.0, float(y.min())))

    # Far above the edge the ordinate climbs away and flattens everything
    # near the gap into the axis, which is the one part worth looking at.
    # Papers show a window around the edge for that reason; the toolbar
    # still zooms out to the whole curve.
    if gap is not None and window is not None:
        lo = max(float(energy.min()), gap - 0.8)
        hi = min(float(energy.max()), window[1] + 0.8)
        if hi > lo:
            ax.set_xlim(lo, hi)
            near = (energy >= lo) & (energy <= hi)
            if near.any():
                top = float(y[near].max())
                if top > 0:
                    ax.set_ylim(min(0.0, float(y[near].min())), top * 1.12)
    ax.grid(True, linewidth=0.3, alpha=0.4)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


def fit_layout(fig):
    """Lay the figure out so the axis labels are inside it, at any size.

    tight_layout alone is not enough on a short canvas: it computes the
    margins it would like, matplotlib clamps them to what fits, and the
    x-axis label ends up below the bottom edge. In the window that is
    exactly what happened at the default size, where the label was cut
    off entirely. So the label is measured after laying out, and the
    bottom margin opened until it is really inside.

    Only the older API is used, so matplotlib 3.1 is still enough.
    """
    canvas = getattr(fig, "canvas", None)
    if canvas is None or not hasattr(canvas, "get_renderer"):
        # A bare Figure carries a stub canvas whose draw() does nothing, so
        # the label extents never move however the margins are set and the
        # loop below spins without effect. Only a canvas with a renderer
        # can measure. The window's own canvas has one and is left alone.
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)
    try:
        fig.tight_layout()
    except Exception:                     # degenerate sizes raise here
        pass
    for _ in range(4):
        try:
            fig.canvas.draw()
            label = fig.axes[0].xaxis.label.get_window_extent()
        except Exception:
            return fig
        short = 2.0 - label.y0            # pixels still missing below
        if short <= 0:
            return fig
        height = fig.get_size_inches()[1] * fig.dpi
        if height <= 0:
            return fig
        bottom = fig.subplotpars.bottom + short / height
        if bottom >= 0.6:                 # nothing sane left to give
            return fig
        fig.subplots_adjust(bottom=bottom)
    return fig


def save_plot(sp, path, bands=None, axis="absorbance", title=None, dpi=200):
    """Write the figure to a file and return the path."""
    ax = plot_spectrum(sp, bands=bands, axis=axis, title=title)
    fit_layout(ax.figure)
    ax.figure.savefig(path, dpi=dpi)
    return path


def bands_table(bands):
    """The band list as plain text, ready for a report or the clipboard."""
    if not bands:
        return "No bands found above the noise."
    out = [f"{'cm-1':>8}  {'rel':>5}  {'fwhm':>6}  {'strength':<8} shape"]
    for b in sorted(bands, key=lambda b: -b.position):
        out.append(f"{b.position:8.0f}  {b.relative:5.2f}  {b.fwhm:6.0f}  "
                   f"{b.strength:<8} {b.shape}")
    return "\n".join(out)
