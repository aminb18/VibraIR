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


def save_plot(sp, path, bands=None, axis="absorbance", title=None, dpi=200):
    """Write the figure to a file and return the path."""
    ax = plot_spectrum(sp, bands=bands, axis=axis, title=title)
    ax.figure.tight_layout()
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
