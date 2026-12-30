"""The window: open a spectrum, look at it, read off the bands.

Deliberately thin. Everything that decides anything lives in the modules
behind it, which are tested without a display; this file only arranges
widgets and passes values through. When something here looks like it is
making a judgement, it belongs in a module instead.

Run with:  python app.py
"""

import os
import traceback
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from matplotlib.backends.backend_tkagg import (
    FigureCanvasTkAgg, NavigationToolbar2Tk)
from matplotlib.figure import Figure

import spectrum_io as sio
import prepare
import peaks
import plotting
import interpret
import narrate
import uvvis


FILETYPES = [
    ("All spectra", "*.jdx *.dx *.jcm *.jcamp *.csv *.txt *.dpt *.asc *.tsv *.prn"),
    ("JCAMP-DX", "*.jdx *.dx *.jcm *.jcamp"),
    ("Text or CSV", "*.csv *.txt *.dpt *.asc *.tsv *.prn"),
    ("Every file", "*.*"),
]


class App(ttk.Frame):

    def __init__(self, master):
        super().__init__(master, padding=8)
        self.grid(sticky="nsew")
        master.columnconfigure(0, weight=1)
        master.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)

        self.raw = None        # as read from the file
        self.shown = None      # after preparation
        self.bands = []
        self.reading = None
        self.text = ""         # what the reading tab shows
        self.uv_data = None    # (wavelength, absorbance) the gap came from
        self.uv_results = {}   # per transition, what band_gap returned

        self._build_controls()
        self._build_figure()
        self._build_table()
        self._set_status("Open a spectrum to begin.")

    # ---------------------------------------------------------- widgets

    def _build_controls(self):
        bar = ttk.Frame(self)
        bar.grid(row=0, column=0, sticky="ew", pady=(0, 6))

        ttk.Button(bar, text="Open spectrum\u2026", command=self.open_file
                   ).pack(side="left")

        self.baseline_on = tk.BooleanVar(value=True)
        ttk.Checkbutton(bar, text="Remove baseline", variable=self.baseline_on,
                        command=self.refresh).pack(side="left", padx=(12, 0))

        self.smooth_on = tk.BooleanVar(value=False)
        ttk.Checkbutton(bar, text="Smooth", variable=self.smooth_on,
                        command=self.refresh).pack(side="left", padx=(8, 0))

        ttk.Label(bar, text="Technique").pack(side="left", padx=(16, 4))
        self.technique = tk.StringVar(value="infrared")
        tbox = ttk.Combobox(bar, textvariable=self.technique, width=10,
                            state="readonly", values=("infrared", "UV-Vis"))
        tbox.pack(side="left")
        tbox.bind("<<ComboboxSelected>>", lambda _e: self._technique_changed())

        ttk.Label(bar, text="Show as").pack(side="left", padx=(16, 4))
        self.axis = tk.StringVar(value="absorbance")
        self.axis_box = box = ttk.Combobox(bar, textvariable=self.axis, width=14,
                           state="readonly",
                           values=("absorbance", "transmittance"))
        box.pack(side="left")
        box.bind("<<ComboboxSelected>>", lambda _e: self.refresh())

        ttk.Button(bar, text="Save figure\u2026", command=self.save_figure
                   ).pack(side="right")
        ttk.Button(bar, text="Copy reading", command=self.copy_reading
                   ).pack(side="right", padx=(0, 6))
        ttk.Button(bar, text="Copy band list", command=self.copy_bands
                   ).pack(side="right", padx=(0, 6))

    def _build_figure(self):
        holder = ttk.Frame(self)
        holder.grid(row=1, column=0, sticky="nsew")
        holder.columnconfigure(0, weight=1)
        holder.rowconfigure(0, weight=1)

        self.figure = Figure(figsize=(9, 4.6), dpi=100)
        self.ax = self.figure.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.figure, master=holder)
        # The margins have to be worked out again every time the canvas
        # changes size: they are held as a fraction of the figure, so a
        # margin that fitted the label in a tall window is too few pixels
        # in a short one, and the label drops off the bottom edge. This
        # comment used to claim it happened at every draw; nothing did it,
        # and at the default window size the x-axis label was cut off.
        self._laying_out = False
        self.canvas.mpl_connect("resize_event", self._relayout)
        # Ask for little and grow into what there is. Asking for the full
        # figure size squeezed the reading out of a small window.
        self.canvas.get_tk_widget().configure(width=400, height=220)
        self.canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        strip = ttk.Frame(holder)
        strip.grid(row=1, column=0, sticky="ew")
        try:
            NavigationToolbar2Tk(self.canvas, strip, pack_toolbar=False
                                 ).pack(side="left")
        except TypeError:
            # Older matplotlib has no pack_toolbar and packs itself. The
            # frame it packs into is this one, which is gridded in the
            # layout, so nothing clashes either way.
            NavigationToolbar2Tk(self.canvas, strip)

    def _technique_changed(self):
        """Offer the Tauc plot for UV-Vis only, and withdraw it afterwards."""
        if self.technique.get() == "UV-Vis":
            self.axis_box.configure(
                values=("absorbance", "transmittance", "Tauc plot"))
        else:
            self.axis_box.configure(values=("absorbance", "transmittance"))
            if self.axis.get() == "Tauc plot":
                self.axis.set("absorbance")
        self.refresh()

    def _relayout(self, _event=None):
        # fit_layout draws, and a draw can raise resize_event again, so the
        # flag keeps that from going round for ever.
        if self._laying_out:
            return
        self._laying_out = True
        try:
            plotting.fit_layout(self.figure)
        finally:
            self._laying_out = False

    def _build_table(self):
        tabs = ttk.Notebook(self)
        tabs.grid(row=2, column=0, sticky="nsew", pady=(8, 0))
        self.rowconfigure(2, weight=1)

        # --- the bands, as a table
        lower = ttk.Frame(tabs, padding=4)
        lower.columnconfigure(0, weight=1)
        lower.rowconfigure(0, weight=1)

        cols = ("wavenumber", "relative", "fwhm", "strength", "shape")
        self.table = ttk.Treeview(lower, columns=cols, show="headings", height=9)
        headings = {"wavenumber": "cm\u207b\u00b9", "relative": "relative",
                    "fwhm": "width (cm\u207b\u00b9)", "strength": "strength",
                    "shape": "shape"}
        for c in cols:
            self.table.heading(c, text=headings[c])
            self.table.column(c, width=110, anchor="center")
        self.table.grid(row=0, column=0, sticky="nsew")

        bar = ttk.Scrollbar(lower, orient="vertical", command=self.table.yview)
        bar.grid(row=0, column=1, sticky="ns")
        self.table.configure(yscrollcommand=bar.set)
        tabs.add(lower, text="Bands")

        # --- the reading, as text
        upper = ttk.Frame(tabs, padding=4)
        upper.columnconfigure(0, weight=1)
        upper.rowconfigure(0, weight=1)
        self.reading_box = tk.Text(upper, wrap="word", height=9,
                                   font=("Consolas", 9))
        self.reading_box.grid(row=0, column=0, sticky="nsew")
        rbar = ttk.Scrollbar(upper, orient="vertical",
                             command=self.reading_box.yview)
        rbar.grid(row=0, column=1, sticky="ns")
        self.reading_box.configure(yscrollcommand=rbar.set)
        tabs.add(upper, text="What it means")
        tabs.select(upper)

        self.status = ttk.Label(self, text="", anchor="w")
        self.status.grid(row=3, column=0, sticky="ew", pady=(6, 0))

    def _set_status(self, text):
        self.status.configure(text=text)

    # ----------------------------------------------------------- actions

    def open_file(self):
        path = filedialog.askopenfilename(title="Open a spectrum",
                                          filetypes=FILETYPES)
        if not path:
            return
        try:
            raw = sio.read(path)
        except (sio.SpectrumError, OSError) as exc:
            messagebox.showerror("Cannot read this file", str(exc))
            return
        # A file that reads but cannot be processed must not replace the one
        # on screen: the title would name one file and the plot show another.
        if self.refresh(raw):
            self.master.title(f"VibraIR \u2014 {os.path.basename(path)}")

    def refresh(self, raw=None):
        """Work through the spectrum and redraw everything. Returns success.

        Nothing already on screen changes unless the whole reading succeeds.
        """
        raw = raw if raw is not None else self.raw
        if raw is None:
            return False
        uv = self.technique.get() == "UV-Vis"
        try:
            if uv:
                shown, bands, reading, text, notes = self._read_uvvis(raw)
            else:
                shown, bands, reading, text, notes = self._read_infrared(raw)
        except sio.SpectrumError as exc:
            if raw is not self.raw:
                messagebox.showerror("Could not process this spectrum", str(exc))
            else:
                # A control was changed and no longer fits the file. Leaving
                # the old result up would show it under the wrong setting.
                self._show_nothing(f"This spectrum cannot be read this way: {exc}")
            return False

        self.raw, self.shown = raw, shown
        self.bands, self.reading = bands, reading
        assumed = " (assumed: the file does not say)" if raw.guessed else ""
        notes = [f"read as {raw.kind}{assumed}"] + notes + shown.notes
        if not uv:
            notes.insert(0, f"{len(bands)} bands" if bands
                         else "no bands above the noise")
        status = "   \u00b7   ".join(notes)
        # The steps go with the text, so a copied reading still says how the
        # spectrum was treated once it has left the window.
        self.text = status + "\n\n" + text

        self.ax.clear()
        if uv and self.axis.get() == "Tauc plot":
            wl, ab = self.uv_data
            plotting.plot_tauc(wl, ab, self.uv_results["direct allowed"],
                               ax=self.ax, title=raw.title or None)
        else:
            plotting.plot_spectrum(shown, bands=bands, axis=self.axis.get(),
                                   ax=self.ax, title=raw.title, wavelength=uv)
        self._relayout()
        self.canvas.draw_idle()

        self.table.delete(*self.table.get_children())
        for b in sorted(bands, key=lambda b: -b.position):
            self.table.insert("", "end", values=(
                f"{b.position:.0f}", f"{b.relative:.2f}",
                f"{b.fwhm:.0f}", b.strength, b.shape))

        self.reading_box.delete("1.0", "end")
        self.reading_box.insert("1.0", text)
        self._set_status(status)
        return True

    def _show_nothing(self, why):
        """Clear the plot, the bands and the reading, and say why."""
        self.shown, self.bands, self.reading, self.text = None, [], None, ""
        self.ax.clear()
        self.canvas.draw_idle()
        self.table.delete(*self.table.get_children())
        self.reading_box.delete("1.0", "end")
        self.reading_box.insert("1.0", why)
        self._set_status("Nothing to show with these settings.")

    def _read_infrared(self, raw):
        if raw.xunit == "nm":
            raise sio.SpectrumError(
                "This file is in nanometres, so it is a UV-Vis spectrum. "
                "Set Technique to UV-Vis.")
        sp, notes = prepare.to_absorbance(raw), []
        if self.baseline_on.get():
            sp = prepare.baseline_als(sp)
            notes.append("baseline removed")
        if self.smooth_on.get():
            sp = prepare.smooth(sp)
            notes.append("SMOOTHED \u2014 narrow shoulders may be lost")
        bands = peaks.find_bands(sp)
        reading = interpret.interpret(bands)
        text = (narrate.narrate(reading) + "\n\n" + ("-" * 64) + "\n\n"
                + interpret.report(reading))
        return sp, bands, reading, text, notes

    def _read_uvvis(self, raw):
        """Tauc analysis. No bands: the infrared table does not apply."""
        wavelength, absorbance = uvvis.from_spectrum(raw)
        self.uv_data = (wavelength, absorbance)
        self.uv_results = {t: uvvis.band_gap(wavelength, absorbance,
                                             transition=t)
                           for t in ("direct allowed", "indirect allowed")}
        out = [uvvis.report(self.uv_results[transition])
               for transition in ("direct allowed", "indirect allowed")]
        out.append("Both transition types are shown because the choice "
                   "is yours to make: it depends on the material, not "
                   "on the spectrum, and picking one for you would hide "
                   "an assumption inside a number.")
        shown = sio.Spectrum(wavelength, absorbance, "absorbance", raw.title,
                             raw.source, "nm", notes=raw.notes)
        return shown, [], None, "\n\n".join(out), \
            ["baseline and smoothing do not apply to UV-Vis"]

    def save_figure(self):
        if self.shown is None:
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".png",
            filetypes=[("PNG image", "*.png"), ("PDF", "*.pdf"),
                       ("SVG", "*.svg")])
        if not path:
            return
        try:
            self.figure.savefig(path, dpi=300)
        except (OSError, ValueError) as exc:      # ValueError: unknown format
            messagebox.showerror("The figure was not saved", str(exc))
            return
        self._set_status(f"Figure written to {path}")

    def copy_bands(self):
        if not self.bands:
            return
        self.clipboard_clear()
        self.clipboard_append(plotting.bands_table(self.bands))
        self._set_status("Band list copied to the clipboard.")

    def copy_reading(self):
        if not self.text:
            return
        self.clipboard_clear()
        self.clipboard_append(self.text)
        self._set_status("Reading copied to the clipboard.")


def show_unexpected(_kind, _exc, _trace):
    """Report a fault in the program itself.

    Tk prints these to a console the user does not have, so without this the
    window simply stops responding to a button.
    """
    messagebox.showerror("Something went wrong",
                         "This is a fault in the program, not in your file.\n\n"
                         + traceback.format_exc(limit=-3))


def main():
    root = tk.Tk()
    root.report_callback_exception = show_unexpected
    root.title("VibraIR")
    root.geometry("1100x780")
    if "vista" in ttk.Style().theme_names():      # Windows only
        ttk.Style().theme_use("vista")
    App(root)
    root.update_idletasks()
    # Narrower than this and the buttons on the right are cut off.
    root.minsize(root.winfo_reqwidth(), root.winfo_reqheight())
    root.mainloop()


if __name__ == "__main__":
    main()
