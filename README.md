<p align="center">
  <img src="logo.png" alt="" width="110">
</p>

<h1 align="center">VibraIR</h1>

<p align="center">
  <em>Reads an infrared spectrum, and says how sure it is.</em>
</p>

---

Reads an infrared file, finds the bands, assigns functional groups with
their alternatives, and writes the reading out in plain prose. Also does
UV-Vis: a Tauc plot and a band gap that comes with its own uncertainty.

![The reading](docs/screenshot-reading.png)

Above: a measured spectrum of hydrotalcite, a layered double hydroxide.
The program names it from the combination of bands, then says which band
it would not stake the reading on and what else that band could be.

<table>
<tr>
<td width="50%"><img src="docs/screenshot-bands.png" alt="The band table"></td>
<td width="50%"><img src="docs/screenshot-tauc.png" alt="The Tauc plot"></td>
</tr>
<tr>
<td>Every band with its position, relative height, width, strength and
shape — the evidence the reading was built from.</td>
<td>UV-Vis: the Tauc plot the gap was read off, with the stretch that was
fitted marked and the extrapolation drawn to the energy axis.</td>
</tr>
</table>

## Running it

Double-click **VibraIR.bat**. That is the whole of it.

For a proper shortcut with an icon, run **Create Shortcut.bat** once: it
puts VibraIR on the Desktop and in the Start menu, and after that the
folder can be left alone.

To make a standalone **VibraIR.exe** that needs no Python at all, run
**Build EXE.bat**. It takes a few minutes and writes `dist\VibraIR.exe`,
which can be copied to any Windows machine on its own.

From a terminal, if you prefer: `python app.py`

Needs Python 3.9 or newer with `numpy`, `scipy` and `matplotlib`; the
minimum versions are in `requirements.txt` and none of them is recent.
`tkinter` comes with Python on Windows and macOS; on Linux install
`python3-tk`. If a library is missing:

```
pip install -r requirements.txt
```

The window code deliberately avoids the newer matplotlib keywords, and a
test builds every figure in the source so that an argument this
matplotlib cannot take fails in the suite rather than in the user's
face.

## What it reads

- **JCAMP-DX** (`.jdx`, `.dx`, `.jcm`) — the open exchange format that most
  instruments can export. The compressed forms are handled: squeezed,
  difference and duplicate.
- **Two-column text** (`.csv`, `.txt`, `.dpt`, `.asc`) separated by commas,
  tabs or spaces. Header rows are skipped.

Decimal commas are understood when the columns are separated by something
else. Files of other techniques that share the JCAMP format (NMR, mass,
Raman) are refused by name.

Transmittance and absorbance are both accepted. If the file does not say
which it is, the reader decides from the shape of the data and the status
line says the choice was assumed; percent transmittance is scaled to a
fraction. Anything else the reader had to assume or repair is in the status
line too.

## What it does to the spectrum

Each step is optional and is named in the status line, so a reading is
never taken from a spectrum that was quietly altered.

- **Baseline removal** — asymmetric least squares.
- **Smoothing** — off by default, and the status line says so in capitals
  when it is on. A window wide enough to tidy a noisy spectrum also erases
  the shoulder that separates a primary amine from a secondary one.

## How a band is described

| Field | Meaning |
| --- | --- |
| position | wavenumber at the top, cm⁻¹ |
| relative | height as a fraction of the strongest band |
| width | full width at half maximum, cm⁻¹ |
| strength | strong ≥ 0.65, medium ≥ 0.25, weak below |
| shape | sharp < 30 cm⁻¹, medium < 120, broad above |

Width is recorded because the interpretation stage needs it. A broad band
at 3300 and a sharp band at 3300 come from different chemistry, and a peak
list that gives only positions cannot tell them apart.

## Two settings worth knowing about

**Baseline stiffness** defaults to 1e10, which is far higher than the
figure usually quoted for this method. Infrared bands are wide: a
hydrogen-bonded O–H stretch spans several hundred wavenumbers, and a
baseline stiff enough for Raman treats it as drift and subtracts it away.
On a band 400 cm⁻¹ wide over a sloping baseline, 1e5 kept 3% of the height
and 1e10 kept 97%, with the slope removed to within 0.001 absorbance. The
result does not depend on how finely the file was sampled. A strongly curved
background is not fully removed: up to 0.25 of a 1.2 absorbance hump was left
near the ends of the spectrum.

**Detection threshold.** A band must clear seven times the estimated noise,
reach 2% of the spectrum's range, and be at least 4 cm⁻¹ wide. The 2% loses
real weak bands; what clears the noise but not the 2% is not listed, but it
does stop the program from declaring that region empty. A spectrum whose
entire range is less than ten times its own noise is reported as having no
bands, which is the honest answer for a spectrum that holds only scatter.

## How it reads a spectrum

Three passes.

**Every band against the correlation table.** Each match is offered as
*likely*, *possible* or *tentative*, with the reasons it is not higher
stated. Every assignment carries what else produces that band.

**Combinations.** Bands that mean more together than apart. A carbonyl
near 1700 is a ketone; the same band with a very broad O–H from 2500 to
3300 is a carboxylic acid, and the bare ketone guess is marked superseded.
Eleven such rules, covering acids, aldehydes, amides, esters, nitro,
sulfone, aromatics, alkynes, alcohols and layered hydroxides. Each band used
must have the shape and strength its rule expects, and a conclusion replaces
other readings only of the bands it rests on.

**Context.** Once the combinations have settled whether the sample is
organic or inorganic, the candidates from the other family drop a level
and say why. In a spectrum that reads as a layered hydroxide, the band at
1630 is water rather than an alkene — but the alkene is still offered,
because hybrids are real.

### Three things it does that a correlation chart cannot

- **Artefacts.** Atmospheric CO₂ at 2349 and water vapour. Reported under
  "not the sample" rather than assigned to the compound. Water vapour needs
  several lines, one above 3760: a single sharp band there is an ordinary
  O–H. Nujol cannot be told from an alkane and is named as an alternative.
- **Absences.** No band between 1630 and 1870 rules out every carbonyl
  compound at once, and the report says so, but only if that region was
  measured well enough to have shown one.
- **Partner bands.** A nitro group gives two bands or none. Without the
  partner, the assignment drops to tentative instead of being offered with
  confidence.

## Inorganic materials

Most interpretation software is written for organic chemistry. This also
covers metal–oxygen lattice bands, interlayer carbonate and nitrate,
sulfate, structural hydroxyl and interlayer water — the bands a materials
chemist actually needs, and the reason this exists rather than being
bought.

## What it cannot do

- **Gases.** The table is for liquids and solids. A gas absorbs up to 30
  cm⁻¹ higher, so the program warns, and does not call a gas an ester.
- **ATR spectra** show high-wavenumber bands weaker than transmission does.
  Nothing corrects for it, and a real O–H can fall below "medium" and be
  left out of a conclusion.
- **Hidden C–H.** An aromatic ring is concluded only with a C–H stretch seen
  above 3000. Under a broad acid O–H it may not be, and then the ring is only
  offered band by band.
- **Not in the table:** silicate, phosphate, carboxylate, C–halogen, S–H,
  isocyanate, azide. They appear as alternatives on the bands they imitate.
- **Exciton peaks.** An edge with a strong exciton peak on it, or with
  scattering not subtracted, is refused rather than fitted.

## Editing the rules

`rules_data.py` is data, not code. Every rule names its source, its range,
and what else could produce the band. A chemist who disagrees with an
assignment can change it without touching the engine. The ranges have been
checked against open teaching tables but not against the three books they
cite.

## UV-Vis and the band gap

Switch the technique to UV-Vis and the same file is read as wavelength
against absorbance; transmittance is converted. The program builds the Tauc plot, finds the steepest
straight stretch of it, extrapolates to the energy axis, and reports the
gap — together with how far that number moves when the fitting window
moves.

Set **Show as** to *Tauc plot* to see it: the fitted stretch is marked and
the extrapolation is drawn down to the energy axis, so the gap can be
judged by eye and not just taken on trust. The view opens on the edge,
and the toolbar zooms out to the whole curve.

That last part is the point. Which stretch of a Tauc plot to fit is a
judgement the user makes, and the answer follows it; the same weakness
makes Tafel slopes in electrochemistry unreproducible. A gap that shifts
by a tenth of an electronvolt under a small change of window has not
really been measured, and the program says so instead of printing one
number.

Both direct and indirect transitions are reported. Which applies depends
on the material, not on the spectrum, so choosing one for the user would
hide an assumption inside a number.

The edge is located on a lightly smoothed copy and fitted on the raw
data: noise should widen the uncertainty, never hide the edge. The
gap is also read against the level below the edge, and the difference counts
towards the uncertainty, so a background left in is called out. The
R-squared shown is the raw one, so a noisy spectrum reports a visibly
worse fit rather than a flattering one.

A featureless spectrum gets no gap at all. Any smooth rising curve
contains locally straight stretches that fit beautifully, so the program
checks for a knee — whether the absorption really falls away below the
extrapolated energy — before believing in an edge.


## Validated on measured spectra

The inorganic rules were checked against 826 real ATR infrared spectra
of identified minerals from the RRUFF project. 825 of those files carry
the mineral's confirmed chemical formula in their header, which makes
the check an objective one rather than a matter of opinion: the formula
says whether the mineral contains carbonate, and the program's answer
can simply be compared with it.

| Claim | Correct | Wrong | Precision |
| --- | --- | --- | --- |
| carbonate mineral | 38 | 2 | 95% |

One of the two is arguable: scapolite-group marialite commonly carries
carbonate in its structure even when the ideal formula omits it.

Fourteen of the files ship in `tests/real` so the check runs with the
suite. They are the RRUFF Project's measurements, not mine, and they are
not covered by this program's licence — `tests/real/SOURCE.md` names
every sample and gives the citation.

| Mineral | What the program says |
| --- | --- |
| Hydrotalcite | layered hydroxide with interlayer carbonate |
| Brucite | anhydrous metal hydroxide, or an oxide carrying surface hydroxyl |
| Calcite, dolomite, aragonite, malachite | carbonate mineral |
| Nitratine, gypsum, goethite | nothing named |

The last row matters as much as the others. A nitrate, a sulfate
hydrate and an oxyhydroxide all have bands that overlap these rules and
none of them is claimed.

Across the whole set, four spectra in five are left unnamed. That is
intended: most minerals are silicates, phosphates and sulfides these
rules do not describe, and silence is the right answer for them.

### What the measurement changed

Testing against the formulas, rather than against hand-picked examples,
moved three things:

- Carbonate precision from 81% to 95%, in two steps. Requiring the
  asymmetric stretch to dominate took it to 86%, and exposed an engine
  fault on the way: a requirement written as a choice between two rules
  skipped every check — intensity, shape, even whether the band fitted.
  The rest came from teaching the program two mineral families it did
  not know. Borates absorb across the carbonate region, and silicates
  and carbonates share a band near 875; without rules of their own both
  were read as carbonates. Giving them their own explanation, and
  letting the carbonate conclusion stand aside when a silicate band
  dominates, removed five of the seven remaining errors.

  The lesson is worth stating, because it applies to the rest of the
  program: the error came down by knowing more chemistry, not by
  tuning thresholds harder. Every attempt to tighten a number cost more
  correct answers than it saved.
- The hydroxide conclusion was reworded rather than tightened. Its wrong
  answers were nearly all bare oxides with atmospheric water in the
  beam, and infrared cannot separate surface moisture from a structural
  hydroxyl. Raising the intensity floor to force the distinction cut the
  correct answers by a third without improving precision, so the claim
  now names both readings instead of asserting the one it cannot prove.
- Five defects surfaced that no synthetic test had caught, including one
  that refused all 830 files outright. They are listed at the top of
  `tests/test_minerals.py`.

**Tested and rejected.** A "silicate mineral" conclusion would name 497
of the spectra now left unnamed, which is tempting, but measured against
the formulas it is right only 66% of the time: sulfates and phosphates
absorb in the same place as Si-O. One claim in three being wrong is
below the standard the rest of the program holds, so it was not added.
The silicate rule stays as an explanation for a band and as a reason for
the carbonate conclusion to stand aside, which is as far as the evidence
carries it.

**Known limit.** Portlandite is not named: its lattice band is sharp,
and the rule requires a broadened one so that calcite's sharp bend at
712 is not taken for a lattice mode. Loosening it to catch portlandite
makes damp chalk a hydroxide. The trade was settled in favour of
refusing the false positive.

## Tests

```
python -m pytest tests/
```

Every test states its expected answer independently of the code: synthetic
spectra with bands placed by hand, a JCAMP encoder written separately from the
decoder, and literature band positions of named substances. `test_app.py`
drives the window and is skipped without tkinter or a display.
`test_real_files.py` checks measured spectra and is skipped until
`VIBRAIR_REAL_FILES` points at some; the file says where to get them.

Run them with a display if you can — on a machine with tkinter the window
tests run too, and they are the ones that caught the x-axis label falling
off the bottom of the figure at the default window size. `test_launchers.py`
reads the `.bat` files, which cmd.exe can mangle in ways no Python test
would ever see.

## Files

| File | Holds |
| --- | --- |
| `spectrum_io.py` | File readers and the `Spectrum` object |
| `prepare.py` | Axis conversion, baseline, smoothing, noise estimate |
| `peaks.py` | Band finding, and what the search could see |
| `plotting.py` | Figures, the Tauc plot and the band table |
| `rules_data.py` | The correlation table, combinations and absences |
| `interpret.py` | The rule engine and the structured report |
| `narrate.py` | The reading in prose |
| `uvvis.py` | Tauc plot and band gap |
| `app.py` | The window |

Everything that decides anything lives outside `app.py`, so it can be
tested without a display.

## Licence

VibraIR is free software under the GNU General Public License, version 3
or later. The full text is in `LICENSE`.

That covers the program. It does not cover the fourteen measured spectra
in `tests/real`, which belong to the RRUFF Project and are included only
so the mineral tests can run; `tests/real/SOURCE.md` gives their origin
and citation.

## Citing it

If this program contributed to published work, `CITATION.cff` has the
details and GitHub will format them for you from the sidebar.
