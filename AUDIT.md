# Audit of VibraIR

There are now 189 tests: the original 90, of which 10 were corrected, and 99
new ones. Of 94 new tests run against the original code
(all but the real-file tests and the last one), 76 fail there. The other 18
cover things that worked but had no test. Four real-file tests were also run
against the original: 3 fail.

## 1. What was checked, and the result

| Check | Result |
| --- | --- |
| Baseline 1e10, band 400 cm⁻¹ wide, 1 cm⁻¹ spacing | Sound: 97.4% of the height kept, slope gone to 0.0006 |
| The same at 0.25 cm⁻¹ spacing | **Broken**: 61% kept. Fixed: 97.4% at every spacing from 0.25 to 4 |
| Curved background, 1.2 high and 1500 cm⁻¹ wide | Up to 0.24 left near the ends. Not fixable without eating broad bands; documented |
| `noise_multiple` 6 | Too low: 23 false bands in 40 spectra. At 7: none |
| Where a weak band is lost | Found half the time at 6× the noise, always from 8×. Below 2% of the range it is dropped whatever the noise |
| `min_relative` 0.02 | A convention. Kept, but what it drops can no longer be "ruled out" |
| `min_fwhm` 4 | Reasonable for liquids and solids. A second hidden rule, three points wide, lost real bands |
| Span/noise guard 10 | Sound: pure noise spans 7 to 9 |
| Noise that is not independent from point to point | **Broken**: over 100 false bands per spectrum |
| `window_ev` 0.35 | Fair value, wrongly applied (fixed number of points, not energy) |
| `min_r2` 0.98 | Makes no difference from 0.90 to 0.995 on clean edges |
| Knee ratio 0.25 | Justified: backgrounds E¹ to E⁶ give 0.27–0.48, real edges 0.01–0.23. Little margin |
| 0.10 eV reliability limit | Justified: a perfect edge moves 0.09 when the 0.35 eV window slides half its width. Now tied to the window |
| Self-contradiction, 3000 random spectra | **170 reports named a class and ruled it out**. Now none |
| Innocent samples: 12 for wrong classes, 5 for false contamination | 10 false classes and 4 false accusations. Now none |
| Every rule just outside its range, and with the wrong shape | No faults |
| Table against open teaching tables | 12 ranges changed, 3 rules split in two; see section 3 |
| The window: open, second file, bad file, every control, resize, save, copy | Runs, but with 9 faults; see below |
| 68 real infrared files, mostly from NIST; 32 with a known answer checked against it | 9 of the 32 wrongly classified and 2 files refused. Now no wrong class, and both read |
| Linter and every `except` | See section 2, code |

## 2. Defects found and fixed

### Reading files

- **Difference-coded JCAMP files failed.** In that format E is the digit 5, but
  `400E12` was read as 4×10¹⁴. Real ethanol and isopropanol files would not open.
- **Header range multiplied by XFACTOR.** Bands appeared at the wrong wavenumber.
- **"Wavenumber" as a unit was taken for micrometres**, because it contains
  "um". The axis became 10000/x.
- **(XY..XY) files were scrambled**, wavenumbers mixed in with absorbances.
- **NMR, mass, Raman and neutron spectra were interpreted as infrared**, with
  functional groups assigned.
- **Files holding several spectra** used the first title and scale for any block.
- **Failed consistency checks were ignored**, shifting the rest of the spectrum.
- **Decimal commas:** `4000,5;0,98` read as x = 4000, y = 5.
- **A JCAMP file named .txt** kept one point per line.
- **Absorbance on a raised baseline** was taken for transmittance, upside down.
- An empty title swallowed the next header line. Comments broke numbers. Small
  percent transmittance was not scaled. An unordered x column was accepted.

### Preparing and finding bands

- **Baseline strength depended on point spacing** (fourth power). A finely
  sampled file lost 39% of a broad O–H.
- **Smoothing created bands.** Ticking Smooth on pure noise gave about 156.
- **Smoothing width was in points**: at 4 cm⁻¹ spacing it flattened real bands.
- **Narrow bands vanished at 3 cm⁻¹ spacing or coarser**, after which the report
  said "No nitrile".
- **Saturated bands split into several.** Transmittance is now cut at 1%, and
  the status line says SATURATED.

### Meaning

- **Contradictions.** Real trans-butene: "carboxylic acid", and acids ruled out.
- **Things ruled out without being measured**: a spectrum ending at 700 cm⁻¹
  "ruled out" carbonyls, and so did a blank one. Real acrylonitrile was told
  "No nitrile". Tertiary amines were ruled out by a missing N–H.
- **Weak bands stood in for strong ones.** Real butanone was an ester, a sulfone
  and a layered hydroxide. Hydrogen sulfide was eight things at once.
- **False classes:** silica gel and gypsum "alcohol", damp chalk a hydroxide,
  hexylamine and sodium acetate "aromatic", ethyltoluene "nitro".
- **False contamination:** kaolinite, brucite, BHT and carbon dioxide itself.
- **A conclusion crossed out unrelated bands**: a keto ester lost its ketone.
- **The prose named only the first and last conclusion** and dropped the rest.

### Band gap

- **Transmittance was plotted as absorbance.** A 2.40 eV film saved as %T read
  "1.07 eV, the edge is well defined".
- **Edges outside the measured range** came back as reliable gaps, and a plain
  background as a gap of −0.00 eV.
- **A background left in** moved 2.40 to 2.30, still "well defined". The gap is
  now read against the background too, and the difference counts.
- **A perfect 3.2 eV edge was called unreliable**, because the window was a
  number of points and grew three times wider in the ultraviolet.
- **Infrared files got a band gap**: 0.26 eV for toluene.

### The window

Copy reading gave the infrared text in UV-Vis mode, and omitted smoothing.
UV-Vis was drawn backwards as "Wavenumber" after an infrared baseline had bent
it. Changing technique on the wrong file left the old result showing. A figure
that could not be saved said nothing. Errors showed Python tracebacks. A file
that opened but could not be processed replaced the good one behind the screen.
Labels were cut off after resizing, the reading vanished in a small window, and
one button was clipped.

### Code

Removed: unused `normalise`, `summarise` and `as_row`; an unreachable branch in
the scoring; a duplicate set entry; two backend switches that fought each other.
Two handlers that caught everything now catch only file errors. A fault in the
program is shown as one, not blamed on the file.

## 3. Changes to the correlation table

| Entry | Was | Now | Why |
| --- | --- | --- | --- |
| Free O–H | 3580–3670 | 3580–3700 | Tables give 3700–3584 |
| Alkyne C–H | 3280–3340 | 3260–3340 | 3333–3267 |
| Aliphatic C–H | –2990 | –3000 | 3000–2840 |
| Alkyne C≡C | 2100–2200 | 2100–2260 | Internal alkynes 2190–2260 |
| Anhydride | one, 1740–1840 | a pair needing each other | Every ester was a "likely anhydride" |
| Ester | one | plus 1715–1730, conjugated | Ethyl benzoate |
| Aldehyde C=O | 1715–1740 | 1685–1740 | Benzaldehyde, 1703 |
| Ketone C=O | 1700–1730 | 1665–1730 | Acetophenone, 1685 |
| Nitro, symmetric | 1330–1390 | 1290–1390 | 1372–1290 |
| C–N | –1250 | –1340 | Aromatic amines 1266–1342 |
| Aromatic bend | –910 | –900 | 900–675 |
| Carbonate | one, 1340–1420 | interlayer to 1400, salts 1400–1500 | Calcite at 1425 was missing |
| Sulfate | –1140 | –1150 | Gypsum. From general knowledge |
| Structural O–H | –3700 | –3750, any shape | Brucite, kaolinite, silica |
| Water vapour | any band 3600–3950 | three sharp lines, one above 3760 | See false contamination |

Confounders added for azides, isocyanates, carboxylates, C–F, C–Cl, silica,
phosphate, ammonium, tert-butyl, CH₂ rocking and nitrate in KBr.

## 4. Original tests that were changed

- **Empty spectrum:** it asserted that a blank measurement "RULES OUT" things.
- **Metal oxide:** it demanded that an oxide be called a hydroxide.
- **Plain JCAMP numbers:** the test file contradicted its own header.
- **Combination references:** adapted to rules that offer a choice.
- **Tightened:** noise estimate (it would have passed the factor-of-two mistake
  the code warns about), noisy band gap (±0.25 to ±0.10 eV), wrong exponent.
- **Could pass without testing anything:** lone sulfone, wrong shape, synonyms.

## 5. Not verified

- **The three cited books.** Not available. Ranges were compared with open
  tables only. Inorganic ranges rest on fewer sources than organic ones.
- **No measured solid or inorganic spectra**, so nothing about layered
  hydroxides, carbonates or oxides has been tested on real data. No measured
  acid, amide, nitro or sulfone either. These use literature positions.
- **Most real files are gases**, which the table does not describe. Of 15
  compounds that have a class the program can name, it names 5, and leaves the
  others at "no single class". Nine of the ten misses are gases. The program
  is now cautious, and that is the cost.
- **No measured band gap.** Every edge tested was synthetic.
- **The decoder was not compared with another program's**, nor run on the
  official JCAMP-DX test set: that step was blocked in the session. It was
  checked against an encoder written separately from the format's rules.
- **NIST directly.** The site could not be reached from the program, so the
  files came from a public copy on GitHub.
- **Windows and macOS.** The window was run on Linux only, on a virtual screen,
  with the file dialogs replaced by scripts.
- **Judgements, marked as such in the code:** the 200 cm⁻¹ minimum for an acid
  O–H, the 0.5 C–O limit for esters (from five compounds), three vapour lines,
  the 1% saturation limit, the 0.15 stray limit, and the figures for how weak a
  band may be before its absence means nothing.
