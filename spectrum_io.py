"""Readers for infrared and UV-Vis spectrum files.

Two formats for now: JCAMP-DX, which most instruments can export, and plain
two-column text. Everything else gets converted to those by the vendor
software, so these two cover a lot of ground without reverse-engineering
anybody's binary format.
"""

import re
import numpy as np


class SpectrumError(Exception):
    """The file could not be read as a spectrum. The message says why."""


class Spectrum:
    """One spectrum: positions, values, and what both of them mean.

    `kind` is "absorbance" or "transmittance". Keeping it on the object
    rather than guessing later is the point: the same numbers mean
    opposite things in the two cases, and a peak finder that gets it
    wrong reports the gaps between bands.

    `xunit` is "cm-1", "nm", or None when the file does not say. `guessed`
    is True when `kind` was decided from the shape of the data. `gas` is True
    when the file says the sample was a gas, whose bands are shifted. `notes`
    lists, in plain words, everything the reader had to assume or repair.
    """

    def __init__(self, x, y, kind, title="", source="", xunit=None,
                 guessed=False, notes=(), gas=False):
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        notes = list(notes)
        if x.size != y.size:
            raise SpectrumError("the file has a different number of x and y values")
        if kind not in ("absorbance", "transmittance"):
            raise SpectrumError(f"unknown kind of y axis: {kind}")

        good = np.isfinite(x) & np.isfinite(y)
        if not good.all():
            notes.append(f"{int((~good).sum())} missing points dropped")
            x, y = x[good], y[good]
        if x.size < 10:
            raise SpectrumError(f"only {x.size} points: too few to be a spectrum")

        # store with x increasing, whichever way the file ran
        if x[0] > x[-1]:
            x, y = x[::-1], y[::-1]
        steps = np.diff(x)
        if np.any(steps <= 0):
            # A few points out of order is a file joined from two scans,
            # which sorting repairs. Many means the column was misread, and
            # sorting would turn a wrong reading into a plausible one. The
            # one-in-twenty line between them is a judgement, not a
            # measurement.
            if np.mean(steps <= 0) > 0.05:
                raise SpectrumError(
                    "the x column does not run in order, so it is probably "
                    "not a wavenumber or wavelength column")
            x, first = np.unique(x, return_index=True)
            y = y[first]
            notes.append("points were out of order and have been sorted")

        self.x = x
        self.y = y
        self.kind = kind
        self.title = title
        self.source = source
        self.xunit = xunit
        self.guessed = guessed
        self.notes = notes
        self.gas = gas

    def with_y(self, y, kind):
        """The same spectrum with new y values, keeping everything else."""
        return Spectrum(self.x, y, kind, self.title, self.source, self.xunit,
                        self.guessed, self.notes, self.gas)

    def __repr__(self):
        return (f"Spectrum({self.x.size} points, "
                f"{self.x[0]:.0f}-{self.x[-1]:.0f} {self.xunit or 'cm-1?'}, "
                f"{self.kind})")


def _guess_kind(y):
    """Decide absorbance or transmittance from the numbers alone.

    Bands point up in absorbance and down in transmittance, so what matters
    is which side of the typical value the long excursions fall on. An
    absorbance above 10 cannot be measured, so values that large are percent
    transmittance whatever their shape.
    """
    top = float(np.max(y))
    if top > 10:
        return "transmittance"
    middle = float(np.median(y))
    points_down = middle - float(np.min(y)) > top - middle
    return "transmittance" if points_down and top > 0.5 else "absorbance"


# ---------------------------------------------------------------- JCAMP-DX

# A y value in the compressed forms carries its leading digit as a letter.
# The letter also says what the number means: a value of its own (SQZ), a
# difference from the one before (DIF), or how many times to repeat the last
# one (DUP).
_SQZ = {c: str(i) for i, c in enumerate("@ABCDEFGHI")}
_SQZ.update({c: "-" + str(i + 1) for i, c in enumerate("abcdefghi")})
_DIF = {c: str(i) for i, c in enumerate("%JKLMNOPQR")}
_DIF.update({c: "-" + str(i + 1) for i, c in enumerate("jklmnopqr")})
_DUP = {c: i + 1 for i, c in enumerate("STUVWXYZs")}

# There is no exponent here on purpose. In the compressed forms E is a digit
# (+5), so "400E12" is x = 400 followed by y = 512. Reading it as 4e14 loses
# the first value of the line. Lines with real exponents are plain numbers
# separated by spaces and never reach this pattern.
_TOKEN = re.compile(r"[@A-Ia-i%J-Rj-rS-Zs][0-9.]*|[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)|\?")


def _plain_numbers(line):
    """The line as floats if it is nothing but separated numbers, else None."""
    parts = re.split(r"[\s,;]+", line.strip(" \t,;"))
    if len(parts) < 2:
        return None
    try:
        return [float(p) for p in parts]
    except ValueError:
        return None


def _decode_line(line):
    """Decode one data line: (x, [y...], whether it ended on a difference)."""
    plain = _plain_numbers(line)
    if plain is not None:
        return plain[0], plain[1:], False

    tokens = _TOKEN.findall(line)
    if _TOKEN.sub("", line).strip(" \t,;"):
        raise SpectrumError(
            f"a data line holds characters that are not data: {line.strip()[:40]!r}")
    if not tokens:
        return None, [], False
    try:
        x = float(tokens[0])
    except ValueError:
        raise SpectrumError(
            f"a data line does not start with a number: {line.strip()[:40]!r}"
        ) from None

    ys = []
    last_diff = None   # set while the line is running in DIF form

    for tok in tokens[1:]:
        head, rest = tok[0], tok[1:]

        if head == "?":                      # the format's mark for "no value"
            ys.append(float("nan"))
            last_diff = None
        elif head in _DUP:
            if not ys:
                raise SpectrumError("the file repeats a value before giving one")
            count = int(str(_DUP[head]) + rest)
            # The count includes the value already stored, so one fewer is
            # added. After a difference it is the difference that repeats,
            # not the value: the series keeps climbing by the same step.
            for _ in range(count - 1):
                ys.append(ys[-1] + (last_diff or 0.0))
        elif head in _DIF:
            if not ys:
                raise SpectrumError("the file gives a difference before any value")
            last_diff = float(_DIF[head] + rest)
            ys.append(ys[-1] + last_diff)
        else:
            ys.append(float(_SQZ[head] + rest) if head in _SQZ else float(tok))
            last_diff = None

    return x, ys, last_diff is not None


def _decode_asdf(line):
    """Turn one JCAMP data line into (x, [y...]).

    Returns the y values as plain floats, with DIF differences already added
    up and DUP repeats already expanded. A DIF line repeats its last y value
    as the first value of the next line, which the caller drops.
    """
    x, ys, _ = _decode_line(line)
    return x, ys


def _records(text):
    """Split a JCAMP file into (label, value, following lines) records.

    Labels are compared the way the standard says to: ignoring case, spaces,
    dashes, slashes and underscores. Everything after $$ is a comment.
    """
    records = []
    for raw in text.splitlines():
        line = raw.split("$$", 1)[0].rstrip()
        m = re.match(r"\s*##([^=]*)=(.*)", line)
        if m:
            label = re.sub(r"[\s\-/_]", "", m.group(1)).upper()
            records.append((label, m.group(2).strip(), []))
        elif records and line.strip():
            records[-1][2].append(line)
    return records


def _data_blocks(records):
    """The blocks of the file that hold a spectrum, as (headers, form, lines).

    A compound file nests several spectra, each with its own title, units and
    scale factors. Headers must come from the block the data is in.
    """
    blocks, headers = [], {}
    for label, value, lines in records:
        if label == "TITLE":
            headers = {}
        if label in ("XYDATA", "XYPOINTS"):
            blocks.append((headers, value.upper().replace(" ", ""), lines))
        else:
            headers.setdefault(label, value)
    return blocks


def _number(headers, label, default=None):
    value = headers.get(label, "")
    if not value:
        return default
    try:
        return float(value.split()[0])
    except ValueError:
        raise SpectrumError(
            f"the header {label} should be a number but reads {value!r}") from None


# Techniques that share the file format. Their bands would be read against an
# infrared table with full confidence and no meaning at all.
_NOT_ABSORPTION = ("NMR", "MASS", "RAMAN", "FID", "CHROMATO", "NEUTRON",
                   "DIFFRACTION", "MOBILITY", "INTERFEROGRAM", "FLUORESCENCE")


def _x_unit(headers):
    """Returns ("cm-1", "um" or "nm") and a note if it had to be assumed."""
    text = re.sub(r"[\s^]", "", headers.get("XUNITS", "")).upper()
    if text in ("1/CM", "CM-1", "/CM") or "WAVENUMBER" in text \
            or "CM-1" in text or "1/CM" in text:
        return "cm-1", None
    if "NANOM" in text or text == "NM" or "(NM)" in text:
        return "nm", None
    # "UM" alone must match exactly: the word WAVENUMBER contains it.
    if "MICROM" in text or "MICRON" in text or text in ("UM", "\u00b5M", "(UM)"):
        return "um", None
    if text == "WAVELENGTH":
        raise SpectrumError(
            "the x axis is a wavelength, but the file does not say whether "
            "in nanometres or micrometres")
    if not text:
        return "cm-1", "the file does not name its x units; cm-1 was assumed"
    raise SpectrumError(
        f"the x axis is in {headers['XUNITS']!r}, which is not a wavenumber "
        "or a wavelength")


def _paired_points(lines, xfactor, yfactor):
    """Read (XY..XY) data, where every point carries its own x."""
    values = []
    for line in lines:
        for part in re.split(r"[\s,;]+", line.strip(" \t,;")):
            try:
                values.append(float(part))
            except ValueError:
                raise SpectrumError(
                    f"a point is not a number: {part!r}") from None
    if len(values) % 2:
        raise SpectrumError("the list of points ends halfway through a pair")
    pairs = np.asarray(values, dtype=float).reshape(-1, 2)
    return pairs[:, 0] * xfactor, pairs[:, 1] * yfactor


def _stepped_points(lines, headers, xfactor, yfactor, notes):
    """Read (X++(Y..Y)) data, where each line gives one x and many y."""
    ys = []
    marks = []               # (index of the point, x written beside it)
    after_difference = False
    for line in lines:
        x, batch, ends_on_difference = _decode_line(line)
        if not batch:
            continue
        marks.append((len(ys) - (1 if after_difference else 0), x * xfactor))
        if after_difference:
            # A line that ends on a difference has its last value restated at
            # the start of the next. That is the format's own error check, so
            # a mismatch means the numbers after it are wrong.
            if abs(batch[0] - ys[-1]) > 1e-6 * max(1.0, abs(ys[-1])):
                raise SpectrumError(
                    "the file fails its own consistency check: a data line "
                    f"should begin with {ys[-1]:g} but begins with {batch[0]:g}")
            batch = batch[1:]
        ys.extend(batch)
        after_difference = ends_on_difference
    if not ys:
        raise SpectrumError("the data block is empty")

    y = np.asarray(ys, dtype=float) * yfactor
    at = np.array([m[0] for m in marks], dtype=float)
    written = np.array([m[1] for m in marks], dtype=float)

    # The declared range gives the best x axis: spacing follows from the
    # number of points, without the rounding of the figures on each line.
    # FIRSTX and LASTX are already in real units. Only the figures inside the
    # data block are scaled by XFACTOR.
    firstx = _number(headers, "FIRSTX")
    lastx = _number(headers, "LASTX")
    if firstx is not None and lastx is not None and y.size > 1:
        x = np.linspace(firstx, lastx, y.size)
        slack = 2 * abs(x[1] - x[0]) + abs(xfactor)
        if np.all(np.abs(np.interp(at, np.arange(y.size), x) - written) <= slack):
            return x, y
        notes.append("the declared x range does not match the data; the "
                     "figures beside the data were used instead")

    # Otherwise rebuild x from the lines themselves.
    if len(marks) < 2:
        raise SpectrumError("the file does not say what range it covers")
    step = (written[-1] - written[-2]) / (at[-1] - at[-2])
    deltax = _number(headers, "DELTAX")
    if deltax is not None and abs(deltax) > 0:
        step = np.copysign(deltax, step)
    end = written[-1] + step * (y.size - 1 - at[-1])
    x = np.interp(np.arange(y.size), np.append(at, y.size - 1 + 1e-9),
                  np.append(written, end))
    return x, y


def read_jcamp(path):
    """Read a JCAMP-DX file (.jdx, .dx, .jcm)."""
    with open(path, encoding="latin-1") as fh:
        blocks = _data_blocks(_records(fh.read()))
    if not blocks:
        raise SpectrumError("this JCAMP file holds no spectrum data block")

    headers, form, lines = blocks[0]
    notes = []
    if len(blocks) > 1:
        notes.append(f"the file holds {len(blocks)} spectra; this is the first")

    technique = headers.get("DATATYPE", "").upper()
    if any(word in technique for word in _NOT_ABSORPTION):
        raise SpectrumError(
            f"this is a file of type {headers['DATATYPE']!r}, not an infrared "
            "or UV-Vis absorption spectrum")

    xunit, note = _x_unit(headers)
    if note:
        notes.append(note)

    xfactor = _number(headers, "XFACTOR", 1.0)
    yfactor = _number(headers, "YFACTOR", 1.0)
    if "XY..XY" in form:
        x, y = _paired_points(lines, xfactor, yfactor)
    else:
        x, y = _stepped_points(lines, headers, xfactor, yfactor, notes)
    if not y.size:
        raise SpectrumError("the data block is empty")

    declared = _number(headers, "NPOINTS")
    if declared is not None and int(declared) != y.size:
        notes.append(f"the file promises {int(declared)} points and holds {y.size}")

    if xunit == "um":
        if np.any(x <= 0):
            raise SpectrumError("a wavelength of zero or less cannot be converted")
        x, xunit = 1e4 / x, "cm-1"

    yunits = headers.get("YUNITS", "").upper()
    guessed = False
    if yunits.startswith("LOG") and "EPS" in yunits:
        raise SpectrumError(
            "the y axis is the logarithm of the absorptivity, whose bands and "
            "edges have a different shape from absorbance")
    if "TRANS" in yunits:
        kind = "transmittance"
    elif "REFLECT" in yunits:
        kind = "transmittance"
        notes.append("reflectance, read as log(1/R)")
    elif "ABSORB" in yunits or "KUBELKA" in yunits:
        kind = "absorbance"
    else:
        kind, guessed = _guess_kind(y[np.isfinite(y)]), True

    # Percent transmittance comes in as 0-100; the rest of the program wants 0-1.
    if kind == "transmittance" and ("%" in yunits or "PERCENT" in yunits
                                    or np.nanmax(y) > 2.0):
        y = y / 100.0

    return Spectrum(x, y, kind, title=headers.get("TITLE", ""),
                    source=str(path), xunit=xunit, guessed=guessed, notes=notes,
                    gas=bool(re.search(r"\b(GAS|VAPOU?R)\b",
                                       headers.get("STATE", "").upper())))


# ------------------------------------------------------------------- text

def _split_row(line):
    """The first two fields of a text row, as strings with decimal points.

    Much of the world writes 4000,5 for 4000.5. When something other than a
    comma separates the columns, a comma inside a field is a decimal mark.
    Splitting on it instead turns "4000,5;0,98" into x = 4000 and y = 5,
    which reads without complaint and is wrong everywhere.
    """
    for separator in (";", "\t", None):
        parts = [p.strip() for p in line.split(separator)]
        parts = [p for p in parts if p]
        if len(parts) >= 2 and not parts[0].endswith(","):
            return [p.replace(",", ".") if p.count(",") == 1 else p
                    for p in parts[:2]]
    parts = [p.strip() for p in line.split(",") if p.strip()]
    if len(parts) == 4 and all(re.fullmatch(r"-?\d+", p) for p in parts):
        raise SpectrumError(
            "commas are used both between columns and as decimal marks, so the "
            "columns cannot be told apart; export with semicolons or tabs")
    return parts[:2]


def read_text(path, kind=None):
    """Read a two-column text file: wavenumber or wavelength, then value.

    Separator can be a comma, a semicolon, a tab or spaces. Header lines that
    do not parse as numbers are skipped.
    """
    xs, ys = [], []
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line[0] in "#;%":
                continue
            parts = _split_row(line)
            if len(parts) < 2:
                continue
            try:
                a, b = float(parts[0]), float(parts[1])
            except ValueError:
                continue       # a header row
            xs.append(a)
            ys.append(b)

    if len(xs) < 10:
        raise SpectrumError(
            "found fewer than 10 numeric rows: is this a two-column spectrum file?")

    x = np.asarray(xs)
    y = np.asarray(ys)

    guessed = kind is None
    if guessed:
        kind = _guess_kind(y[np.isfinite(y)])
    if kind == "transmittance" and np.nanmax(y) > 2.0:
        y = y / 100.0

    return Spectrum(x, y, kind, title="", source=str(path), guessed=guessed)


def read(path, kind=None):
    """Read any supported file, telling the formats apart by their content.

    The extension is not enough: a JCAMP file saved as .txt parses as two
    columns, one point per line, with most of the spectrum thrown away.
    """
    with open(path, encoding="latin-1") as fh:
        start = fh.read(4000)
    if re.search(r"^\s*##[^=\n]*=", start, re.MULTILINE):
        try:
            return read_jcamp(path)
        except SpectrumError as exc:
            # Only the missing-data-block case falls through. A file the
            # JCAMP reader refused for being an NMR or mass spectrum, or
            # for failing its own consistency checks, stays refused: the
            # fallback is for a layout it does not know, not a licence to
            # reinterpret a file it understood and rejected.
            if "no spectrum data block" not in str(exc):
                raise
            try:
                return read_text(path, kind=kind)
            except SpectrumError:
                raise exc from None
            # JCAMP-style headers do not make a JCAMP file. RRUFF, among
            # others, writes a block of ##KEY=VALUE lines and then plain
            # comma-separated pairs with no ##XYDATA at all. Without this
            # fallback every one of those files is refused, which is most
            # of the freely available measured infrared data there is.
            pass
    return read_text(path, kind=kind)
