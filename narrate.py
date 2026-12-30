"""Writing the reading out in prose.

The tables say what matched. This says what a colleague would say if they
looked over your shoulder: here is what it looks like, here is the part I
am not sure about, here is what would settle it.

Composed from the structured reading rather than from templates with slots,
so that a spectrum with one clear answer and a spectrum with none do not
come out sounding the same.
"""


def _join(items, final="and"):
    items = list(items)
    if not items:
        return ""
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} {final} {items[1]}"
    return ", ".join(items[:-1]) + f" {final} {items[-1]}"


def _strongest_uncertainty(reading):
    """The assignment most worth doubting: a strong band with real rivals.

    A rival only counts if it would change what the chemist concludes.
    Structural hydroxyl against hydrogen-bonded O-H is two names for the
    same bond and warning about it wastes the reader's attention; an
    alkene against a carbonyl is a different compound entirely.
    """
    best = None
    for a in reading.assignments:
        if a.confidence == "tentative" or a.demoted_by:
            continue
        rivals = []
        for b in reading.assignments:
            if b.band is not a.band or b is a:
                continue
            if b.confidence not in ("likely", "possible"):
                continue
            if _says_the_same(a.text, b.text):
                continue
            rivals.append(b)
        if not rivals:
            continue
        # a disagreement across families is the most worth raising
        crosses = any(r.rule.get("family") != a.rule.get("family")
                      for r in rivals)
        score = a.band.relative + 0.1 * len(rivals) + (0.5 if crosses else 0)
        if best is None or score > best[0]:
            best = (score, a, rivals)
    return best


_SAME = [{"hydroxyl", "o-h"}, {"water", "o-h"}, {"amide"}]


def _says_the_same(one, other):
    """Whether two assignments name the same bond in different words."""
    a, b = one.lower(), other.lower()
    for group in _SAME:
        if any(w in a for w in group) and any(w in b for w in group):
            return True
    return False


def narrate(reading):
    """A few sentences of plain prose about the sample."""
    if not reading.bands:
        return ("This spectrum holds no bands above its own noise. Either "
                "the sample absorbs nothing in this range, or the "
                "measurement did not work. Check the background and the "
                "sample loading before reading anything into it.")

    parts = list(reading.warnings)

    # --- what it is
    # A conclusion that is a special case of another says all the other does.
    refined = {c.get("refines") for c in reading.conclusions}
    named = [c for c in reading.conclusions if c["id"] not in refined]
    if named:
        parts.append(f"This reads as {_join(_an(c['concludes']) for c in named)}."
                     if len(named) == 1 else
                     "The bands point to "
                     f"{_join(_an(c['concludes']) for c in named)}, together.")
        parts += [c["because"] for c in named]
        if len({c["implies"] for c in named}) > 1:
            parts.append(
                "One of these is organic and one is not. Either the sample "
                "is a mixture or a hybrid, or one of the two is wrong.")
    else:
        firm = [a for a in reading.assignments
                if a.confidence == "likely" and not a.demoted_by
                and a.rule.get("family") != "artefact"]
        if firm:
            groups = []
            for a in firm[:4]:
                short = a.text.split("(")[0].strip().rstrip(",")
                if short not in groups:
                    groups.append(short)
            parts.append(
                "No single compound class follows from this spectrum, but "
                f"{_join(groups)} {'are' if len(groups) > 1 else 'is'} "
                "indicated.")
            parts.append(
                "A combination of bands is what settles a class; these "
                "stand on their own.")
        else:
            parts.append(
                "Nothing in this spectrum matches a correlation strongly "
                "enough to name. The bands are listed, but they are better "
                "read against a reference spectrum of something you expect.")

    # --- what is doubtful
    doubt = _strongest_uncertainty(reading)
    if doubt:
        _, assignment, rivals = doubt
        alternatives = [r.text.split("(")[0].strip().rstrip(",")
                        for r in rivals[:2]]
        parts.append(
            f"The band at {assignment.band.position:.0f} is the one to be "
            f"careful about: it is read here as "
            f"{assignment.text.split('(')[0].strip().rstrip(',')}, but "
            f"{_join(alternatives, 'or')} would look the same.")
        if assignment.rule.get("confirm_with"):
            parts.append(assignment.rule["confirm_with"])

    # --- what is not the sample
    if reading.artefacts:
        names = _join(sorted({a.text for a in reading.artefacts}))
        parts.append(
            f"Before reading further, note that {names} appears in this "
            "spectrum. It almost always comes from the air in the "
            "instrument, not from the compound, and should not be assigned "
            "without a fresh background.")

    # --- what it is not
    if reading.absences:
        if len(reading.absences) == 1:
            parts.append(reading.absences[0])
        else:
            parts.append("The spectrum also rules out a good deal: "
                         + " ".join(reading.absences))

    return " ".join(parts)


def _an(noun):
    return ("an " if noun[0].lower() in "aeiou" else "a ") + noun
