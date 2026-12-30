"""Turning a list of bands into a reading of the sample.

Three passes. First every band is matched against the correlation table,
which gives a set of candidate assignments with a confidence. Then the
combination rules look for pairs and triples that mean more together than
apart, and demote the single-band guesses they outrank. Last, the regions
with no band at all are reported, because what a spectrum rules out is
often more certain than what it suggests.
"""

from peaks import BandList
from rules_data import ALL_RULES, COMBINATIONS, ABSENCES, VAPOUR_BEND


def _as_tuple(value):
    if value is None:
        return None
    return (value,) if isinstance(value, str) else tuple(value)


class Assignment:
    """One candidate explanation for one band."""

    def __init__(self, band, rule, confidence, reasons):
        self.band = band
        self.rule = rule
        self.confidence = confidence        # "likely", "possible", "tentative"
        self.reasons = reasons              # why it is not higher
        self.demoted_by = None              # set if a combination outranks it

    @property
    def id(self):
        return self.rule["id"]

    @property
    def fits(self):
        """Whether the band has the shape and strength the rule expects."""
        shape = _as_tuple(self.rule.get("shape"))
        strength = _as_tuple(self.rule.get("strength"))
        return ((not shape or self.band.shape in shape)
                and (not strength or self.band.strength in strength))

    @property
    def text(self):
        return self.rule["assigns"]

    def __repr__(self):
        return (f"Assignment({self.band.position:.0f} cm-1, "
                f"{self.rule['id']}, {self.confidence})")


class Reading:
    """Everything the program concluded about one spectrum."""

    def __init__(self, bands, assignments, conclusions, absences, artefacts,
                 warnings=()):
        self.bands = bands
        self.assignments = assignments      # list, strongest first per band
        self.conclusions = conclusions      # fired combination rules
        self.absences = absences            # what the spectrum rules out
        self.artefacts = artefacts          # bands that are not the sample
        self.warnings = list(warnings)      # reasons to trust it all less


def _match_one(band, rule):
    """Score a band against a rule. Returns an Assignment or None."""
    if not (rule["low"] <= band.position <= rule["high"]):
        return None
    if band.fwhm < rule.get("min_fwhm", 0):
        return None

    reasons = []
    score = 2                               # 2 likely, 1 possible, 0 tentative

    want_shape = _as_tuple(rule.get("shape"))
    if want_shape and band.shape not in want_shape:
        # For most rules the shape is typical, and a band of another shape
        # is still worth offering at lower confidence. For a few it is the
        # defining feature: a carboxylic acid O-H is recognised by being
        # enormously broad, and a medium band in the same region is a C-H
        # stretch. Those rules say so, and refuse the match outright.
        if rule.get("shape_required"):
            return None
        score -= 1
        reasons.append(
            f"this band is {band.shape}; the assignment usually gives "
            f"{' or '.join(want_shape)}")

    want_strength = _as_tuple(rule.get("strength"))
    if want_strength and band.strength not in want_strength:
        score -= 1
        reasons.append(
            f"this band is {band.strength}; the assignment usually gives "
            f"{' or '.join(want_strength)}")

    # A band sitting at the very edge of a range is weaker evidence than one
    # in the middle of it.
    width = rule["high"] - rule["low"]
    if width > 0:
        edge = min(band.position - rule["low"], rule["high"] - band.position)
        if edge < 0.08 * width:
            score -= 1
            reasons.append("the band sits at the edge of the expected range")

    confidence = ("tentative", "possible", "likely")[max(score, 0)]
    return Assignment(band, rule, confidence, reasons)


def _holds_together(a, assignments, bands):
    """Check the conditions a rule sets on more than one band."""
    lines = [o.band for o in assignments if o.rule is a.rule]
    if len(lines) < a.rule.get("needs_lines", 1):
        return False
    if max(b.position for b in lines) <= a.rule.get("needs_above", 0):
        return False
    return not (a.rule.get("never_strong")
                and any(b.strength == "strong" for b in bands
                        if a.rule["low"] <= b.position <= a.rule["high"]))


def _evidence(combo, assignments):
    """The assignments that support a combination, or None if any is missing.

    A combination is a strong claim, so it is built only from matches the
    engine is reasonably sure of, whose bands look as they should. Letting a weak band stand in for a strong one read a hydrocarbon
    with a trace at 1680 as a carboxylic acid.
    """
    usable = [a for a in assignments
              if a.confidence != "tentative" and a.demoted_by is None]
    # A blocking band normally has to be substantial before it counts: a
    # trace of oxidation should not stop a hydrocarbon being named. But
    # some conclusions are about a band being absent altogether, and for
    # those any trace of it is disqualifying. "Anhydrous" means no water,
    # not little water: hydrotalcite's interlayer band is weak beside its
    # carbonate stretch, and at the usual threshold the mineral came out
    # as both hydrated and anhydrous at once.
    floor = combo.get("unless_above", 0.10)
    for name in combo.get("unless", ()):
        if any(a.id == name and a.band.relative >= floor for a in usable):
            return None
    evidence = []
    for need in combo["requires"]:
        if isinstance(need, tuple):
            # A choice between rules went through unchecked: neither the
            # intensity floor nor the shape nor even `fits` was applied,
            # so "either of these two bands" accepted a trace in the wrong
            # shape. Every branch is held to the same standard now.
            at_least = combo.get("at_least", {})
            shapes = combo.get("shapes", {})
            found = [a for a in usable if a.id in need and a.fits
                     and a.band.relative >= at_least.get(a.id, 0)
                     and (a.id not in shapes or a.band.shape in shapes[a.id])]
        else:
            shapes = combo.get("shapes", {}).get(need)
            found = [a for a in usable if a.id == need and a.fits
                     and a.band.relative >= combo.get("at_least", {}).get(need, 0)
                     and (shapes is None or a.band.shape in shapes)]
        if not found:
            return None
        evidence += found
    return evidence


def interpret(bands):
    """Read a list of Bands and return a Reading.

    Statements about what is absent are made only for a BandList, which
    knows what was measured. From a plain list nothing can be ruled out.
    """
    assignments = [found for band in bands for rule in ALL_RULES
                   if (found := _match_one(band, rule)) is not None]
    assignments = [a for a in assignments
                   if _holds_together(a, assignments, bands)]

    # Some assignments only stand up with a partner band: a nitro group
    # gives its two bands together or not at all, and so does a sulfone.
    # Without the partner the match drops to tentative, which is what stops
    # an inorganic powder being offered a confident sulfone.
    present = {a.id for a in assignments}
    for a in assignments:
        if any(n not in present for n in a.rule.get("needs", ())):
            a.confidence = "tentative"
            a.reasons.append(
                "the band this assignment needs alongside it is not present")

    if any(a.id == "H2O_VAPOUR_HIGH" for a in assignments):
        low, high = VAPOUR_BEND
        for a in assignments:
            if a.band.shape == "sharp" and low <= a.band.position <= high:
                a.confidence = "tentative"
                a.reasons.append("water vapour is in this spectrum and has "
                                 "sharp lines here")

    warnings = []
    gas = getattr(bands, "gas", False)
    if gas:
        warnings.append(
            "The file says this is a gas. The table describes liquids and "
            "solids, and a gas absorbs up to 30 cm-1 higher, enough to make a "
            "ketone look like an ester. Read the carbonyl region with care.")

    conclusions = []
    for combo in COMBINATIONS:
        if gas and combo.get("not_gas"):
            continue
        evidence = _evidence(combo, assignments)
        if evidence is None:
            continue
        conclusions.append(combo)
        # Only other readings of the same bands are replaced. A second
        # carbonyl elsewhere in the spectrum is a different group.
        used = {id(a.band) for a in evidence}
        for a in assignments:
            if a.id in combo["outranks"] and a.demoted_by is None \
                    and id(a.band) in used:
                a.demoted_by = combo["concludes"]
        for a in evidence:
            a.confidence = "likely"

    # Once the combinations have decided what kind of sample this is, the
    # candidates from the other family are worth less: offering an alkene
    # above interlayer water, in a spectrum already read as a layered
    # hydroxide, is the kind of answer that makes a reader distrust the
    # whole report. Demoted rather than removed, because hybrids are real.
    families = {c["implies"] for c in conclusions if c.get("implies")}
    if len(families) == 1:
        decided = families.pop()
        for a in assignments:
            if a.rule.get("family") in ("organic", "inorganic") \
                    and a.rule["family"] != decided:
                if a.confidence == "likely":
                    a.confidence = "possible"
                elif a.confidence == "possible":
                    a.confidence = "tentative"
                a.reasons.append(
                    f"the rest of the spectrum reads as {decided}")

    artefacts = [a for a in assignments
                 if a.rule.get("family") == "artefact"]

    absences = [gap["means"] for gap in ABSENCES
                if _is_absent(gap, bands, conclusions)]

    # strongest band first, and within a band the most confident assignment
    order = {"likely": 0, "possible": 1, "tentative": 2}
    assignments.sort(key=lambda a: (-a.band.relative, order[a.confidence]))

    return Reading(bands, assignments, conclusions, absences, artefacts,
                   warnings)


def _is_absent(gap, bands, conclusions):
    """Whether the spectrum really shows that a region is empty."""
    if not isinstance(bands, BandList):
        return False
    # Not measured, or measured too poorly to have shown it.
    if bands.low > gap["low"] or bands.high < gap["high"]:
        return False
    if bands.detection > gap["weakest"]:
        return False
    # The report must not name a class and then rule it out.
    if any(c["id"] in gap["excludes"] for c in conclusions):
        return False

    # A region counts as empty only if no band REACHES into it. Testing
    # peak positions alone is wrong for exactly the bands that matter most:
    # a carboxylic acid O-H is centred near 3000 and spans 2500 to 3300.
    def reaches(band):
        half = max(band.fwhm, 10.0)
        return (band.position + half >= gap["low"]
                and band.position - half <= gap["high"])

    # Features that were seen but not listed count too, unless they are too
    # faint to be the band in question.
    faint = [b for b in bands.faint if b.relative >= gap["overlook"]]
    return not any(reaches(b) for b in list(bands) + faint)


# ------------------------------------------------------------- reporting

def report(reading, max_per_band=3, show_tentative=False):
    """The reading as plain text, in the order a chemist would want it.

    Only the best few candidates per band are printed, and the count of
    those left out is stated rather than hidden. A band in a crowded region
    can match a dozen rules, and printing all of them buries the two that
    matter under ten that do not.
    """
    if not reading.bands:
        return ("No bands found above the noise, so nothing can be identified "
                "and nothing can be ruled out.")

    out = []

    if reading.conclusions:
        out.append("WHAT THIS LOOKS LIKE")
        for c in reading.conclusions:
            out.append(f"  {c['concludes']}")
            out.append(f"      {c['because']}")
        out.append("")

    if reading.artefacts:
        out.append("NOT THE SAMPLE")
        for a in reading.artefacts:
            out.append(f"  {a.band.position:.0f} cm-1   {a.text}")
            if a.rule.get("note"):
                out.append(f"      {a.rule['note']}")
        out.append("")

    out.append("BAND BY BAND")

    by_band = {}
    for a in reading.assignments:
        if a in reading.artefacts:
            continue
        by_band.setdefault(id(a.band), []).append(a)

    for band in sorted(reading.bands, key=lambda b: -b.relative):
        candidates = by_band.get(id(band))
        if not candidates:
            continue
        out.append(f"  {band.position:7.0f} cm-1  {band.strength}, {band.shape}")

        shown = candidates if show_tentative else \
            [c for c in candidates if c.confidence != "tentative"] or candidates[:1]
        hidden = len(candidates) - len(shown[:max_per_band])

        for a in shown[:max_per_band]:
            line = f"      {a.confidence:<9} {a.text}"
            if a.demoted_by:
                line += f"   [superseded by {a.demoted_by}]"
            out.append(line)
            for r in a.reasons:
                out.append(f"                  but {r}")
            if a.rule.get("confounders"):
                out.append("                  could also be: "
                           + "; ".join(a.rule["confounders"]))
            if a.rule.get("confirm_with"):
                out.append(f"                  to confirm: {a.rule['confirm_with']}")

        if hidden > 0:
            out.append(f"                  ({hidden} weaker candidate"
                       f"{'s' if hidden > 1 else ''} not shown)")

    if reading.absences:
        out.append("")
        out.append("WHAT THE SPECTRUM RULES OUT")
        for text in reading.absences:
            out.append(f"  {text}")

    unexplained = [b for b in reading.bands
                   if not any(a.band is b for a in reading.assignments)]
    if unexplained:
        out.append("")
        out.append("NO ASSIGNMENT FOUND")
        for b in unexplained:
            out.append(f"  {b.position:7.0f} cm-1   {b.strength}, {b.shape}")
        out.append("  Bands in the fingerprint region often have no simple "
                   "assignment. This is expected, not a failure.")

    return "\n".join(out)
