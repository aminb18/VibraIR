"""The correlation table, as data.

Each entry says which band it matches and what that band indicates. Nothing
here is code: the file is meant to be read, argued with and corrected by a
chemist who disagrees, which is the point of using rules rather than a
model that cannot explain itself.

Ranges are in wavenumbers and describe liquids and solids. A gas absorbs up
to 30 cm-1 higher, which is enough to move a carbonyl into the next class.

`shape` and `strength` are optional; when given, a band that matches the
range but not the shape is reported at lower confidence rather than dropped,
because real spectra are untidy. Three fields are stricter:
  shape_required                      refuse another shape outright
  min_fwhm                            refuse a band narrower than this
  needs_lines, needs_above            the band only counts as one of at least
                                      this many, one of them above this
  never_strong                        does not apply if a strong band lies in
                                      the range: then it is the sample

`confounders` is not optional. Every entry must say what else produces the
same band, because an assignment offered without its alternatives is how a
student ends up certain and wrong.

Sources are named per entry: S = Socrates, Infrared and Raman Characteristic
Group Frequencies; SI = Silverstein, Spectrometric Identification of Organic
Compounds; N = Nakamoto, Infrared and Raman Spectra of Inorganic and
Coordination Compounds. The citations were written from general knowledge.
The ranges have since been checked against open tables (LibreTexts, the
University of Wisconsin and UCSC teaching tables, Spectroscopy magazine's
inorganic series), NOT against the three books themselves. Where the tables
differ slightly the wider range is used.
"""

# --------------------------------------------------------------- organic

ORGANIC = [
    # ---- O-H and N-H stretching, 3700-2500
    dict(id="OH_FREE", low=3580, high=3700, shape="sharp",
         assigns="O-H stretch, free (not hydrogen bonded)",
         note="Seen in dilute solution or a dry solid; in a neat sample the "
              "hydrogen-bonded broad band usually dominates instead.",
         confounders=["N-H stretch, which is usually weaker and lower",
                      "the structural hydroxyl of a mineral such as kaolinite "
                      "or brucite",
                      "residual moisture in the sample or the window"],
         source="S"),

    dict(id="OH_BONDED", low=3200, high=3600, shape="broad",
         strength=("medium", "strong"),
         assigns="O-H stretch, hydrogen bonded (alcohol, phenol or water)",
         note="The single most over-assigned band in infrared. A dry-looking "
              "sample that has sat in air, or a KBr disc pressed in a humid "
              "room, gives this band with no O-H in the compound at all.",
         confounders=["adsorbed or interlayer water",
                      "moisture in a KBr disc",
                      "N-H stretch, which is sharper and usually weaker"],
         confirm_with="A C-O stretch between 1000 and 1260 supports an "
                      "alcohol. A bending mode near 1630 with no C-O suggests "
                      "water instead.",
         source="S"),

    dict(id="OH_ACID", low=2500, high=3300, shape="broad", shape_required=True,
         # A crowded C-H stretch reaches 130 cm-1 at half height, and passed
         # as an acid O-H when "broad" was the only test. The acid band is
         # several hundred wide. 200 separates the two; it was chosen to lie
         # between them and not taken from a table.
         min_fwhm=200, needs=["CO_ACID"],
         assigns="O-H stretch of a carboxylic acid",
         note="Very broad, often running under the C-H bands and giving them "
              "a lumpy appearance. On its own it is only suggestive; with a "
              "carbonyl near 1700 it is close to conclusive.",
         confounders=["a strongly hydrogen bonded alcohol",
                      "an ammonium salt, which is broad in the same region"],
         confirm_with="Needs a carbonyl between 1680 and 1725.",
         source="SI"),

    dict(id="NH_PRIMARY", low=3300, high=3500, shape=("sharp", "medium"),
         strength=("weak", "medium"),
         assigns="N-H stretch, primary amine or amide",
         note="A primary amine gives two bands here, roughly 3400 and 3330. "
              "Seeing only one suggests a secondary amine instead.",
         confounders=["O-H, which is broader and usually stronger",
                      "the two bands can merge in a solid and look like one"],
         source="SI"),

    dict(id="NH_SECONDARY", low=3250, high=3400, shape=("sharp", "medium"),
         strength=("weak", "medium"),
         assigns="N-H stretch, secondary amine or amide (one band)",
         confounders=["a primary amine whose two bands have merged",
                      "O-H, which is broader"],
         source="SI"),

    dict(id="CH_ALKYNE", low=3260, high=3340, shape="sharp",
         strength=("medium", "strong"), shape_required=True, needs=["CC_ALKYNE"],
         assigns="terminal alkyne C-H stretch",
         note="Unusually sharp and strong for this region, which is what "
              "separates it from N-H.",
         confounders=["N-H stretch, which is weaker"],
         confirm_with="Needs the C-C triple bond stretch near 2100 to 2140.",
         source="SI"),

    dict(id="CH_AROMATIC", low=3000, high=3100, shape=("sharp", "medium"),
         assigns="aromatic or alkene C-H stretch",
         note="Above 3000 means unsaturated carbon; below means saturated. "
              "The dividing line is sharp and useful.",
         confounders=["a shoulder on a strong aliphatic C-H band"],
         confirm_with="Aromatic ring bands near 1600 and 1475, or an alkene "
                      "C=C near 1650.",
         source="SI"),

    dict(id="CH_ALIPHATIC", low=2840, high=3000,
         assigns="aliphatic C-H stretch",
         note="Present in almost every organic sample. Its absence is more "
              "informative than its presence.",
         confounders=["Nujol mull, which contributes its own strong bands "
                      "at 2920 and 2850"],
         source="SI"),

    dict(id="CH_ALDEHYDE", low=2690, high=2760, shape=("sharp", "medium"),
         shape_required=True, needs=["CO_ALDEHYDE"],
         strength=("weak", "medium"),
         assigns="aldehyde C-H stretch (lower half of the Fermi doublet)",
         note="Weak and easily missed, but close to diagnostic when it "
              "appears with a carbonyl. Look for its partner near 2820.",
         confounders=["a weak overtone"],
         confirm_with="Needs a carbonyl near 1720 to 1740.",
         source="SI"),

    # ---- triple bonds and cumulated double bonds, 2400-2000
    dict(id="CN_NITRILE", low=2210, high=2260, shape="sharp",
         assigns="nitrile C-N triple bond stretch",
         note="A sharp band in an otherwise empty region. Its strength varies "
              "enormously: beside an oxygen or a halogen it can vanish.",
         confounders=["an internal alkyne, 2190 to 2260, usually very weak",
                      "an isocyanate, 2250 to 2275, stronger and broader",
                      "a silane Si-H, 2100 to 2250"],
         source="SI"),

    dict(id="CC_ALKYNE", low=2100, high=2260, shape="sharp",
         strength=("weak", "medium"),
         assigns="alkyne C-C triple bond stretch",
         note="Near 2100 to 2140 in a terminal alkyne, 2190 to 2260 in an "
              "internal one. Weak, and absent altogether in a symmetrical internal alkyne "
              "where the vibration causes no dipole change.",
         confounders=["a nitrile, which is usually stronger and higher",
                      "an azide, thiocyanate or isothiocyanate, 2000 to 2175, "
                      "all strong",
                      "a metal cyanide or carbonyl"],
         source="SI"),

    # ---- carbonyl region, 1900-1600. Position within it is the whole game.
    # An anhydride gives two carbonyl bands, so it is two rules that need each
    # other. As a single rule it offered every ordinary ester as a likely
    # anhydride.
    dict(id="CO_ANHYDRIDE_HIGH", low=1790, high=1870,
         strength=("medium", "strong"), needs=["CO_ANHYDRIDE_LOW"],
         assigns="anhydride carbonyl (upper of the pair)",
         note="Roughly 1820 and 1760 together. A single band here is more "
              "likely an acid chloride.",
         confounders=["acid chloride, 1785 to 1815",
                      "a small-ring lactone or lactam"],
         source="SI"),

    dict(id="CO_ANHYDRIDE_LOW", low=1740, high=1790,
         strength=("medium", "strong"), needs=["CO_ANHYDRIDE_HIGH"],
         assigns="anhydride carbonyl (lower of the pair)",
         confounders=["ester", "a phenyl or vinyl ester, 1770 to 1780",
                      "a strained ring ketone"],
         source="SI"),

    dict(id="CO_ESTER", low=1730, high=1755, strength="strong",
         assigns="ester carbonyl",
         confounders=["aldehyde, which sits slightly lower",
                      "a strained ring ketone, which sits higher"],
         confirm_with="Needs a strong C-O stretch between 1000 and 1300.",
         source="SI"),

    # Separate from the ordinary ester because it lies where ketones do. An
    # ordinary ketone also has a band near 1200, so a C-O stretch cannot
    # settle the matter here and no combination rests on this one.
    dict(id="CO_ESTER_CONJ", low=1715, high=1730, strength="strong",
         assigns="ester carbonyl, conjugated with a ring or double bond",
         confounders=["ketone, which overlaps this range",
                      "aldehyde, which overlaps this range"],
         confirm_with="Needs two strong C-O bands, near 1280 and 1110.",
         source="SI"),

    dict(id="CO_ALDEHYDE", low=1685, high=1740, strength="strong",
         assigns="aldehyde carbonyl",
         note="1720 to 1740 when saturated, 1685 to 1710 when conjugated.",
         confounders=["ketone, which overlaps this range",
                      "ester, which sits slightly higher"],
         confirm_with="The C-H doublet near 2820 and 2720 settles it.",
         source="SI"),

    dict(id="CO_KETONE", low=1665, high=1730, strength="strong",
         assigns="ketone carbonyl",
         note="1705 to 1725 when saturated, 1665 to 1685 when conjugated. The "
              "default assignment for a strong band here, and the one to "
              "revise once the rest of the spectrum is read.",
         confounders=["carboxylic acid, which overlaps and sits lower",
                      "aldehyde, which overlaps and sits higher",
                      "conjugated ester, which has a strong C-O stretch as well",
                      "amide, which overlaps the conjugated end"],
         source="SI"),

    dict(id="CO_ACID", low=1680, high=1725, strength="strong",
         assigns="carboxylic acid carbonyl",
         confounders=["ketone, which overlaps this range"],
         confirm_with="The very broad O-H from 2500 to 3300 is what "
                      "distinguishes it from a ketone.",
         source="SI"),

    dict(id="CO_AMIDE", low=1630, high=1695, strength="strong",
         assigns="amide carbonyl (amide I band)",
         confounders=["an alkene C=C, which is much weaker",
                      "the bending mode of adsorbed water near 1630"],
         confirm_with="An amide II band near 1550, and N-H stretching "
                      "near 3300.",
         source="SI"),

    # ---- 1650-1300
    dict(id="CC_ALKENE", low=1620, high=1680, strength=("weak", "medium"),
         assigns="alkene C=C stretch",
         note="Weak, and absent in a symmetrical alkene.",
         confounders=["an amide carbonyl, which is much stronger",
                      "water bending near 1630",
                      "aromatic ring breathing near 1600"],
         source="SI"),

    dict(id="NH_BEND", low=1580, high=1650, strength=("medium", "strong"),
         assigns="N-H bend of a primary amine",
         confounders=["alkene C=C", "water bending near 1630"],
         source="SI"),

    dict(id="AMIDE_II", low=1510, high=1570, strength=("medium", "strong"),
         assigns="amide II band (N-H bend with C-N stretch)",
         confounders=["aromatic ring stretch near 1500",
                      "the asymmetric stretch of a nitro group",
                      "a carboxylate salt, 1540 to 1620"],
         source="SI"),

    dict(id="AROM_RING", low=1570, high=1620,
         assigns="aromatic ring C=C stretch",
         note="Aromatics give a pair, near 1600 and near 1475. One without "
              "the other is weak evidence.",
         confounders=["alkene C=C", "N-H bend",
                      "a carboxylate salt, whose pair near 1570 and 1420 "
                      "imitates the ring's"],
         confirm_with="The partner band near 1450 to 1510, and a C-H stretch "
                      "just above 3000.",
         source="SI"),

    dict(id="AROM_RING_2", low=1440, high=1510,
         assigns="aromatic ring C=C stretch (second of the pair)",
         confounders=["CH2 scissoring near 1465"],
         source="SI"),

    dict(id="NO2_ASYM", low=1500, high=1570, strength="strong", needs=["NO2_SYM"],
         assigns="nitro group, asymmetric stretch",
         confounders=["amide II", "aromatic ring stretch"],
         confirm_with="Needs the symmetric partner near 1340 to 1390.",
         source="SI"),

    dict(id="CH2_BEND", low=1440, high=1480,
         assigns="CH2 scissoring",
         confounders=["aromatic ring stretch near 1475",
                      "Nujol, which gives a band at 1460"],
         source="SI"),

    dict(id="CH3_BEND", low=1360, high=1390,
         assigns="CH3 symmetric bend",
         note="A split band here, roughly 1385 and 1370, indicates a gem "
              "dimethyl group.",
         confounders=["nitro symmetric stretch",
                      "interlayer carbonate in an inorganic sample",
                      "Nujol, which gives a band at 1375"],
         source="SI"),

    dict(id="NO2_SYM", low=1290, high=1390, strength="strong", needs=["NO2_ASYM"],
         assigns="nitro group, symmetric stretch",
         confounders=["CH3 bend, which is much weaker",
                      "C-N stretch of an aromatic amine",
                      "carbonate"],
         confirm_with="Needs the asymmetric partner near 1500 to 1570.",
         source="SI"),

    dict(id="SO2_ASYM", low=1300, high=1375, strength="strong", needs=["SO2_SYM"],
         assigns="sulfone or sulfonamide, asymmetric SO2 stretch",
         confounders=["nitro symmetric stretch",
                      "the methyl bend of a tert-butyl group"],
         confirm_with="Needs the symmetric partner near 1120 to 1180.",
         source="S"),

    # ---- fingerprint, 1300-600
    dict(id="CO_SINGLE", low=1000, high=1300, strength=("medium", "strong"),
         assigns="C-O single bond stretch (alcohol, ether, ester or acid)",
         note="Strong and nearly always present in an oxygen-containing "
              "compound, but its exact position says little on its own.",
         confounders=["C-N stretch of an amine",
                      "C-F stretch, 1000 to 1400",
                      "the C-C-C stretch of a ketone, 1100 to 1230",
                      "silicate, phosphate or sulfate in an inorganic sample"],
         source="SI"),

    dict(id="CN_AMINE", low=1020, high=1340, strength=("weak", "medium"),
         assigns="C-N stretch of an amine",
         note="1020 to 1250 on a saturated carbon, 1250 to 1340 on a ring.",
         confounders=["C-O stretch, which is usually stronger"],
         source="SI"),

    dict(id="SO2_SYM", low=1120, high=1180, strength="strong", needs=["SO2_ASYM"],
         assigns="sulfone or sulfonamide, symmetric SO2 stretch",
         confounders=["C-O stretch", "sulfate in an inorganic sample"],
         source="S"),

    dict(id="AROM_OOP", low=670, high=900,
         assigns="aromatic C-H out of plane bend",
         note="The pattern here reports the substitution of the ring. Two "
              "bands near 730 and 690 indicate a monosubstituted ring; a "
              "single band near 820 indicates para substitution.",
         confounders=["a metal-oxygen lattice band in an inorganic sample, "
                      "which also falls here",
                      "CH2 rocking near 720 in a long alkyl chain, such as a "
                      "fat or a wax",
                      "a C-Cl stretch, 550 to 850",
                      "an alkene =C-H bend",
                      "carbonate, which bends near 875 and 712"],
         source="SI"),
]


# ------------------------------------------------------------- inorganic
# Most interpretation tools are written for organic chemistry. These are the
# bands a materials chemist actually needs, and the reason this program is
# worth building rather than buying.

INORGANIC = [
    # No strength requirement. Intensity here is measured against the
    # strongest band in the spectrum, and in a simple hydroxide the O-H
    # stretch dwarfs everything: brucite's lattice band is a fifth of it
    # and was therefore "weak", which kept the mineral from being named.
    dict(id="M_O_LATTICE", low=350, high=800, shape=("medium", "broad"),
         shape_required=True,
         assigns="metal-oxygen lattice vibration",
         note="Characteristic of an oxide, hydroxide or layered hydroxide. "
              "The exact position depends on the metal and the structure, so "
              "treat it as confirming an inorganic framework rather than "
              "identifying a particular one.",
         confounders=["aromatic C-H out of plane bend, which falls in the "
                      "upper part of this range",
                      "a C-Cl or C-Br stretch in an organic sample",
                      "the bending modes of sulfate, phosphate or silicate"],
         source="N"),

    # Interlayer carbonate and the carbonate of a simple salt are kept apart.
    # They differ by 60 cm-1, and one range covering both would call damp
    # chalk a layered hydroxide.
    dict(id="CARBONATE", low=1340, high=1400, shape=("medium", "broad"),
         strength=("medium", "strong"),
         assigns="interlayer carbonate, asymmetric stretch",
         note="In a layered double hydroxide this is usually the interlayer "
              "anion, and it appears whether or not it was intended: a "
              "synthesis open to air picks up carbonate from dissolved CO2.",
         confounders=["nitrate, which sits near 1384 and is sharper",
                      "CH3 bend in an organic sample"],
         confirm_with="A weaker band near 860 to 880 supports carbonate.",
         source="N"),

    dict(id="CARBONATE_SALT", low=1400, high=1500, shape=("medium", "broad"),
         strength=("medium", "strong"),
         assigns="carbonate of a simple salt, asymmetric stretch",
         note="Calcite near 1420, often very broad.",
         confounders=["aromatic ring stretch or CH2 scissoring in an organic "
                      "sample",
                      "ammonium, near 1400",
                      "a carboxylate salt, near 1420"],
         confirm_with="A sharp band near 875, and one near 712 for calcite.",
         source="N"),

    dict(id="CARBONATE_OOP", low=850, high=890, strength=("weak", "medium"),
         assigns="carbonate, out of plane bend",
         confounders=["aromatic C-H out of plane bend",
                      "nitrate, which bends near 836"],
         source="N"),

    # Not shape-required: nitrate is sharper than carbonate, but only
    # relatively. The two overlap near 1384 and the honest answer is to
    # offer both and say which is which, not to pick one silently.
    # Calcite's in-plane bend. Added after running the program on measured
    # RRUFF spectra, where this band was offered as an aromatic C-H bend
    # in eight calcite samples and nothing named the mineral at all.
    dict(id="CARBONATE_IP", low=690, high=730, shape="sharp",
         strength=("weak", "medium"),
         assigns="carbonate, in-plane bend",
         note="Weak and sharp, near 712 in calcite. On its own it says "
              "little; with the strong asymmetric stretch and the "
              "out-of-plane bend it completes the carbonate pattern.",
         confounders=["aromatic C-H out of plane bend, which covers the "
                      "same wavenumbers",
                      "a metal-oxygen lattice band"],
         source="N"),

    dict(id="NITRATE", low=1355, high=1400, shape="sharp",
         assigns="nitrate, asymmetric stretch",
         note="Sharper than carbonate and usually centred near 1384. In a "
              "layered hydroxide made from nitrate salts, this band and the "
              "carbonate band often both appear and are easily confused.",
         confounders=["carbonate, which is broader",
                      "nitrate impurity in the KBr of the disc",
                      "CH3 bend in an organic sample"],
         source="N"),

    # Silicates are the commonest minerals there are, and borates sit on
    # top of the carbonate region. Without rules of their own both were
    # being read as carbonates: measured against 825 confirmed formulas,
    # kernite, meyerhofferite, tremolite and dumortierite all came back
    # as carbonate minerals. Their giveaway is a dominant band near 950
    # to 1050, where a carbonate has only a weak bend.
    dict(id="SILICATE", low=850, high=1150, strength="strong",
         assigns="silicate, Si-O stretch",
         note="The strongest band in almost every silicate. A carbonate "
              "has a band in this region too, but a weak one: the "
              "difference is which band dominates the spectrum.",
         confounders=["sulfate, which is narrower and higher",
                      "borate, which falls in the same place",
                      "phosphate", "a C-O stretch in an organic sample"],
         source="N"),

    dict(id="BORATE", low=1300, high=1450, shape=("medium", "broad"),
         assigns="borate, B-O stretch",
         note="Borates absorb across the carbonate region as well as near "
              "950, which is why a borate without a rule of its own reads "
              "as a carbonate.",
         confounders=["carbonate, which is what this is most often "
                      "mistaken for", "nitrate"],
         source="N"),

    dict(id="SULFATE", low=1080, high=1150, strength="strong",
         assigns="sulfate, asymmetric stretch",
         confounders=["C-O stretch in an organic sample",
                      "silica, whose main band is at 1085 to 1100, with "
                      "partners near 800 and 465",
                      "phosphate, 1000 to 1100"],
         confirm_with="A sharper band between 610 and 680.",
         source="N"),

    dict(id="OH_STRUCTURAL", low=3400, high=3750, strength=("medium", "strong"),
         assigns="structural hydroxyl of a hydroxide or layered hydroxide",
         note="In a layered double hydroxide this band and the interlayer "
              "water band near 1630 travel together. Broad there; sharp in "
              "brucite (3698), kaolinite (3695 to 3620) and on silica (3740).",
         confounders=["adsorbed water", "the overtone of a carbonyl, always weak", "alcohol O-H in an organic sample"],
         confirm_with="Interlayer water bending near 1630, and a "
                      "metal-oxygen band below 800.",
         source="N"),

    dict(id="H2O_BEND", low=1580, high=1660, shape=("medium", "broad"),
         assigns="bending mode of water",
         note="Adsorbed or interlayer. Present in almost every inorganic "
              "powder spectrum, and the reason a broad band near 3400 cannot "
              "be assigned to a hydroxyl group without this one being "
              "considered.",
         confounders=["amide carbonyl, which is stronger and sharper",
                      "alkene C=C"],
         source="N"),
]


# ------------------------------------------------------------- artefacts
# Not chemistry. These come from the atmosphere, the mulling agent or the
# disc, and students assign them to the sample constantly.

# Nujol is deliberately absent from this list. Its bands at 2920, 2850,
# 1460 and 1375 are an alkane's bands, so no rule can separate a mulled
# sample from a hydrocarbon one, and flagging it marks every hydrocarbon
# as contaminated. It is named as a confounder on those bands instead,
# which is as far as the evidence goes.
ARTEFACTS = [
    dict(id="CO2_ATM", low=2330, high=2370, shape="sharp", shape_required=True,
         never_strong=True,
         assigns="atmospheric carbon dioxide",
         note="A doubled sharp band near 2349 from an imperfectly purged "
              "instrument or a background taken at a different time. It is "
              "almost never part of the sample.",
         confounders=["carbon dioxide held by a porous or basic sample, "
                      "near 2340",
                      "a phosphine P-H or borane B-H stretch, 2280 to 2440"],
         source="S"),

    # One sharp band up here is an ordinary O-H: a hindered phenol at 3640,
    # brucite at 3698, kaolinite with four between 3620 and 3695. Accusing
    # those of contamination is worse than missing real vapour. Vapour is
    # many lines, and its lines run on past 3760, where no hydroxyl absorbs.
    # That a mere three lines are enough is a judgement.
    dict(id="H2O_VAPOUR_HIGH", low=3560, high=3950, shape="sharp",
         shape_required=True, needs_lines=3, needs_above=3760,
         assigns="water vapour in the beam",
         note="Recognised by sharp closely spaced rotational lines rather "
              "than a smooth band. Retake the background rather than "
              "interpreting it.",
         confounders=["free O-H, which is a single smooth band"],
         source="S"),
]


# Each rule carries the family it belongs to. A sample is usually organic
# or inorganic, and once the combination rules have decided which, the
# candidates from the other family are worth less. Demoted, never removed:
# hybrids and functionalised materials are real.
for _r in ORGANIC:
    _r.setdefault("family", "organic")
for _r in INORGANIC:
    _r.setdefault("family", "inorganic")
for _r in ARTEFACTS:
    _r.setdefault("family", "artefact")

ALL_RULES = ORGANIC + INORGANIC + ARTEFACTS


# --------------------------------------------------- combination rules
# These are what make the program more than a lookup table. Each names the
# single-band rules that must have fired, and what their combination means.
#
# requires   each entry must be present with the shape and strength its own
#            rule expects. An entry in brackets is a choice: any one of them
#            will do, whatever its shape and strength.
# at_least   for some of those, a minimum height against the strongest band
# not_gas    the conclusion rests on an exact position, which the gas phase
#            shifts, so it is not drawn for a gas
# unless     evidence that speaks against the conclusion, if its band is at
#            least a tenth as high as the strongest
# outranks   other readings of the SAME bands, which this one replaces
#
# Order matters. A band claimed by one conclusion is not evidence for a later
# one that the first outranks, so the more specific come first.

_CARBON = ["CH_ALIPHATIC", "CO_KETONE", "CO_ESTER", "CO_ACID", "CO_ALDEHYDE"]

# Where the lines of water vapour lie besides the O-H stretch. When vapour is
# in the beam, a sharp band here is more likely one of its lines.
VAPOUR_BEND = (1300, 2000)

COMBINATIONS = [
    dict(id="CARBOXYLIC_ACID", implies="organic",
         requires=["CO_ACID", "OH_ACID"],
         concludes="carboxylic acid",
         because="A carbonyl near 1700 together with a very broad O-H "
                 "running from 2500 to 3300 is the signature of a "
                 "carboxylic acid; neither band alone would settle it.",
         outranks=["CO_KETONE", "CO_ALDEHYDE", "CO_ESTER_CONJ", "CO_AMIDE",
                   "OH_BONDED"]),

    dict(id="ALDEHYDE", implies="organic",
         requires=["CO_ALDEHYDE", "CH_ALDEHYDE"],
         concludes="aldehyde",
         because="A carbonyl with the weak C-H doublet near 2820 and 2720 "
                 "is an aldehyde. The doublet is weak but close to "
                 "diagnostic.",
         outranks=["CO_KETONE", "CO_ESTER", "CO_ESTER_CONJ", "CO_ACID",
                   "CO_AMIDE"]),

    dict(id="AMIDE", implies="organic",
         requires=["CO_AMIDE", "AMIDE_II",
                   ("NH_PRIMARY", "NH_SECONDARY", "OH_BONDED")],
         concludes="amide",
         because="The amide I band near 1650 with the amide II band near "
                 "1550 and an N-H stretch near 3300 is characteristic; an "
                 "alkene would give none of them.",
         outranks=["CC_ALKENE", "CO_KETONE", "NO2_ASYM"]),

    # Ketones have a band where esters have their C-O stretch. On measured
    # spectra it reached 0.46 of the carbonyl in butanone, against 0.58 and
    # more in the esters. The line at 0.5 rests on those few compounds only.
    # Acetone gas breaks it, at 0.74 with its carbonyl shifted up to 1739.
    dict(id="ESTER", implies="organic", not_gas=True,
         requires=["CO_ESTER", "CO_SINGLE"], at_least={"CO_SINGLE": 0.5},
         concludes="ester",
         because="A carbonyl near 1740 with a strong C-O stretch below "
                 "1300 is an ester.",
         outranks=["CO_KETONE", "CO_ALDEHYDE", "SO2_SYM"]),

    dict(id="NITRO", implies="organic",
         requires=["NO2_ASYM", "NO2_SYM"],
         concludes="nitro group",
         because="The asymmetric and symmetric pair near 1530 and 1350 "
                 "appear together or not at all.",
         outranks=["AMIDE_II", "CH3_BEND", "SO2_ASYM"]),

    dict(id="SULFONE", implies="organic",
         requires=["SO2_ASYM", "SO2_SYM"],
         concludes="sulfone or sulfonamide",
         because="The SO2 pair near 1340 and 1150.",
         outranks=["CO_SINGLE"]),

    # The two ring bands alone are not enough: a primary amine gives an N-H
    # bend at 1610 and a CH2 bend at 1465, a carboxylate 1570 and 1440.
    dict(id="AROMATIC", implies="organic",
         requires=["AROM_RING", "AROM_RING_2", ("CH_AROMATIC",)],
         concludes="aromatic ring",
         because="The ring stretching pair near 1600 and 1475, with a C-H "
                 "stretch above 3000.",
         outranks=["CC_ALKENE"]),

    dict(id="ALKYNE_TERMINAL", implies="organic",
         requires=["CH_ALKYNE", "CC_ALKYNE"],
         concludes="terminal alkyne",
         because="The sharp C-H near 3300 with the triple bond stretch "
                 "near 2120.",
         outranks=["NH_SECONDARY", "NH_PRIMARY"]),

    # Silica gel has a broad O-H and a strong band at 1100, so a C-H stretch
    # is needed as well. If the bend of water is there, water explains the
    # O-H and there is nothing left to say alcohol.
    dict(id="ALCOHOL", implies="organic",
         requires=["OH_BONDED", "CO_SINGLE", ("CH_ALIPHATIC", "CH_AROMATIC")],
         unless=["H2O_BEND"], unless_above=0.0,
         concludes="alcohol",
         because="A broad O-H with a C-O stretch and C-H. Without the C-O, "
                 "the broad band is as likely to be water.",
         outranks=[]),

    # Both added after measured spectra: brucite and portlandite are real
    # metal hydroxides and nothing was named for them, because the only
    # hydroxide conclusion required interlayer water, which an anhydrous
    # hydroxide does not have. Eight calcite spectra likewise went unnamed.
    dict(id="ANHYDROUS_HYDROXIDE", implies="inorganic",
         requires=["OH_STRUCTURAL", "M_O_LATTICE"],
         # Measured against 825 confirmed formulas: at a floor of 0.50
         # the hydroxyl had to dominate the spectrum, which held for
         # brucite and portlandite but threw out the many hydroxyl-
         # bearing silicates whose strongest band is Si-O. Precision did
         # not improve and the correct answers fell by a third, so the
         # floor stays where the evidence put it.
         at_least={"OH_STRUCTURAL": 0.25},
         shapes={"OH_STRUCTURAL": ("sharp", "medium")},
         unless=["H2O_BEND"], unless_above=0.0,
         concludes="anhydrous metal hydroxide, or an oxide carrying "
                   "surface hydroxyl",
         because="A hydroxyl stretch high in the spectrum with a "
                 "metal-oxygen lattice band and no water bending mode near "
                 "1630 describes a simple hydroxide such as brucite or "
                 "portlandite. Infrared cannot fully separate that from an "
                 "oxide whose surface has picked up moisture, so the "
                 "second reading stays open: tested against 825 confirmed "
                 "mineral formulas, the wrong answers were almost all bare "
                 "oxides with atmospheric water in the beam. Several "
                 "narrow bands scattered across 3400 to 3800, rather than "
                 "one, mean water vapour and not a hydroxide.",
         outranks=["OH_BONDED", "OH_FREE"]),

    dict(id="CARBONATE_MINERAL", implies="inorganic",
         requires=[("CARBONATE", "CARBONATE_SALT"),
                   "CARBONATE_OOP", "CARBONATE_IP"],
         at_least={"CARBONATE_OOP": 0.03, "CARBONATE_IP": 0.02,
                   "CARBONATE": 0.50, "CARBONATE_SALT": 0.50},
         unless=["SILICATE"], unless_above=0.80,
         concludes="carbonate mineral",
         because="The out-of-plane bend near 875 together with the "
                 "in-plane bend near 712 is the carbonate pattern, and "
                 "distinguishes a carbonate mineral from an organic "
                 "compound whose bands fall in the same places.",
         outranks=["AROM_OOP"]),

    dict(id="LAYERED_HYDROXIDE", implies="inorganic",
         requires=["OH_STRUCTURAL", "H2O_BEND", "M_O_LATTICE"],
         unless=_CARBON,
         concludes="metal hydroxide or layered double hydroxide, or a metal "
                   "oxide carrying adsorbed water",
         because="Hydroxyl, water and a metal-oxygen lattice band together "
                 "describe a hydroxide framework, but a plain oxide that has "
                 "stood in damp air gives the same three. Infrared alone "
                 "does not separate them; X-ray diffraction does.",
         outranks=["OH_BONDED"]),

    dict(id="LDH_CARBONATE", implies="inorganic",
         requires=["CARBONATE", "OH_STRUCTURAL", "M_O_LATTICE"],
         unless=_CARBON, refines="LAYERED_HYDROXIDE",
         concludes="layered hydroxide with interlayer carbonate",
         because="Carbonate in the interlayer of a hydroxide framework. "
                 "Common whether or not it was intended, since a synthesis "
                 "open to air takes up carbon dioxide.",
         outranks=["CH3_BEND"]),
]


# ---------------------------------------------------------- absences
# What a missing band rules out. Cheap to compute and surprisingly useful,
# but only when the band would have been seen had it been there.
#
# excludes   conclusions that contradict the statement
# weakest    how weak the band can be, against the strongest, in a compound
#            that does have the group. The statement is made only if the
#            measurement could have shown a band that weak. These four figures
#            are estimates from typical spectra, not tabulated values.
# overlook   features fainter than this do not count as the band being there.
#            A carbonyl is among the strongest bands of any compound that has
#            one; a nitrile can be barely visible, so there nothing is
#            overlooked.

ABSENCES = [
    dict(low=1630, high=1870, weakest=0.25, overlook=0.02,
         excludes=["CARBOXYLIC_ACID", "ALDEHYDE", "AMIDE", "ESTER"],
         means="No carbonyl. Rules out ketone, aldehyde, ester, amide, "
               "carboxylic acid and anhydride."),
    dict(low=3100, high=3700, weakest=0.10, overlook=0.005,
         excludes=["AMIDE", "ALCOHOL", "ALKYNE_TERMINAL", "LAYERED_HYDROXIDE",
                   "LDH_CARBONATE"],
         means="No O-H or N-H stretching. Rules out alcohol, phenol, and any "
               "amine or amide with hydrogen on the nitrogen, and indicates "
               "a dry sample. Tertiary amines and amides have no such band "
               "and are not ruled out."),
    dict(low=2100, high=2300, weakest=0.05, overlook=0.0,
         excludes=["ALKYNE_TERMINAL"],
         means="No nitrile or alkyne band. A symmetrical alkyne has none to "
               "show, so that one is not ruled out."),
    dict(low=2690, high=3100, weakest=0.05, overlook=0.0,
         excludes=["CARBOXYLIC_ACID", "ALDEHYDE", "AROMATIC", "ALCOHOL"],
         means="No C-H stretching. For an organic sample that is unusual "
               "enough to be worth checking the measurement; for an "
               "inorganic one it is expected."),
]
