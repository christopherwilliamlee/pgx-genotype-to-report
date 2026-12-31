"""Names used in the GeT-RM consensus table and the current names, gene by gene.

The table keeps the names each study published (2010 to 2024). data/cpic.json was exported on
2026-10-24. A consensus *1 also only means "none of the variants that study tested".
"""

# NAT2 moved to PharmVar on 2024-03-11 and the table still uses the legacy names.
# Sources: PharmVar GeneFocus NAT2, Table 1, doi:10.1002/cpt.70168; PharmVar Gene Info NAT2 v1.3.
# X14672.1, the legacy *4, stopped being the reference: it is still named *4, and *1 is legacy *12A.
NAT2 = {
    **dict.fromkeys(["*12A", "*12B", "*12C", "*12I"], "*1"),
    **dict.fromkeys(["*11A", "*13A", "*20"], "*4"),
    **dict.fromkeys(["*5B", "*5C", "*5F"], "*5"),
    **dict.fromkeys(["*6A", "*6B"], "*6"),
    **dict.fromkeys(["*7A", "*7B"], "*7"),
    **dict.fromkeys(["*14A", "*14B"], "*14"),
    **dict.fromkeys(["*14E", "*14G", "*14I"], "*46"),
    **dict.fromkeys(["*5A", "*5D"], "*16"),
    "*5E": "*30", "*6C": "*34", "*7C": "*40", "*14D": "*15",
    "*12E": "*41", "*12F": "*42", "*12G": "*43",
    # The table gives no suballele letter. These two are the only transferred meanings used
    "*12": "*1", "*13": "*4",
}
# A legacy name without a letter also covered suballeles that now have other numbers. A call of one
# of these against a consensus of the base name is not counted as agreement; the report says that
# the consensus cannot tell them apart.
NAT2_ALSO = {
    "*5": ("*16", "*30"),
    "*6": ("*34",),
    "*7": ("*40",),
    "*12": ("*41", "*42", "*43"),
    "*14": ("*15", "*46"),
}

# Source: PharmVar GeneFocus SLCO1B1, Table 1 and text, doi:10.1002/cpt.2705
SLCO1B1 = {
    "*1A": "*1", "*1a": "*1", "*1B": "*37", "*1b": "*37", "*1C": "*38",
    "*17": "*15", "*18": "*14", "*21": "*20", "*22": "*19", "*35": "*20",
}

LEGACY = {
    "NAT2": NAT2,
    "SLCO1B1": SLCO1B1,
    # *38 lacks c.991A>G, which older assays did not test; both are normal function
    # (doi:10.1002/cpt.1973 for the names, PMID 35134542 for the assays)
    "CYP2C19": {"*38": "*1"},
    # Deduced from the definitions in PharmCAT 3.4.0 and cpic.json, not read in a publication:
    # *3 accepts the insertion that used to distinguish *2
    "NUDT15": {"*2": "*3"},
    # CPIC has no *60. *80 is a marker linked to *28 and *37 that the GeT-RM assays did not report
    "UGT1A1": {"*60": "*1", "*80": "*1", "*80+*28": "*28", "*80+*37": "*37"},
}

# Do the consensus and cpic.json name alleles as of the same time? (False = no, with the reason)
SAME_ERA = {
    "CYP2B6": (True, "no rename found; only the names were compared, not the history of each definition"),
    "CYP2C19": (False, "*38 split from *1"),
    "CYP2C9": (True, "no rename found; only the names were compared"),
    "CYP3A5": (True, "no rename found; only the names were compared"),
    "CYP4F2": (False, "PharmVar defined *4 to *17 in 2024, doi:10.1002/cpt.3405; *4 is *2 and *3 together"),
    "DPYD": (False, "the table uses star names, CPIC uses c. names"),
    "NAT2": (False, "moved to PharmVar in March 2024"),
    "NUDT15": (False, "*2 is no longer defined apart from *3"),
    "SLCO1B1": (False, "PharmVar renamed and merged alleles, doi:10.1002/cpt.2705"),
    "TPMT": (True, "no rename found; only the names were compared"),
    "UGT1A1": (False, "the table reports *60, CPIC reports *80 and has no *60 or *7"),
    "VKORC1": (False, "the table gives c.-1639 bases, CPIC names the rs9923231 allele"),
}
