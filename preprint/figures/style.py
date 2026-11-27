"""Shared Nature journal styling and matte semantic palette for TMEM168 preprint figures.

Pure white backgrounds, crisp black typography (Arial), zero gray callout boxes,
and restrained color encoding used exclusively for data semantics.
Compatible with Fignimble CLI.
"""
from pathlib import Path
from fignimble import Labels, Style

FIG_DIR = Path(__file__).resolve().parent
PREPRINT_DIR = FIG_DIR.parent
REPO_DIR = PREPRINT_DIR.parent
DATA_DIR = REPO_DIR / "data"
RES_DIR = DATA_DIR
DARK_DIR = DATA_DIR / "structures"
FIG_DATA = DATA_DIR

PAL = {
    "tm12": "#4A6FA5",         # Matte slate blue: 12-TM bundle (1-415)
    "tm12_lt": "#DCE6F2",
    "clancd": "#22859A",       # Matte petrol teal: Cytosolic Clan CD pseudoprotease & C-clasp
    "clancd_lt": "#D7EFF4",
    "fam174a": "#4E8A6E",      # Matte sage green: FAM174A TM subunit
    "fam174a_lt": "#D9ECE3",
    "brugada": "#C85A3F",      # Matte terracotta: Brugada R539 linchpin & prioritized VUSs
    "brugada_lt": "#F6DFD9",
    "patch1": "#C9933B",       # Matte ochre: Patch 1 C2 homodimer interface (G464-S470 + K480)
    "patch1_lt": "#F7EBD5",
    "triad": "#8E4B78",        # Matte dusty plum: Intramembrane polar triad & reference Clan CD folds
    "triad_lt": "#EFE2EB",
    "ctrl": "#7E848C",         # Matte warm gray: Controls, paralogs, low-conservation baseline
    "ctrl_lt": "#EAECEF",
    "mem": "#F3F4F6",          # Ultra-subtle bilayer band
    "ink": "#111111",          # Primary black ink
    "muted": "#5C6168",        # Secondary gray text
    "grid": "#E5E7EB",         # Subtle axis hairline grid
}

STYLE = Style.journal(
    "nature",
    font="Arial",
    size=7.0,
    linewidth=0.65,
    labels=Labels.journal("nature"),
    palette=[
        PAL["clancd"],
        PAL["tm12"],
        PAL["fam174a"],
        PAL["brugada"],
        PAL["patch1"],
        PAL["triad"],
        PAL["ctrl"],
    ],
    despine=True,
    rc={
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    },
)
