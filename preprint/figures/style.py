"""Shared Nature journal styling and Okabe-Ito + Deep Red palette for TMEM168 figures.

Pure white backgrounds, crisp black typography (Helvetica + Menlo + Computer Modern math),
zero gray text, and Okabe-Ito base colors with Deep Red (#A50F15) primary accent.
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

# Okabe-Ito base palette + Deep Red (#A50F15) primary accent
PAL = {
    "clancd": "#0072B2",       # Okabe-Ito Blue: Cytosolic Clan CD pseudoprotease
    "clancd_dk": "#004C78",    # Dark Blue accent
    "clancd_lt": "#EDF5FA",    # Light Blue tint
    "tm12": "#338EC1",         # Okabe-Ito Blue-derived mid-tone: 12-TM bundle (1-415)
    "tm12_lt": "#E6F1F8",      # Light Blue tint
    "fam174a": "#009E73",      # Okabe-Ito Bluish Green: FAM174A TM subunit
    "fam174a_lt": "#E7F6F2",   # Light Bluish Green tint
    "brugada": "#A50F15",      # Deep Red primary accent: Brugada R539 linchpin, C-clasp & prioritized VUSs
    "brugada_lt": "#F8ECEC",   # Light Deep Red tint
    "patch1": "#E69F00",       # Okabe-Ito Orange: Patch 1 C2 homodimer, re-entrant anchor, Xenopus
    "patch1_lt": "#FDF6E8",    # Light Orange tint
    "triad": "#CC79A7",        # Okabe-Ito Reddish Purple: Intramembrane triad, Raptor & Thr497Met
    "triad_lt": "#FBF5F8",     # Light Reddish Purple tint
    "ctrl": "#AEB8C0",         # Neutral gray (non-text structural elements / background controls ONLY)
    "ctrl_lt": "#EDF0F3",      # Subtle neutral tint
    "mem": "#F2F4F6",          # Subtle lipid bilayer band
    "ink": "#000000",          # Pure black ink for all text and borders
    "muted": "#000000",        # Failsafe: never emit gray text
    "rule": "#AEB8C0",         # Structural dashed/dotted reference lines and leader hairlines
    "grid": "#D6DDE3",         # Subtle axis gridline
}

STYLE = Style.journal(
    "nature",
    font="Helvetica",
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
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial"],
        "font.monospace": ["Menlo", "DejaVu Sans Mono"],
        "mathtext.fontset": "cm",
        "text.hinting": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "axes.edgecolor": "#000000",
    },
)
