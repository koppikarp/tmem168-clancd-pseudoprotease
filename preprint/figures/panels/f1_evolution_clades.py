"""Figure 1, Panel c: 650-Myr clade-by-site residue audit across 732 full-length metazoan orthologs."""
import json
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    clades = d["clade_order"]
    ccounts = d["clade_counts"]
    mat_rows = d["clade_matrix"]

    clade_labels = [
        f"Non-Bilateria\n(n={ccounts['NonBilateria']})",
        f"Protostomia\n(n={ccounts['Protostomia']})",
        f"Invert. Deut.\n(n={ccounts['InvertDeut']})",
        f"Basal Vert.\n(n={ccounts['BasalVert']})",
        f"Fish\n(n={ccounts['Fish']})",
        f"Amphibia\n(n={ccounts['Amphibia']})",
        f"Sauropsida\n(n={ccounts['Sauropsida']})",
        f"Mammalia\n(n={ccounts['Mammalia']})",
    ]
    row_labels = [
        "H505 (β3 His)",
        "D545 (β4 Asp)",
        "S546 (−1 {C/S/T})",
        "E547 (Cys slot)",
        "R539 (Brugada)",
        "T688 (C-clasp)",
        "D466 (Patch 1)",
        "W98 (TM3 FAM174A)",
        "E393 (TM12 triad)",
    ]

    cmap_teal = LinearSegmentedColormap.from_list("teal", ["#F5F7F9", "#A8D5DF", "#22859A"])
    cmap_cys = LinearSegmentedColormap.from_list("cys", ["#F6DFD9", "#C85A3F"])

    nrows, ncols = len(mat_rows), len(clades)
    for i, row in enumerate(mat_rows):
        mode = row["mode"]
        for j, cl in enumerate(clades):
            cell = row["clades"][cl]
            frac = cell["frac"]
            top = cell["top"]
            if mode == "NO_CYS":
                # Highlight 0% Cys across all 732 full-length metazoans!
                bg = "#F6DFD9" if frac == 0 else PAL["brugada"]
                txt = f"0% C ({top})"
                tcol = PAL["brugada"]
            else:
                bg = cmap_teal(frac)
                pct = int(round(100 * frac))
                if mode == "CST":
                    txt = f"{pct}% ({top})"
                else:
                    txt = f"{pct}%" if pct >= 50 else f"{pct}% ({top})"
                tcol = "white" if frac >= 0.72 else PAL["ink"]
            ax.add_patch(
                __import__("matplotlib.patches").patches.Rectangle(
                    (j, nrows - 1 - i), 1.0, 1.0, facecolor=bg, edgecolor="white", linewidth=1.0
                )
            )
            ax.text(j + 0.5, nrows - 1 - i + 0.5, txt, ha="center", va="center",
                    fontsize=5.2, fontweight="bold" if (mode == "NO_CYS" or frac >= 0.95) else "normal",
                    color=tcol)

    # Subtle separator lines between functional groups (pseudo-active 0-3, R539+clasp 4-5, interfaces/TM 6-8)
    for y_sep in [nrows - 4, nrows - 6]:
        ax.axhline(y_sep, color=PAL["ink"], lw=0.85, zorder=5)

    ax.set_xlim(0, ncols)
    ax.set_ylim(0, nrows)
    ax.set_xticks(np.arange(ncols) + 0.5)
    ax.set_xticklabels(clade_labels, fontsize=5.6)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(nrows) + 0.5)
    ax.set_yticklabels(row_labels[::-1], fontsize=5.7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Residue conservation across 732 full-length metazoan TMEM168 orthologs (~650 Myr)",
                 fontsize=6.5, fontweight="bold", pad=22)
