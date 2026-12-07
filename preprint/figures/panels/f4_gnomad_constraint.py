"""Figure 4, Panel c: gnomAD v4 Mis/Syn purifying selection across conservation strata and domains."""
import json
import numpy as np
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    cs = d["gnomad_summary"]["cons_strata"]
    ds = d["gnomad_summary"]["domain_strata"]

    # Plot 4 conservation strata (left) + 2 key structural highlights (R539 linchpin & C-clasp) on right
    items = [
        ("Invariant\n(≥95%)", cs[0]["ratio"], f"{cs[0]['n_mis']}/{cs[0]['n_syn']}", PAL["clancd"], "white"),
        ("High\n(80–95%)", cs[1]["ratio"], f"{cs[1]['n_mis']}/{cs[1]['n_syn']}", "#4A98C6", "white"),
        ("Moderate\n(60–80%)", cs[2]["ratio"], f"{cs[2]['n_mis']}/{cs[2]['n_syn']}", "#8DBFD9", PAL["ink"]),
        ("Low\n(<60%)", cs[3]["ratio"], f"{cs[3]['n_mis']}/{cs[3]['n_syn']}", PAL["ctrl"], PAL["ink"]),
        ("R539\nlinchpin", ds[0]["ratio"], f"{ds[0]['n_mis']}/{ds[0]['n_syn']}", PAL["brugada"], "white"),
        ("C-clasp\n680–697", ds[1]["ratio"], f"{ds[1]['n_mis']}/{ds[1]['n_syn']}", PAL["patch1"], PAL["ink"]),
    ]

    xs = np.array([0.0, 1.0, 2.0, 3.0, 4.35, 5.35])
    ax.axvline(3.68, color=PAL["grid"], lw=0.8, ls="--", zorder=0)

    for x, (lbl, rat, cnt, col, in_col) in zip(xs, items):
        ax.bar(x, rat, width=0.66, color=col, alpha=0.88, zorder=2)
        ax.text(x, rat + 0.08, f"{rat:.2f}", ha="center", va="bottom",
                fontsize=5.4, fontweight="bold", color=PAL["ink"])
        ax.text(x, 0.14, cnt, ha="center", va="bottom", fontsize=5.0, color=in_col, fontweight="bold")

    # Significance bracket between Invariant (>=95%) and Low (<60%) with clear breathing room above 3.36
    y_br = 3.96
    ax.plot([0.0, 0.0, 3.0, 3.0], [y_br - 0.14, y_br, y_br, y_br - 0.14], color=PAL["ink"], lw=0.65)
    ax.text(1.5, y_br + 0.08, "Fisher P = 0.011", ha="center", va="bottom",
            fontsize=5.3, fontweight="bold", color=PAL["ink"])

    ax.set_xticks(xs)
    ax.set_xticklabels([it[0] for it in items], fontsize=5.3)
    ax.set_xlim(-0.55, 5.95)
    ax.set_ylim(0, 4.65)
    ax.set_ylabel("gnomAD v4 Mis / Syn ratio", fontsize=6.1)
    ax.set_title("Human missense constraint (gnomAD v4)", fontsize=6.5, fontweight="bold", pad=4)
