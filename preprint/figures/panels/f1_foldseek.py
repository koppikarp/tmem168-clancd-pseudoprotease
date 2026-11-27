"""Figure 1, Panel a: Foldseek structural homology of TMEM168 (430-635) across Clan CD families vs 12-TM domain."""
import numpy as np
from style import PAL


def draw(fig):
    ax = fig.add_subplot(111)

    hits = [
        ("Paracaspase (Q9GPM2)", 1.000, "1.5e-4", PAL["clancd"]),
        ("PIGK GPI-T (Q92643)", 0.995, "1.5e-3", PAL["clancd"]),
        ("Caspase-8 (Q29IM7)", 0.993, "3.6e-3", PAL["clancd"]),
        ("Legumain (4AWB)", 0.984, "1.5e-2", PAL["clancd"]),
        ("Raptor pseudoprotease (6U62)", 0.984, "8.9e-3", PAL["triad"]),
        ("GPI-T + proULBP2 (8IMY)", 0.961, "6.5e-3", PAL["clancd"]),
        ("Butelase-1 (6DHI)", 0.941, "2.5e-2", PAL["clancd"]),
        ("TMEM168 12-TM (best non-self)", 0.382, "2.1", PAL["ctrl"]),
    ]

    y = np.arange(len(hits))[::-1]
    ax.axvline(0.50, ls=":", lw=0.7, color=PAL["muted"], zorder=0)

    for yi, (lbl, prob, ev, col) in zip(y, hits):
        ax.barh(yi, prob, height=0.62, color=col, alpha=0.88, zorder=2)
        ax.text(prob + 0.025, yi, f"{prob:.3f} (E={ev})", va="center", ha="left",
                fontsize=5.4, color=PAL["ink"] if prob >= 0.5 else PAL["muted"],
                fontweight="bold" if prob >= 0.98 else "normal")

    ax.set_yticks(y)
    ax.set_yticklabels([h[0] for h in hits], fontsize=5.8)
    ax.set_xlim(0, 1.44)
    ax.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Foldseek structural match probability", fontsize=6.2)
    ax.set_title("Foldseek 3D homology (10–19% seq. id.)", fontsize=6.6, fontweight="bold", pad=4)
