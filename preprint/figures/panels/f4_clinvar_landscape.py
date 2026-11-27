"""Figure 4, Panel d: Domain-mapped 650-Myr conservation vs gnomAD v4 AC for all ClinVar missense variants."""
import json
import numpy as np
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    cv = d["clinvar_mapped"]  # [pos, uid, mut, clnsig, rev, traits, gn_ac, cons, z]

    # Shade high-conservation zero/ultra-rare prioritization zone
    ax.axhspan(0.84, 1.03, xmin=0.0, xmax=0.12, color=PAL["brugada_lt"], alpha=0.55, zorder=0)
    ax.axhline(0.84, color=PAL["grid"], lw=0.6, ls=":", zorder=0)

    def dom_col(pos):
        if pos <= 415: return PAL["tm12"]
        if pos <= 635: return PAL["clancd"]
        return PAL["patch1"]

    # Plot all ClinVar missense variants
    for row in cv:
        pos, uid, mut, clnsig, rev, traits, ac, cons, z = row
        x = np.log10(ac + 1.0)
        is_brs = (pos == 539 and "Arg539Gln" in mut)
        is_prio = (ac == 0 and cons >= 0.82 and pos in {393, 503, 504, 505, 576, 628})
        if is_brs:
            ax.scatter(x, cons, s=42, color=PAL["brugada"], edgecolor=PAL["ink"], lw=0.75, marker="D", zorder=8)
        elif is_prio:
            ax.scatter(x, cons, s=30, color=PAL["brugada"], edgecolor="white", lw=0.6, zorder=7)
        else:
            ax.scatter(x, cons, s=14, color=dom_col(pos), alpha=0.62, edgecolor="none", zorder=3)

    # Clean non-overlapping callouts for Brugada R539Q + the 6 zero-gnomAD structural VUSs
    labels = [
        (539, 20, 1.00, "p.R539Q (BrS)", (0.35, -0.04), "left", PAL["brugada"]),
        (504, 0, 1.00, "p.G504R / p.E393K", (0.28, -0.01), "left", PAL["ink"]),
        (503, 0, 0.94, "p.S503G", (0.28, -0.02), "left", PAL["ink"]),
        (576, 0, 0.92, "p.D576V", (0.76, -0.06), "left", PAL["ink"]),
        (628, 0, 0.84, "p.H628Y", (0.28, -0.03), "left", PAL["ink"]),
        (505, 0, 0.82, "p.H505N", (0.28, -0.09), "left", PAL["brugada"]),
    ]
    for pos, ac, cons, txt, (dx, dy), ha, col in labels:
        x0 = np.log10(ac + 1.0)
        ax.annotate(txt, xy=(x0, cons), xytext=(x0 + dx, cons + dy),
                    fontsize=5.0, fontweight="bold" if col == PAL["brugada"] else "normal",
                    color=col, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.45, color=PAL["muted"], shrinkB=2), zorder=10)

    # Minimal legend
    ax.scatter([], [], s=14, color=PAL["tm12"], label="12-TM")
    ax.scatter([], [], s=14, color=PAL["clancd"], label="Clan CD")
    ax.scatter([], [], s=14, color=PAL["patch1"], label="Anchor / clasp")
    ax.scatter([], [], s=26, color=PAL["brugada"], marker="D", edgecolor=PAL["ink"], lw=0.5, label="BrS R539Q")
    ax.legend(loc="lower right", frameon=False, fontsize=5.0, handletextpad=0.3, borderpad=0.1, labelspacing=0.2)

    ax.set_xlim(-0.18, 3.95)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["0", "9", "99", "999"])
    ax.set_ylim(0.18, 1.06)
    ax.set_xlabel("gnomAD v4 allele count (AC)", fontsize=6.1)
    ax.set_ylabel("650-Myr clade conservation", fontsize=6.1)
    ax.set_title(f"ClinVar missense variants (n = {len(cv)})", fontsize=6.5, fontweight="bold", pad=4)
