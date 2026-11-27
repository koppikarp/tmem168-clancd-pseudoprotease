"""Figure 2, Panel c: Minimal topology diagram contrasting UniProt annotation vs revised 12-TM N_in-C_in model."""
from matplotlib.patches import FancyBboxPatch, Rectangle
from style import PAL


def _draw_bilayer(ax, y0, h, x0=0.04, x1=0.96):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, h, facecolor=PAL["mem"], edgecolor="none", zorder=0))
    ax.plot([x0, x1], [y0, y0], color=PAL["muted"], lw=0.6, ls="--", zorder=1)
    ax.plot([x0, x1], [y0 + h, y0 + h], color=PAL["muted"], lw=0.6, ls="--", zorder=1)


def draw(fig):
    ax = fig.add_subplot(111)

    # TOP ROW: Legacy UniProt annotation (11-TM, inverted)
    y_top = 0.63
    h_mem = 0.16
    _draw_bilayer(ax, y_top, h_mem)
    ax.text(0.04, 0.93, "UniProt (11-TM, ECO:0000255)", fontsize=5.6, fontweight="bold", color=PAL["muted"], ha="left")
    ax.text(0.37, y_top + h_mem + 0.035, "Lumen (predicted)", fontsize=5.1, color=PAL["muted"], ha="center")
    ax.text(0.95, y_top - 0.068, "Cytosol (predicted)", fontsize=5.1, color=PAL["muted"], ha="right")

    xs_old = [0.08, 0.132, 0.184, 0.325, 0.377, 0.429, 0.481, 0.533, 0.585, 0.637]
    for x in xs_old:
        ax.add_patch(FancyBboxPatch((x, y_top - 0.012), 0.030, h_mem + 0.024,
                                    boxstyle="round,pad=0.004,rounding_size=0.009",
                                    facecolor=PAL["ctrl_lt"], edgecolor=PAL["ctrl"], lw=0.7, zorder=3))
    ax.plot([0.215, 0.325], [y_top - 0.028, y_top - 0.028], color=PAL["ctrl"], lw=0.8, ls=":")
    ax.text(0.270, y_top - 0.070, "62-aa loop", fontsize=5.0, color=PAL["muted"], ha="center")
    # Unannotated block + erroneous TM11
    ax.add_patch(FancyBboxPatch((0.685, y_top + h_mem + 0.025), 0.135, 0.088,
                                boxstyle="round,pad=0.006,rounding_size=0.018",
                                facecolor="white", edgecolor=PAL["ctrl"], lw=0.7, ls="--", zorder=3))
    ax.text(0.752, y_top + h_mem + 0.069, "unannot.", fontsize=5.0, color=PAL["muted"], ha="center", va="center")
    ax.add_patch(FancyBboxPatch((0.845, y_top - 0.012), 0.032, h_mem + 0.024,
                                boxstyle="round,pad=0.004,rounding_size=0.009",
                                facecolor=PAL["patch1_lt"], edgecolor=PAL["patch1"], lw=0.8, ls="--", zorder=3))
    ax.text(0.861, y_top + h_mem * 0.5, "11", fontsize=5.0, color=PAL["patch1"], ha="center", va="center", fontweight="bold")
    ax.text(0.905, y_top - 0.015, "C", fontsize=5.3, color=PAL["muted"], fontweight="bold")

    # BOTTOM ROW: Revised 12-TM N_in-C_in architecture
    y_bot = 0.15
    _draw_bilayer(ax, y_bot, h_mem)
    ax.text(0.04, 0.48, "Revised 12-TM (N_in–C_in)", fontsize=5.6, fontweight="bold", color=PAL["ink"], ha="left")
    ax.text(0.38, y_bot + h_mem + 0.045, "Cytosol / nucleoplasm", fontsize=5.1, color=PAL["ink"], ha="center", fontweight="bold")
    ax.text(0.95, y_bot - 0.075, "ER / Golgi lumen", fontsize=5.1, color=PAL["muted"], ha="right")

    xs_new = [0.08, 0.128, 0.176, 0.224, 0.272, 0.320, 0.368, 0.416, 0.464, 0.512, 0.560, 0.608]
    for idx, x in enumerate(xs_new, 1):
        is_new = idx in (4, 5)
        fc = PAL["tm12"] if is_new else PAL["tm12_lt"]
        ax.add_patch(FancyBboxPatch((x, y_bot - 0.012), 0.028, h_mem + 0.024,
                                    boxstyle="round,pad=0.004,rounding_size=0.008",
                                    facecolor=fc, edgecolor=PAL["tm12"], lw=0.75, zorder=3))
        if idx in (1, 4, 5, 12):
            ax.text(x + 0.014, y_bot + h_mem * 0.5, str(idx), ha="center", va="center",
                    fontsize=5.0, color="white" if is_new else PAL["tm12"], fontweight="bold", zorder=4)

    # N-tail (+5) in cytosol
    ax.plot([0.052, 0.084], [y_bot + h_mem + 0.045, y_bot + h_mem + 0.014], color=PAL["tm12"], lw=1.2)
    ax.text(0.048, y_bot + h_mem + 0.06, "N (+5)", fontsize=5.0, color=PAL["tm12"], fontweight="bold", ha="center")

    # FAM174A Type-I subunit docked at TM3/TM5
    ax.add_patch(FancyBboxPatch((0.200, y_bot - 0.030), 0.018, h_mem + 0.065,
                                boxstyle="round,pad=0.003,rounding_size=0.007",
                                facecolor=PAL["fam174a"], edgecolor="white", lw=0.6, alpha=0.95, zorder=5))
    ax.text(0.209, y_bot - 0.105, "FAM174A\n(Type I)", fontsize=5.0, color=PAL["fam174a"], ha="center", fontweight="bold")

    # Intramembrane polar triad marker (TM10-12)
    ax.scatter([0.526, 0.574, 0.622], [y_bot + 0.105, y_bot + 0.075, y_bot + 0.115],
               s=11, color=PAL["triad"], zorder=6)
    ax.text(0.574, y_bot - 0.075, "H309–T367–E393", fontsize=5.0, color=PAL["triad"], ha="center", fontweight="bold")

    # Cytosolic Clan CD pseudoprotease domain
    ax.add_patch(FancyBboxPatch((0.675, y_bot + h_mem + 0.045), 0.175, 0.13,
                                boxstyle="round,pad=0.008,rounding_size=0.025",
                                facecolor=PAL["clancd_lt"], edgecolor=PAL["clancd"], lw=1.0, zorder=3))
    ax.text(0.762, y_bot + h_mem + 0.11, "Clan CD\n(430–635)", fontsize=5.2, color=PAL["clancd"],
            ha="center", va="center", fontweight="bold")

    # Re-entrant cytosolic anchor (646-666, +7) & C-clasp returning
    ax.add_patch(FancyBboxPatch((0.885, y_bot + h_mem - 0.022), 0.052, 0.055,
                                boxstyle="round,pad=0.004,rounding_size=0.018",
                                facecolor=PAL["patch1_lt"], edgecolor=PAL["patch1"], lw=0.85, zorder=4))
    ax.text(0.911, y_bot + h_mem + 0.006, "+7", fontsize=5.0, color=PAL["patch1"], ha="center", va="center", fontweight="bold")
    ax.annotate("", xy=(0.855, y_bot + h_mem + 0.095), xytext=(0.911, y_bot + h_mem + 0.042),
                arrowprops=dict(arrowstyle="->", lw=1.1, color=PAL["brugada"], connectionstyle="arc3,rad=0.25"))
    ax.text(0.918, y_bot + h_mem + 0.125, "C-clasp\n→ R539", fontsize=5.0, color=PAL["brugada"], ha="center", fontweight="bold")

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Legacy vs. revised 12-TM topology", fontsize=6.5, fontweight="bold", pad=4)
