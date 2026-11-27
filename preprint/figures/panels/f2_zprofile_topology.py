"""Figure 2, Panel a: Membrane-normal Z-coordinate profile resolving 12 TM helices and cytosolic re-entrant anchor."""
import json
import numpy as np
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    prof = d["profile_697"]
    rs = np.array([p["r"] for p in prof])
    zs = np.array([p["z"] for p in prof])

    # Lipid bilayer band (-12 to +12 A)
    ax.axhspan(-12, 12, color=PAL["mem"], zorder=0)
    ax.axhline(12, color=PAL["muted"], lw=0.55, ls="--", zorder=1)
    ax.axhline(-12, color=PAL["muted"], lw=0.55, ls="--", zorder=1)
    ax.axhline(0, color=PAL["grid"], lw=0.5, ls=":", zorder=1)

    # Highlight the two missed TM helices (TM4: 118-141, TM5: 153-172) and misassigned anchor (646-666)
    ax.axvspan(118, 141, color=PAL["tm12_lt"], alpha=0.85, zorder=1)
    ax.axvspan(153, 172, color=PAL["tm12_lt"], alpha=0.85, zorder=1)
    ax.axvspan(646, 666, color=PAL["patch1_lt"], alpha=0.85, zorder=1)
    ax.axvspan(680, 697, color=PAL["brugada_lt"], alpha=0.75, zorder=1)

    # Plot Z-trace colored by domain
    m_tm = rs <= 415
    m_gate = (rs >= 415) & (rs <= 430)
    m_cd = (rs >= 430) & (rs <= 636)
    m_anc = (rs >= 636) & (rs <= 680)
    m_clasp = rs >= 680

    ax.plot(rs[m_tm], zs[m_tm], color=PAL["tm12"], lw=1.25, zorder=3)
    ax.plot(rs[m_gate], zs[m_gate], color=PAL["ctrl"], lw=1.25, zorder=3)
    ax.plot(rs[m_cd], zs[m_cd], color=PAL["clancd"], lw=1.35, zorder=3)
    ax.plot(rs[m_anc], zs[m_anc], color=PAL["patch1"], lw=1.35, zorder=3)
    ax.plot(rs[m_clasp], zs[m_clasp], color=PAL["brugada"], lw=1.55, zorder=4)

    # Compartment labels on right
    ax.text(704, 38, "Cytosol /\nnucleoplasm", fontsize=5.4, color=PAL["ink"], va="center", ha="left")
    ax.text(704, 0, "Lipid\nbilayer", fontsize=5.2, color=PAL["muted"], va="center", ha="left")
    ax.text(704, -20, "ER / Golgi\nlumen", fontsize=5.4, color=PAL["ink"], va="center", ha="left")

    # Minimal clean domain callouts
    ax.annotate("Missed TM4 & TM5\n(118–141, 153–172)", xy=(147, 16), xytext=(147, 45),
                ha="center", va="bottom", fontsize=5.3, fontweight="bold", color=PAL["tm12"],
                arrowprops=dict(arrowstyle="->", lw=0.6, color=PAL["tm12"], shrinkB=2))
    ax.text(532, 62, "Clan CD pseudoprotease (430–635)", ha="center", va="bottom",
            fontsize=5.5, fontweight="bold", color=PAL["clancd"])
    ax.annotate("Anchor 646–666\n(re-entrant, not TM11)", xy=(656, 13.5), xytext=(598, -19),
                ha="center", va="top", fontsize=5.2, color=PAL["patch1"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", lw=0.6, color=PAL["patch1"], shrinkB=2))
    ax.annotate("C-clasp\n680–697", xy=(688, 32), xytext=(688, 52),
                ha="center", va="bottom", fontsize=5.2, color=PAL["brugada"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", lw=0.6, color=PAL["brugada"], shrinkB=2))

    # Mark key sites
    ax.scatter([111], [zs[110]], s=18, color=PAL["ctrl"], marker="x", zorder=6)
    ax.text(111, -27.5, "N111", ha="center", va="top", fontsize=5.0, color=PAL["muted"])
    ax.scatter([539], [zs[538]], s=18, color=PAL["brugada"], zorder=6)
    ax.text(539, 25, "R539", ha="center", va="top", fontsize=5.1, color=PAL["brugada"], fontweight="bold")
    ax.scatter([393], [zs[392]], s=18, color=PAL["triad"], zorder=6)
    ax.text(393, -24, "E393", ha="center", va="top", fontsize=5.0, color=PAL["triad"])

    ax.set_xlim(1, 700)
    ax.set_ylim(-33, 72)
    ax.set_xticks([1, 100, 200, 300, 400, 500, 600, 697])
    ax.set_xlabel("TMEM168 residue position (aa)", fontsize=6.2)
    ax.set_ylabel("Membrane-normal Z (Å)", fontsize=6.2)
    ax.set_title("3D membrane-normal Z-profile across human TMEM168 (1–697)", fontsize=6.6, fontweight="bold", pad=4)
