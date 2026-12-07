"""Figure 3, Panel b: py2Dmol-style flat-shaded cartoon of Human (Job 28) vs Xenopus (Job 29) TMEM168-FAM174A."""
import numpy as np
from style import DATA_DIR, PAL
from panels.struct3d import (
    build_cartoon_primitives,
    draw_outlined_atom,
    kabsch,
    parse_cif,
    render_cartoon,
)


def draw(fig):
    ax = fig.add_subplot(111)
    af3_2 = DATA_DIR / "af3_models/folds_2026_11_27_10_35"
    ch_h = parse_cif(af3_2 / "28_tmem168_12tm_fam174a_tm_trimmed/fold_28_tmem168_12tm_fam174a_tm_trimmed_model_0.cif")
    ch_x = parse_cif(af3_2 / "29_xenopus_tropicalis_tmem168_12tm_fam174a_tm/fold_29_xenopus_tropicalis_tmem168_12tm_fam174a_tm_model_0.cif")

    # Align Xenopus onto Human over TM3 (85-105) + FAM174A TM (8-34)
    P_x = np.array([ch_x["A"][r]["ca"] for r in range(85, 106)] + [ch_x["B"][k]["ca"] for k in range(8, 35)])
    Q_h = np.array([ch_h["A"][r]["ca"] for r in range(85, 106)] + [ch_h["B"][k]["ca"] for k in range(8, 35)])
    R, t_vec = kabsch(P_x, Q_h)
    xf = lambda pt: pt @ R.T + t_vec

    # Membrane-normal vertical axis (+Y = cytosol)
    vy = ch_h["A"][89]["ca"] - ch_h["A"][109]["ca"]
    vy /= np.linalg.norm(vy)
    ctr_tm = np.mean([ch_h["A"][r]["ca"] for r in range(36, 401)], axis=0)
    ctr_fam = np.mean([ch_h["B"][k]["ca"] for k in range(10, 32)], axis=0)
    vz = ctr_fam - ctr_tm
    vz = vz - np.dot(vz, vy) * vy
    vz /= np.linalg.norm(vz)
    vx = np.cross(vy, vz)
    ang = np.deg2rad(22)
    vx2 = np.cos(ang) * vx + np.sin(ang) * vz
    vz2 = -np.sin(ang) * vx + np.cos(ang) * vz
    basis = np.vstack([vx2, vy, vz2])
    origin = 0.5 * (ch_h["A"][98]["ca"] + ch_h["B"][20]["ca"])

    proj_h = lambda pt: (pt - origin) @ basis.T
    proj_x = lambda pt: (xf(pt) - origin) @ basis.T

    # Subtle bilayer band
    ax.axhspan(-12, 12, color=PAL["mem"], alpha=0.65, zorder=0)
    ax.axhline(12, color=PAL["rule"], lw=0.5, ls=":", zorder=1)
    ax.axhline(-12, color=PAL["rule"], lw=0.5, ls=":", zorder=1)

    prims = []
    # Background 12-TM helices as pale outlined cylinders (keeps the cradle crystal-clear!)
    for s, e in [(36, 56), (118, 141), (173, 192), (199, 219), (223, 243), (265, 285), (293, 313), (352, 372), (380, 400)]:
        prims.extend(build_cartoon_primitives(
            ch_h["A"], list(range(s, e + 1)), proj_h, lambda r: "#DCE7F0",
            helix_w=1.25, loop_w=0.40, alpha=0.58, outline="#8CA4B8", outline_lw=0.32,
            fog=0.35, style="cylinder"
        ))

    # Foreground contacting TM2 (61-83), TM3 (86-109), and newly resolved TM5 (153-175) as crisp ribbons
    for s, e, col in [(61, 83, "#66AAD1"), (86, 109, PAL["tm12"]), (153, 175, PAL["clancd_dk"])]:
        prims.extend(build_cartoon_primitives(
            ch_h["A"], list(range(s, e + 1)), proj_h, lambda r, c=col: c,
            helix_w=1.22, loop_w=0.45, alpha=0.96, outline="#1C1C1C", outline_lw=0.48,
            subdiv=4, fog=0.22, style="ribbon"
        ))

    # Xenopus FAM174A TM ghost (orange) + Human FAM174A TM (bluish green)
    prims.extend(build_cartoon_primitives(
        ch_x["B"], list(range(5, 42)), proj_x, lambda r: PAL["patch1"],
        helix_w=1.02, loop_w=0.40, alpha=0.68, outline="#8A5E00", outline_lw=0.35,
        subdiv=4, fog=0.15, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        ch_h["B"], list(range(5, 42)), proj_h, lambda r: PAL["fam174a"],
        helix_w=1.26, loop_w=0.45, alpha=0.98, outline="#1C1C1C", outline_lw=0.52,
        subdiv=4, fog=0.12, style="ribbon"
    ))

    render_cartoon(ax, prims)

    # Conserved contact pairs
    pairs = [
        (98, 20, "W98–S132\n3.19 / 3.29 Å", (-8.5, 2.5), "right"),
        (93, 27, "S93–F139", (-7.0, 7.6), "right"),
        (170, 12, "TM5\nT170–A124", (7.2, 2.0), "left"),
        (101, 16, "F101–L128", (-7.5, -5.0), "right"),
    ]
    for ra, rb, lbl, (dx, dy), ha in pairs:
        pA = proj_h(ch_h["A"][ra]["ca"])
        pB = proj_h(ch_h["B"][rb]["ca"])
        ax.plot([pA[0], pB[0]], [pA[1], pB[1]], color=PAL["brugada"], lw=1.05, ls="--", zorder=9)
        draw_outlined_atom(ax, pA, 0.85, PAL["tm12"], zord=10.0)
        draw_outlined_atom(ax, pB, 0.85, PAL["fam174a"], zord=10.0)
        mid = 0.5 * (pA + pB)
        ax.annotate(lbl, xy=(mid[0], mid[1]), xytext=(mid[0] + dx, mid[1] + dy),
                    fontsize=5.1, fontweight="bold" if "W98" in lbl else "normal",
                    color=PAL["ink"], ha=ha, va="center",
                    bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88),
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["rule"], shrinkB=2), zorder=11)

    ax.text(26.2, 14.8, "Cytosol (C-tail +)", fontsize=5.0, color=PAL["ink"], ha="right")
    ax.text(26.2, -15.2, "Lumen (N-tail)", fontsize=5.0, color=PAL["ink"], ha="right")

    ax.plot([], [], color=PAL["fam174a"], lw=2.8, label="Human FAM174A")
    ax.plot([], [], color=PAL["patch1"], lw=2.2, label="Xenopus FAM174A")
    ax.legend(loc="lower left", frameon=False, fontsize=5.0, handlelength=1.1, borderpad=0.25, labelspacing=0.2)
    ax.text(0.97, 0.03, "350-Myr RMSD = 0.39 Å", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.2, fontweight="bold", color=PAL["ink"])

    ax.set_aspect("equal")
    ax.set_xlim(-24.5, 27.8)
    ax.set_ylim(-23.5, 23.5)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color(PAL["ink"])
        sp.set_linewidth(0.65)
    ax.set_title("Human vs. Xenopus TMEM168–FAM174A complex", fontsize=6.5, fontweight="bold", pad=4)
