"""Figure 1, Panel b: py2Dmol-style flat-shaded Richardson cartoon of TMEM168 Clan CD superposed on human PIGK."""
import numpy as np
from style import DARK_DIR, PAL
from panels.struct3d import (
    build_cartoon_primitives,
    draw_outlined_atom,
    kabsch,
    parse_pdb,
    render_cartoon,
)


def draw(fig):
    ax = fig.add_subplot(111)

    tmem = parse_pdb(DARK_DIR / "TMEM168_Q9H0V1_full.pdb")
    pigk = parse_pdb(DARK_DIR / "AF_PIGK_Q92643.pdb")

    # Align on 17-residue beta3 + beta4 catalytic sheet core (RMSD = 0.61 A)
    t_core = list(range(498, 506)) + list(range(539, 548))
    p_core = list(range(157, 165)) + list(range(198, 207))
    R, t_vec = kabsch(
        np.array([tmem[r]["ca"] for r in t_core]),
        np.array([pigk[r]["ca"] for r in p_core]),
    )
    xform = lambda pt: pt @ R.T + t_vec

    h505 = xform(tmem[505]["ca"])
    e547 = xform(tmem[547]["ca"])
    r539 = xform(tmem[539]["ca"])
    d545 = xform(tmem[545]["ca"])
    c423 = xform(tmem[423]["ca"])
    d466 = xform(tmem[466]["ca"])

    vx = e547 - h505
    vx /= np.linalg.norm(vx)
    vy = (0.5 * (h505 + e547)) - r539
    vy = vy - np.dot(vy, vx) * vx
    vy /= np.linalg.norm(vy)
    vz = np.cross(vx, vy)
    a1, a2 = np.deg2rad(20), np.deg2rad(-14)
    vy1 = np.cos(a1) * vy + np.sin(a1) * vz
    vz1 = -np.sin(a1) * vy + np.cos(a1) * vz
    vx2 = np.cos(a2) * vx + np.sin(a2) * vz1
    vz2 = -np.sin(a2) * vx + np.cos(a2) * vz1
    basis = np.vstack([vx2, vy1, vz2])
    origin = 0.5 * (h505 + r539)

    proj_t = lambda pt: (xform(pt) - origin) @ basis.T
    proj_p = lambda pt: (pt - origin) @ basis.T

    def tmem_col(r):
        if 464 <= r <= 471:
            return PAL["patch1"]
        if (497 <= r <= 505) or (539 <= r <= 547):
            return PAL["clancd_dk"]
        if 681 <= r <= 695:
            return PAL["brugada"]
        if 418 <= r <= 429:
            return PAL["ctrl"]
        return PAL["clancd"]

    prims = []
    # Soft ghost PIGK reference cartoon behind
    p_rs = [r for r in range(60, 290) if r in pigk]
    prims.extend(build_cartoon_primitives(
        pigk, p_rs, proj_p, lambda r: "#EFE2EB",
        helix_w=0.95, strand_w=0.88, loop_w=0.30,
        alpha=0.50, outline="#A87A98", outline_lw=0.28, subdiv=3, fog=0.40, style="ribbon"
    ))
    # TMEM168 Clan CD (418-635) + C-clasp (681-695)
    prims.extend(build_cartoon_primitives(
        tmem, list(range(418, 636)), proj_t, tmem_col,
        helix_w=1.18, strand_w=1.12, loop_w=0.42,
        alpha=0.97, outline="#1C1C1C", outline_lw=0.48, subdiv=4, fog=0.30, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        tmem, list(range(681, 696)), proj_t, lambda r: PAL["brugada"],
        helix_w=1.15, strand_w=1.15, loop_w=0.46,
        alpha=0.98, outline="#1C1C1C", outline_lw=0.52, subdiv=4, fog=0.18, style="ribbon"
    ))

    render_cartoon(ax, prims)

    # Highlight key C-alpha sites as crisp outlined spheres
    marks = [
        (proj_t(tmem[505]["ca"]), PAL["clancd"], "H505 / PIGK H164", (-6.8, 1.5), "right"),
        (proj_t(tmem[547]["ca"]), PAL["triad"], "E547 / PIGK C206\n(0.49 Å)", (6.8, 5.2), "left"),
        (proj_t(tmem[545]["ca"]), PAL["clancd_dk"], "D545", (6.8, -1.8), "left"),
        (proj_t(tmem[539]["ca"]), PAL["brugada"], "R539 + C-clasp", (-5.8, -4.5), "right"),
        (proj_t(tmem[466]["ca"]), PAL["patch1"], "Patch 1\n(464–471)", (-7.0, -1.2), "right"),
        (proj_t(tmem[423]["ca"]), PAL["ctrl"], "420–428 loop", (6.5, 1.8), "left"),
    ]
    for pt, col, txt, (dx, dy), ha in marks:
        draw_outlined_atom(ax, pt, 0.95, col, zord=10.0)
        ax.annotate(
            txt, xy=(pt[0], pt[1]), xytext=(pt[0] + dx, pt[1] + dy),
            fontsize=5.2, color=PAL["ink"],
            fontweight="bold" if ("547" in txt or "539" in txt) else "normal",
            ha=ha, va="center",
            bbox=dict(fc="white", ec="none", pad=0.45, alpha=0.86),
            arrowprops=dict(arrowstyle="-", lw=0.55, color=PAL["rule"], shrinkA=1, shrinkB=3),
            zorder=11,
        )

    ax.plot([], [], color=PAL["clancd"], lw=2.8, label="TMEM168 (418–635)")
    ax.plot([], [], color="#C78FB0", lw=2.4, label="Human PIGK")
    ax.plot([], [], color=PAL["brugada"], lw=2.8, label="C-clasp (681–695)")
    ax.legend(loc="upper left", frameon=False, fontsize=5.1, handlelength=1.1, borderpad=0.1, labelspacing=0.22)
    ax.text(0.98, 0.03, "β3–β4 RMSD = 0.61 Å", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=5.4, fontweight="bold", color=PAL["ink"])

    # Fit entire TMEM168 Clan CD + C-clasp + 418-429 loop cleanly without any top/bottom clipping
    all_t = np.array([proj_t(tmem[r]["ca"]) for r in list(range(418, 636)) + list(range(681, 696))])
    xmin, xmax = all_t[:, 0].min(), all_t[:, 0].max()
    ymin, ymax = all_t[:, 1].min(), all_t[:, 1].max()
    ax.set_aspect("equal")
    ax.set_xlim(min(-39, xmin - 16), max(35, xmax + 11))
    ax.set_ylim(ymin - 3.0, ymax + 4.5)
    ax.axis("off")
    ax.set_title("TMEM168 Clan CD superposed on human PIGK", fontsize=6.6, fontweight="bold", pad=4)
