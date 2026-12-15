"""Figure 4, Panel a: py2Dmol-style flat-shaded Richardson close-up of Arg539 tripartite bridge (AF3 WT vs R539Q)."""
import numpy as np
from style import DATA_DIR, PAL
from panels.struct3d import (
    build_cartoon_primitives,
    draw_outlined_atom,
    draw_outlined_stick,
    kabsch,
    parse_cif,
    render_cartoon,
)


def draw(fig):
    ax = fig.add_subplot(111)
    af3_1 = DATA_DIR / "af3_models/folds_2026_11_27_10_10"
    wt = parse_cif(af3_1 / "13_tmem168_wt_monomer_af3/fold_13_tmem168_wt_monomer_af3_model_0.cif")["A"]
    rq = parse_cif(af3_1 / "14_tmem168_r539q_monomer/fold_14_tmem168_r539q_monomer_model_0.cif")["A"]

    core = list(range(495, 506)) + list(range(538, 548))
    R, t_vec = kabsch(np.array([rq[r]["ca"] for r in core]), np.array([wt[r]["ca"] for r in core]))
    xf = lambda pt: pt @ R.T + t_vec

    p539, p497, p688 = wt[539]["ca"], wt[497]["ca"], wt[688]["ca"]
    vx = p688 - p497
    vx /= np.linalg.norm(vx)
    vy = p539 - 0.5 * (p497 + p688)
    vy = vy - np.dot(vy, vx) * vx
    vy /= np.linalg.norm(vy)
    vz = np.cross(vx, vy)
    ang = np.deg2rad(18)
    vy2 = np.cos(ang) * vy + np.sin(ang) * vz
    vz2 = -np.sin(ang) * vy + np.cos(ang) * vz
    basis = np.vstack([vx, vy2, vz2])
    origin = 0.5 * (p539 + 0.5 * (p497 + p688))
    proj = lambda pt: (pt - origin) @ basis.T

    # Flat arrowheaded beta-strands for beta3 (494-504), beta4 (537-546), and C-clasp (682-694)
    prims = []
    prims.extend(build_cartoon_primitives(
        wt, list(range(494, 505)), proj, lambda r: PAL["clancd"],
        strand_w=0.82, loop_w=0.40, alpha=0.88, outline="#1C1C1C", outline_lw=0.48,
        ss_override=["E"] * 11, fog=0.22, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        wt, list(range(537, 547)), proj, lambda r: PAL["clancd_dk"],
        strand_w=0.88, loop_w=0.40, alpha=0.92, outline="#1C1C1C", outline_lw=0.50,
        ss_override=["E"] * 10, fog=0.16, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        wt, list(range(682, 695)), proj, lambda r: PAL["brugada"],
        strand_w=0.85, loop_w=0.42, alpha=0.92, outline="#1C1C1C", outline_lw=0.50,
        ss_override=["C", "C"] + ["E"] * 9 + ["C", "C"], fog=0.18, style="ribbon"
    ))
    render_cartoon(ax, prims)

    def draw_sidechain(chain_d, resi, pairs, col, lw=2.0, transform=None, zord=8.0):
        for a1, a2 in pairs:
            if a1 in chain_d[resi]["atoms"] and a2 in chain_d[resi]["atoms"]:
                c1 = transform(chain_d[resi]["atoms"][a1]) if transform else chain_d[resi]["atoms"][a1]
                c2 = transform(chain_d[resi]["atoms"][a2]) if transform else chain_d[resi]["atoms"][a2]
                draw_outlined_stick(ax, proj(c1), proj(c2), col, lw=lw, zord=zord)

    # WT Arg539, Thr497, Thr688 sticks + R539Q Gln539 overlay
    draw_sidechain(wt, 539, [("CA","CB"),("CB","CG"),("CG","CD"),("CD","NE"),("NE","CZ"),("CZ","NH1"),("CZ","NH2")], PAL["clancd"], lw=2.2, zord=8.2)
    draw_sidechain(wt, 497, [("CA","CB"),("CB","OG1")], PAL["clancd"], lw=1.9, zord=8.0)
    draw_sidechain(wt, 688, [("CA","C"),("C","O")], PAL["brugada"], lw=1.9, zord=8.0)
    draw_sidechain(rq, 539, [("CA","CB"),("CB","CG"),("CG","CD"),("CD","OE1"),("CD","NE2")], PAL["patch1"], lw=1.8, transform=xf, zord=8.6)

    ne_wt = proj(wt[539]["atoms"]["NE"])
    nh2_wt = proj(wt[539]["atoms"]["NH2"])
    og1_497 = proj(wt[497]["atoms"]["OG1"])
    o_688 = proj(wt[688]["atoms"]["O"])
    ne2_rq = proj(xf(rq[539]["atoms"]["NE2"]))

    # H-bonds: intact WT (dark ink dashed) vs severed R539Q (terracotta dotted)
    ax.plot([ne_wt[0], og1_497[0]], [ne_wt[1], og1_497[1]], color=PAL["ink"], lw=1.1, ls="--", zorder=9.2)
    ax.plot([nh2_wt[0], o_688[0]], [nh2_wt[1], o_688[1]], color=PAL["ink"], lw=1.1, ls="--", zorder=9.2)
    ax.plot([ne2_rq[0], o_688[0]], [ne2_rq[1], o_688[1]], color=PAL["brugada"], lw=1.15, ls=":", zorder=9.2)

    for pt, col in [(ne_wt, PAL["clancd_dk"]), (nh2_wt, PAL["clancd_dk"]), (og1_497, PAL["clancd"]), (o_688, PAL["brugada"]), (ne2_rq, PAL["patch1"])]:
        draw_outlined_atom(ax, pt, 0.45, col, zord=10.0)

    ax.annotate("T497 (β3)\n2.79 Å", xy=(og1_497[0], og1_497[1]), xytext=(og1_497[0] - 4.4, og1_497[1] + 2.4),
                fontsize=5.1, ha="right", va="center", color=PAL["clancd"], fontweight="bold",
                bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.88),
                arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["rule"]), zorder=11)
    ax.annotate("T688.O (C-clasp)\nWT: 2.68 Å", xy=(o_688[0], o_688[1]), xytext=(o_688[0] + 2.2, o_688[1] + 3.0),
                fontsize=5.1, ha="left", va="center", color=PAL["brugada"], fontweight="bold",
                bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.88),
                arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["rule"]), zorder=11)
    ax.annotate("Q539 (BrS)\n3.69 Å (unlatched)", xy=(ne2_rq[0], ne2_rq[1]), xytext=(ne2_rq[0] + 4.8, ne2_rq[1] - 4.8),
                fontsize=5.1, ha="left", va="center", color=PAL["ink"], fontweight="bold",
                bbox=dict(fc="white", ec="none", pad=0.45, alpha=0.90),
                arrowprops=dict(arrowstyle="-", lw=0.65, color=PAL["patch1"]), zorder=11)
    p_ca539 = proj(wt[539]["ca"])
    ax.annotate("R539 (β4, 100%)", xy=(p_ca539[0], p_ca539[1]), xytext=(p_ca539[0] - 4.0, p_ca539[1] + 3.6),
                fontsize=5.1, ha="right", va="center", color=PAL["clancd_dk"], fontweight="bold",
                bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.88),
                arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["rule"]), zorder=11)

    ax.text(0.97, 0.94, "Clan CD β3–β4–C-clasp inset", transform=ax.transAxes,
            ha="right", va="top", fontsize=5.0, color=PAL["ink"])

    ax.set_aspect("equal")
    ax.set_xlim(-13.2, 16.0)
    ax.set_ylim(-8.5, 9.5)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color(PAL["ink"])
        sp.set_linewidth(0.65)
    ax.set_title("Arg539 tripartite β3–β4–C-clasp bridge", fontsize=6.6, fontweight="bold", pad=4)
