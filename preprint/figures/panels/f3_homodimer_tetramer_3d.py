"""Figure 3, Panel c: py2Dmol-style flat-shaded cartoon of the 2:2 TMEM168-FAM174A heterotetramer (Job 30)."""
import numpy as np
from style import DATA_DIR, PAL
from panels.struct3d import (
    build_cartoon_primitives,
    draw_outlined_atom,
    parse_cif,
    render_cartoon,
)


def draw(fig):
    ax = fig.add_subplot(111)
    af3_2 = DATA_DIR / "af3_models/folds_2026_11_27_10_35"
    ch = parse_cif(af3_2 / "30_tmem168_2x_fam174a_tm_2x_tetramer/fold_30_tmem168_2x_fam174a_tm_2x_tetramer_model_0.cif")

    cA = np.mean([ch["A"][r]["ca"] for r in range(36, 401)], axis=0)
    cB = np.mean([ch["B"][r]["ca"] for r in range(36, 401)], axis=0)
    mid_cd = 0.5 * (ch["A"][467]["ca"] + ch["B"][467]["ca"])

    vx = cB - cA
    vx /= np.linalg.norm(vx)
    vy = mid_cd - 0.5 * (cA + cB)
    vy = vy - np.dot(vy, vx) * vx
    if np.linalg.norm(vy) < 1e-6:
        vy = np.array([0.0, 1.0, 0.0])
    vy /= np.linalg.norm(vy)
    vz = np.cross(vx, vy)
    ang = np.deg2rad(14)
    vy2 = np.cos(ang) * vy + np.sin(ang) * vz
    vz2 = -np.sin(ang) * vy + np.cos(ang) * vz
    basis = np.vstack([vx, vy2, vz2])
    origin = 0.5 * (cA + cB)
    proj = lambda pt: (pt - origin) @ basis.T

    prims = []
    # Use clean cylinders for the 12-TM bundles + Richardson ribbons for Clan CD, Patch 1, C-clasp & FAM174A!
    for chain_id, tm_col, cd_col in [("A", PAL["tm12"], PAL["clancd"]), ("B", "#5B9EC9", "#2E89BD")]:
        c = ch[chain_id]
        prims.extend(build_cartoon_primitives(
            c, list(range(30, 412)), proj, lambda r, tc=tm_col: tc,
            helix_w=1.85, strand_w=1.3, loop_w=0.60,
            alpha=0.90, outline="#1C1C1C", outline_lw=0.35, subdiv=2, fog=0.30, style="cylinder"
        ))
        def cd_color(r, cc=cd_col):
            if 463 <= r <= 471:
                return PAL["patch1"]
            return cc
        prims.extend(build_cartoon_primitives(
            c, list(range(430, 636)), proj, cd_color,
            helix_w=1.85, strand_w=1.75, loop_w=0.72,
            alpha=0.95, outline="#1C1C1C", outline_lw=0.36, subdiv=2, fog=0.25, style="ribbon"
        ))
        prims.extend(build_cartoon_primitives(
            c, list(range(681, 696)), proj, lambda r: PAL["brugada"],
            helix_w=1.8, strand_w=1.9, loop_w=0.80,
            alpha=0.98, outline="#1C1C1C", outline_lw=0.40, subdiv=2, fog=0.15, style="ribbon"
        ))

    # FAM174A TM subunits (Chains C & D) as vivid bold cylinders/ribbons
    for fc in ("C", "D"):
        c = ch[fc]
        prims.extend(build_cartoon_primitives(
            c, list(range(6, 42)), proj, lambda r: PAL["fam174a"],
            helix_w=2.35, loop_w=0.85,
            alpha=0.99, outline="#143326", outline_lw=0.52, subdiv=3, fog=0.08, style="cylinder"
        ))

    render_cartoon(ax, prims)

    p_zip = proj(mid_cd)
    p_C = proj(np.mean([ch["C"][r]["ca"] for r in range(10, 32)], axis=0))
    p_D = proj(np.mean([ch["D"][r]["ca"] for r in range(10, 32)], axis=0))
    p_rA = proj(ch["A"][539]["ca"])
    p_rB = proj(ch["B"][539]["ca"])

    draw_outlined_atom(ax, p_zip, 2.3, PAL["patch1"], zord=10.0)
    ax.annotate("Patch 1 C2 zipper\nD466–S468 / Y467–Y467\n" + r"(minPAE 3.8 Å; KO $\rightarrow$ 28.7 Å)",
                xy=(p_zip[0], p_zip[1]), xytext=(p_zip[0], p_zip[1] + 25),
                ha="center", va="bottom", fontsize=5.0, fontweight="bold", color=PAL["ink"],
                arrowprops=dict(arrowstyle="-", lw=0.6, color=PAL["patch1"], shrinkB=3), zorder=11)

    ax.annotate("FAM174A\n(ipTM 0.62)", xy=(p_C[0], p_C[1]), xytext=(p_C[0] - 8, p_C[1] - 25),
                ha="center", va="top", fontsize=5.0, fontweight="bold", color=PAL["fam174a"],
                arrowprops=dict(arrowstyle="-", lw=0.6, color=PAL["fam174a"], shrinkB=3), zorder=11)
    ax.annotate("FAM174A\n(ipTM 0.60)", xy=(p_D[0], p_D[1]), xytext=(p_D[0] + 8, p_D[1] - 25),
                ha="center", va="top", fontsize=5.0, fontweight="bold", color=PAL["fam174a"],
                arrowprops=dict(arrowstyle="-", lw=0.6, color=PAL["fam174a"], shrinkB=3), zorder=11)

    draw_outlined_atom(ax, p_rA, 1.8, PAL["brugada"], zord=10.0)
    draw_outlined_atom(ax, p_rB, 1.8, PAL["brugada"], zord=10.0)
    ax.text(p_rA[0] - 5, p_rA[1] + 12, "R539", fontsize=5.0, color=PAL["brugada"], fontweight="bold", ha="right",
            bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85), zorder=11)
    ax.text(p_rB[0] + 5, p_rB[1] + 14, "R539", fontsize=5.0, color=PAL["brugada"], fontweight="bold", ha="left",
            bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.85), zorder=11)

    pA_tm = proj(cA)
    pB_tm = proj(cB)
    y_bar = -38
    ax.annotate("", xy=(pB_tm[0], y_bar), xytext=(pA_tm[0], y_bar),
                arrowprops=dict(arrowstyle="<->", lw=0.7, color=PAL["rule"]))
    ax.text(0.5 * (pA_tm[0] + pB_tm[0]), y_bar - 3.5, "TM midplane span ≈ 12.8 nm",
            ha="center", va="top", fontsize=5.0, color=PAL["ink"])

    ax.set_aspect("equal")
    ax.set_xlim(-92, 92)
    ax.set_ylim(-50, 58)
    ax.axis("off")
    ax.set_title(r"2:2 TMEM168$_2$–FAM174A$_2$ heterotetramer", fontsize=6.5, fontweight="bold", pad=4)
