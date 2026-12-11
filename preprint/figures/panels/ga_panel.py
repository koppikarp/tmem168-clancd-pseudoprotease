"""Graphical Abstract: Three-panel visual synthesis of TMEM168 architecture, FAM174A/homodimer assembly, and Brugada R539Q."""
import numpy as np
from matplotlib.patches import FancyBboxPatch, Rectangle
from style import DATA_DIR, PAL
from panels.struct3d import (
    build_cartoon_primitives,
    draw_outlined_atom,
    parse_cif,
    render_cartoon,
)


def draw(fig):
    # Clean 3-column GridSpec inside 183 x 64 mm with pure white background and crisp hairlines
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.05, 0.95], wspace=0.14, left=0.02, right=0.98, top=0.87, bottom=0.06)

    # =========================================================================
    # PANEL 1: Real py2Dmol-style full-length TMEM168 + FAM174A across bilayer
    # =========================================================================
    ax1 = fig.add_subplot(gs[0, 0])
    af3_2 = DATA_DIR / "af3_models/folds_2026_11_27_10_35"
    ch = parse_cif(af3_2 / "30_tmem168_2x_fam174a_tm_2x_tetramer/fold_30_tmem168_2x_fam174a_tm_2x_tetramer_model_0.cif")
    cA, cC = ch["A"], ch["C"]

    # Membrane-normal vertical axis (+Y = cytosol/Clan CD)
    vy = cA[89]["ca"] - cA[109]["ca"]
    vy /= np.linalg.norm(vy)
    # Orient +X from FAM174A toward Clan CD / C-clasp
    p_fam = np.mean([cC[r]["ca"] for r in range(10, 32)], axis=0)
    p_cd = np.mean([cA[r]["ca"] for r in range(430, 636)], axis=0)
    vx = p_cd - p_fam
    vx = vx - np.dot(vx, vy) * vy
    vx /= np.linalg.norm(vx)
    vz = np.cross(vx, vy)
    basis = np.vstack([vx, vy, vz])
    tm_ctr = np.mean([cA[r]["ca"] for r in range(36, 401)], axis=0)
    proj = lambda pt: (pt - tm_ctr) @ basis.T

    # Subtle lipid bilayer band
    ax1.axhspan(-13, 13, color=PAL["mem"], zorder=0)
    ax1.axhline(13, color=PAL["rule"], lw=0.5, ls="--", zorder=1)
    ax1.axhline(-13, color=PAL["rule"], lw=0.5, ls="--", zorder=1)

    prims = []
    prims.extend(build_cartoon_primitives(
        cA, list(range(30, 412)), proj, lambda r: PAL["tm12"],
        helix_w=1.65, loop_w=0.55, alpha=0.90, outline="#1C1C1C", outline_lw=0.35,
        subdiv=2, fog=0.30, style="cylinder"
    ))
    def cd_col(r):
        if 463 <= r <= 471:
            return PAL["patch1"]
        return PAL["clancd"]
    prims.extend(build_cartoon_primitives(
        cA, list(range(430, 636)), proj, cd_col,
        helix_w=1.55, strand_w=1.50, loop_w=0.60, alpha=0.96, outline="#1C1C1C", outline_lw=0.38,
        subdiv=3, fog=0.25, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        cA, list(range(642, 675)), proj, lambda r: PAL["patch1"],
        helix_w=1.35, loop_w=0.55, alpha=0.92, outline="#1C1C1C", outline_lw=0.35,
        subdiv=2, fog=0.20, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        cA, list(range(681, 696)), proj, lambda r: PAL["brugada"],
        helix_w=1.50, strand_w=1.55, loop_w=0.65, alpha=0.98, outline="#1C1C1C", outline_lw=0.42,
        subdiv=3, fog=0.12, style="ribbon"
    ))
    prims.extend(build_cartoon_primitives(
        cC, list(range(6, 42)), proj, lambda r: PAL["fam174a"],
        helix_w=1.95, loop_w=0.70, alpha=0.98, outline="#1C1C1C", outline_lw=0.48,
        subdiv=3, fog=0.10, style="cylinder"
    ))
    render_cartoon(ax1, prims)

    p_r539 = proj(cA[539]["ca"])
    p_e547 = proj(cA[547]["ca"])
    p_p1 = proj(cA[467]["ca"])
    p_fc = proj(p_fam)
    draw_outlined_atom(ax1, p_r539, 1.8, PAL["brugada"], zord=10.0)
    draw_outlined_atom(ax1, p_e547, 1.6, PAL["triad"], zord=10.0)
    draw_outlined_atom(ax1, p_p1, 1.7, PAL["patch1"], zord=10.0)

    ax1.annotate("Clan CD pseudoprotease\n(0/732 Cys at E547)", xy=(p_e547[0], p_e547[1]),
                 xytext=(-44, 58), ha="left", va="center", fontsize=5.0, fontweight="bold", color=PAL["clancd"],
                 bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88),
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["clancd"]), zorder=11)
    ax1.annotate("Patch 1\n(464–471)", xy=(p_p1[0], p_p1[1]), xytext=(34, 62),
                 ha="left", va="center", fontsize=5.0, fontweight="bold", color=PAL["patch1"],
                 bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88),
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["patch1"]), zorder=11)
    ax1.annotate("R539 + C-clasp", xy=(p_r539[0], p_r539[1]), xytext=(32, 34),
                 ha="left", va="center", fontsize=5.0, fontweight="bold", color=PAL["brugada"],
                 bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88),
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["brugada"]), zorder=11)
    ax1.annotate("FAM174A\n(Type I, W98–S132)", xy=(p_fc[0], p_fc[1]), xytext=(-45, -28),
                 ha="left", va="center", fontsize=5.0, fontweight="bold", color=PAL["fam174a"],
                 bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88),
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=PAL["fam174a"]), zorder=11)
    ax1.text(56, 17, "Cytosol", fontsize=5.0, color=PAL["ink"], ha="right", fontweight="bold")
    ax1.text(56, -18, "Lumen", fontsize=5.0, color=PAL["ink"], ha="right")
    ax1.text(28, -32, "12-TM (732/732 N_in–C_in)", fontsize=5.0, color=PAL["tm12"], ha="center", fontweight="bold",
             bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.88))

    ax1.set_aspect("equal")
    ax1.set_xlim(-46, 58)
    ax1.set_ylim(-38, 82)
    ax1.axis("off")
    ax1.set_title("1. Revised 12-TM cytosolic Clan CD fold", fontsize=6.4, fontweight="bold", pad=4)

    # =========================================================================
    # PANEL 2: 2:2 TMEM168_2-FAM174A_2 heterotetramer assembly (real coordinates)
    # =========================================================================
    ax2 = fig.add_subplot(gs[0, 1])
    cB, cD = ch["B"], ch["D"]
    mA = np.mean([cA[r]["ca"] for r in range(36, 401)], axis=0)
    mB = np.mean([cB[r]["ca"] for r in range(36, 401)], axis=0)
    mid_z = 0.5 * (cA[467]["ca"] + cB[467]["ca"])
    vx2 = (mB - mA) / np.linalg.norm(mB - mA)
    vy2 = mid_z - 0.5 * (mA + mB)
    vy2 = (vy2 - np.dot(vy2, vx2) * vx2)
    vy2 /= np.linalg.norm(vy2)
    vz2 = np.cross(vx2, vy2)
    b2 = np.vstack([vx2, vy2, vz2])
    o2 = 0.5 * (mA + mB)
    proj2 = lambda pt: (pt - o2) @ b2.T

    p2 = []
    for cid, tcol, ccol in [("A", PAL["tm12"], PAL["clancd"]), ("B", "#5B9EC9", "#2E89BD")]:
        cd_d = ch[cid]
        p2.extend(build_cartoon_primitives(
            cd_d, list(range(30, 412)), proj2, lambda r, tc=tcol: tc,
            helix_w=1.85, loop_w=0.60, alpha=0.88, outline="#1C1C1C", outline_lw=0.30,
            subdiv=2, fog=0.28, style="cylinder"
        ))
        p2.extend(build_cartoon_primitives(
            cd_d, list(range(430, 636)), proj2, lambda r, cc=ccol: PAL["patch1"] if 463 <= r <= 471 else cc,
            helix_w=1.80, strand_w=1.70, loop_w=0.70, alpha=0.95, outline="#1C1C1C", outline_lw=0.32,
            subdiv=2, fog=0.22, style="ribbon"
        ))
    for fc in ("C", "D"):
        p2.extend(build_cartoon_primitives(
            ch[fc], list(range(6, 42)), proj2, lambda r: PAL["fam174a"],
            helix_w=2.30, loop_w=0.80, alpha=0.99, outline="#1C1C1C", outline_lw=0.45,
            subdiv=2, fog=0.08, style="cylinder"
        ))
    render_cartoon(ax2, p2)

    pz = proj2(mid_z)
    draw_outlined_atom(ax2, pz, 2.6, PAL["patch1"], zord=10.0)
    ax2.annotate("Patch 1 C2 homodimer\nminPAE 3.2–3.8 Å | D466A/S468A KO",
                 xy=(pz[0], pz[1]), xytext=(0, 42), ha="center", va="bottom",
                 fontsize=5.0, fontweight="bold", color=PAL["ink"],
                 arrowprops=dict(arrowstyle="-", lw=0.55, color=PAL["patch1"]), zorder=11)
    ax2.text(0, -39, "350-Myr FAM174A (RMSD 0.39 Å; ipTM 0.62 hum / 0.68 frog)\n2:2 TM midplane span ≈ 12.8 nm",
             ha="center", va="top", fontsize=5.0, color=PAL["fam174a"], fontweight="bold")

    ax2.set_aspect("equal")
    ax2.set_xlim(-92, 92)
    ax2.set_ylim(-56, 62)
    ax2.axis("off")
    ax2.set_title(r"2. Conserved 2:2 TMEM168$_2$–FAM174A$_2$ complex", fontsize=6.4, fontweight="bold", pad=4)

    # =========================================================================
    # PANEL 3: Brugada p.Arg539Gln cytosolic clasp rupture -> CRYAB -> Nav1.5
    # =========================================================================
    ax3 = fig.add_subplot(gs[0, 2])
    ax3.set_xlim(0, 1)
    ax3.set_ylim(0, 1)
    ax3.axis("off")

    # Three crisp white bordered nodes connected vertically (zero gray boxes!)
    nodes = [
        (0.84, "Brugada p.Arg539Gln (100% conserved)", "Severs cytosolic R539–T688 C-clasp\n" + r"(3.0 $\mu$s MD: 87% $\rightarrow$ 28% H-bond)", PAL["brugada"]),
        (0.49, "Cytosolic Clan CD destabilization", "Core drift (+1.07 Å) in cytosol;\nmatches cytosolic CRYAB compartment", PAL["clancd"]),
        (0.15, "Nav1.5 (SCN5A) loss of surface expression", r"CRYAB sequestration $\rightarrow$ Nedd4-2" + "\nubiquitination (PMID: 34086898)", PAL["ink"]),
    ]
    for yc, head, sub, ec in nodes:
        ax3.add_patch(FancyBboxPatch((0.04, yc - 0.12), 0.92, 0.24,
                                     boxstyle="round,pad=0.015,rounding_size=0.04",
                                     facecolor="white", edgecolor=ec, linewidth=1.0, zorder=2))
        ax3.text(0.50, yc + 0.055, head, ha="center", va="center", fontsize=5.2, fontweight="bold", color=ec, zorder=3)
        ax3.text(0.50, yc - 0.042, sub, ha="center", va="center", fontsize=5.0, color=PAL["ink"], zorder=3)

    for y_from, y_to in [(0.71, 0.625), (0.36, 0.285)]:
        ax3.annotate("", xy=(0.50, y_to), xytext=(0.50, y_from),
                     arrowprops=dict(arrowstyle="-|>", lw=1.0, color=PAL["ink"], mutation_scale=8))

    ax3.set_title("3. Cytosolic mechanism of Brugada p.R539Q", fontsize=6.4, fontweight="bold", pad=4)
