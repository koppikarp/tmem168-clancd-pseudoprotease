"""Figure 4, Panel b: Orthogonal AMBER ff14SB physics validation of Brugada p.Arg539Gln.
Left: AMBER ff14SB + GBn2 C-clasp binding ddG (kcal/mol) vs 5 common benign gnomAD Clan CD controls and p.Thr497Met.
Right: 12-trajectory explicit-solvent NPT MD (AMBER ff14SB + TIP3P-FB, 310 K, 1 bar; 3 reps x 200 ps = 120 frames/variant)
       showing 539--Thr688.O heavy-atom distance distributions and H-bond occupancies.
"""
import json
import numpy as np
from matplotlib.gridspec import GridSpec
from style import DATA_DIR, PAL


def draw(fig):
    ddg_d = json.loads((DATA_DIR / "orthogonal/physics_ddg_and_interfaces.json").read_text())
    md_d = json.loads((DATA_DIR / "orthogonal/merged_explicit_md_12reps.json").read_text())

    gs = GridSpec(1, 2, figure=fig, width_ratios=[0.95, 1.45], wspace=0.42, left=0.11, right=0.98, top=0.84, bottom=0.19)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # ---- Left: AMBER ff14SB + GBn2 C-clasp binding ddG ----
    clasp_rows = ddg_d["clasp_ddg_panel"]
    rq_ddg = next(r["ddg_clasp_kcal"] for r in clasp_rows if r["variant"] == "p.Arg539Gln")
    tm_ddg = next(r["ddg_clasp_kcal"] for r in clasp_rows if r["variant"] == "p.Thr497Met")
    ben_ddgs = [r["ddg_clasp_kcal"] for r in clasp_rows if ("benign" in r["group"] or "AC73" in r["group"])]

    rng = np.random.default_rng(7)
    x1 = np.array([0, 1, 2])
    vals1 = [rq_ddg, float(np.mean(ben_ddgs)), tm_ddg]
    cols1 = [PAL["brugada"], PAL["ctrl"], PAL["tm12"]]
    ax1.axhline(0.0, color=PAL["ink"], lw=0.55, zorder=1)
    ax1.bar(x1, vals1, width=0.56, color=cols1, alpha=0.86, zorder=2)
    ax1.scatter(1 + rng.uniform(-0.14, 0.14, len(ben_ddgs)), ben_ddgs,
                s=8.5, color=PAL["ink"], alpha=0.85, zorder=4, linewidths=0)

    ax1.text(0, rq_ddg + 0.22, f"+{rq_ddg:.2f}", ha="center", va="bottom",
             fontsize=5.3, fontweight="bold", color=PAL["brugada"])
    ax1.text(1, max(ben_ddgs) + 0.25, f"+{np.mean(ben_ddgs):.2f}", ha="center", va="bottom",
             fontsize=5.1, color=PAL["muted"])
    ax1.text(2, tm_ddg - 0.25, f"{tm_ddg:.2f}", ha="center", va="top",
             fontsize=5.1, color=PAL["tm12"])

    ax1.set_xticks(x1)
    ax1.set_xticklabels(["R539Q\n(BrS)", "Benign\n(n=5)", "T497M\n(β3)"], fontsize=5.3)
    ax1.set_xlim(-0.55, 2.55)
    ax1.set_ylim(-2.8, 6.2)
    ax1.set_ylabel("AMBER ΔΔG (kcal/mol)", fontsize=5.6)
    ax1.tick_params(axis="y", labelsize=5.3)
    ax1.set_title("C-clasp ΔΔG (GBn2)", fontsize=5.9, fontweight="bold", pad=4)

    # ---- Right: Explicit-solvent NPT MD (3 reps x 200 ps = 120 frames/variant) ----
    by_var = {}
    for rep in md_d["replicates"]:
        by_var.setdefault(rep["variant"], []).extend(rep["d_539_T688_trace"])

    order = [
        ("WT", "WT", PAL["clancd"]),
        ("p.Pro582Leu", "P582L\n(benign)", PAL["ctrl"]),
        ("p.Thr497Met", "T497M\n(β3)", PAL["tm12"]),
        ("p.Arg539Gln", "R539Q\n(BrS)", PAL["brugada"]),
    ]
    ax2.axhline(3.5, color=PAL["muted"], lw=0.7, ls="--", zorder=1)
    ax2.text(3.92, 3.57, "3.5 Å", fontsize=5.0, color=PAL["muted"], ha="right", va="bottom")

    for i, (key, lbl, col) in enumerate(order):
        arr = np.array(by_var[key], dtype=float)
        occ = 100.0 * float(np.mean(arr <= 3.5))
        jx = i + rng.uniform(-0.22, 0.22, len(arr))
        ax2.scatter(jx, arr, s=5.0, color=col, alpha=0.38, linewidths=0, zorder=2)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax2.plot([i - 0.24, i + 0.24], [med, med], color=PAL["ink"], lw=1.35, zorder=5)
        ax2.plot([i, i], [q25, q75], color=PAL["ink"], lw=1.0, zorder=4)
        top_y = max(float(arr.max()), 3.65) + 0.18
        if i == 3:
            top_y = 6.32
        ax2.text(i, top_y, f"{occ:.0f}%", ha="center", va="bottom",
                 fontsize=5.2, fontweight="bold" if i == 3 else "normal",
                 color=PAL["brugada"] if i == 3 else PAL["ink"])

    ax2.set_xticks(range(len(order)))
    ax2.set_xticklabels([o[1] for o in order], fontsize=5.2)
    ax2.set_xlim(-0.55, 3.98)
    ax2.set_ylim(2.3, 6.95)
    ax2.set_ylabel("539–T688.O (Å, MD)", fontsize=5.6)
    ax2.tick_params(axis="y", labelsize=5.3)
    ax2.set_title("Explicit-solvent MD (310 K, 3 reps)", fontsize=5.9, fontweight="bold", pad=4)
    ax2.text(0.03, 0.96, "H-bond occupancy", transform=ax2.transAxes,
             ha="left", va="top", fontsize=5.0, color=PAL["muted"])
