"""Figure 4, Panel b: Biowulf 3.0 us explicit-solvent AMBER 26 MD validation of Brugada p.Arg539Gln.
Left: 12-trajectory unrestrained explicit-solvent NPT MD (AMBER ff14SB + TIP3P, 310 K, 1 bar;
      3 replicates x 250 ns = 3.0 us total, 50-250 ns equilibrated window) showing
      539--Thr688.O distances and replicate-mean H-bond occupancies.
Right: Clan CD core Ca RMSD (residues 435-630) over 50-250 ns across 3 replicates per variant.
"""
import json
import numpy as np
from matplotlib.gridspec import GridSpec
from style import DATA_DIR, PAL


def draw(fig):
    md_d = json.loads((DATA_DIR / "orthogonal/tmem168_biowulf_md_summary.json").read_text())

    gs = GridSpec(
        1, 2, figure=fig, width_ratios=[1.22, 1.0], wspace=0.40,
        left=0.11, right=0.98, top=0.83, bottom=0.20,
    )
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    order = [
        ("WT", "WT", PAL["clancd"]),
        ("P582L", "P582L\n(gnomAD)", PAL["ctrl"]),
        ("T497M", "T497M\n(β3)", PAL["triad"]),
        ("R539Q", "R539Q\n(BrS)", PAL["brugada"]),
    ]

    by_var = {k: [] for k, _, _ in order}
    for rep in md_d["replicates"]:
        if rep["variant"] in by_var:
            by_var[rep["variant"]].append(rep)

    rng = np.random.default_rng(7)

    # ---- Left: 539--Thr688.O clasp bond across 50-250 ns (3 reps/variant) ----
    ax1.axhline(3.5, color=PAL["rule"], lw=0.7, ls="--", zorder=1)
    ax1.text(3.78, 3.57, "3.5 Å", fontsize=5.0, color=PAL["ink"], ha="right", va="bottom",
             bbox=dict(fc="white", ec="none", pad=0.25, alpha=0.85))

    for i, (key, _, col) in enumerate(order):
        reps = by_var[key]
        # 50-250 ns converged window (indices 100..499 at 0.5 ns/bin); subsample every 2nd bin for crisp plotting
        eq_traces = np.concatenate([np.array(r["d_539_T688_trace_0p5ns"][100:], dtype=float) for r in reps])
        sub = eq_traces[::2]
        jx = i + rng.uniform(-0.22, 0.22, len(sub))
        ax1.scatter(jx, sub, s=3.2, color=col, alpha=0.22, linewidths=0, zorder=2, clip_on=True)

        q25, med, q75 = np.percentile(eq_traces, [25, 50, 75])
        ax1.plot([i - 0.24, i + 0.24], [med, med], color=PAL["ink"], lw=1.35, zorder=5)
        ax1.plot([i, i], [q25, q75], color=PAL["ink"], lw=1.0, zorder=4)

        rep_means = [r["d_539_T688_eq_mean"] for r in reps]
        ax1.scatter(
            [i - 0.13, i, i + 0.13], rep_means, marker="D", s=14.0,
            facecolor=col, edgecolor=PAL["ink"], linewidths=0.5, zorder=6,
        )

        occ = float(np.mean([r["hb_539_T688_eq_pct"] for r in reps]))
        ax1.text(
            i, 7.50, f"{occ:.0f}%", ha="center", va="bottom",
            fontsize=5.2, fontweight="bold" if i == 3 else "normal",
            color=PAL["brugada"] if i == 3 else PAL["ink"],
            bbox=dict(fc="white", ec="none", pad=0.35, alpha=0.92), zorder=7,
        )

    # Welch two-sided bracket: WT vs R539Q (hb_539_T688_eq_pct P = 0.020)
    yb1, hb1 = 8.20, 0.16
    ax1.plot([0, 0, 3, 3], [yb1, yb1 + hb1, yb1 + hb1, yb1], color=PAL["ink"], lw=0.65, zorder=7)
    ax1.text(1.5, yb1 + hb1 + 0.08, r"$P = 0.020$", ha="center", va="bottom", fontsize=5.0, color=PAL["ink"])

    ax1.set_xticks(range(len(order)))
    ax1.set_xticklabels([o[1] for o in order], fontsize=5.0)
    ax1.set_xlim(-0.55, 3.82)
    ax1.set_ylim(2.2, 9.05)
    ax1.set_ylabel("539–T688.O (Å, 50–250 ns)", fontsize=5.4)
    ax1.tick_params(axis="y", labelsize=5.1)
    ax1.set_title("C-clasp latch (3 × 250 ns MD)", fontsize=5.8, fontweight="bold", pad=4)
    ax1.text(0.02, 0.97, r"$\leq$3.5 Å occ.", transform=ax1.transAxes,
             ha="left", va="top", fontsize=5.0, color=PAL["ink"])

    # ---- Right: Clan CD core Ca RMSD across 50-250 ns (n = 3 replicates) ----
    x2 = np.arange(len(order))
    means2, sds2, reps_list = [], [], []
    for key, _, _ in order:
        vals = [r["core_rmsd_eq_mean"] for r in by_var[key]]
        reps_list.append(vals)
        means2.append(float(np.mean(vals)))
        sds2.append(float(np.std(vals, ddof=1)))

    cols2 = [o[2] for o in order]
    ax2.bar(x2, means2, width=0.56, color=cols2, alpha=0.84, zorder=2)
    ax2.errorbar(
        x2, means2, yerr=sds2, fmt="none", ecolor=PAL["ink"],
        elinewidth=0.75, capsize=2.0, capthick=0.65, zorder=4,
    )
    for i, vals in enumerate(reps_list):
        ax2.scatter([i - 0.11, i, i + 0.11], vals, s=9.5, color=PAL["ink"], zorder=5, linewidths=0)
        top_v = max(max(vals), means2[i] + sds2[i]) + 0.10
        ax2.text(
            i, top_v, f"{means2[i]:.2f}", ha="center", va="bottom",
            fontsize=5.0, fontweight="bold" if i == 3 else "normal",
            color=PAL["brugada"] if i == 3 else PAL["ink"],
        )

    # Welch two-sided bracket: WT vs R539Q (core_rmsd_eq_mean P = 0.0048)
    yb2, hb2 = 4.18, 0.10
    ax2.plot([0, 0, 3, 3], [yb2, yb2 + hb2, yb2 + hb2, yb2], color=PAL["ink"], lw=0.65, zorder=7)
    ax2.text(1.5, yb2 + hb2 + 0.05, r"$P = 0.0048$", ha="center", va="bottom", fontsize=5.0, color=PAL["ink"])

    ax2.set_xticks(x2)
    ax2.set_xticklabels([o[1] for o in order], fontsize=5.0)
    ax2.set_xlim(-0.55, 3.55)
    ax2.set_ylim(0.0, 4.78)
    ax2.set_ylabel("Core RMSD (Å, 50–250 ns)", fontsize=5.4)
    ax2.tick_params(axis="y", labelsize=5.1)
    ax2.set_title("Clan CD core stability (MD)", fontsize=5.8, fontweight="bold", pad=4)
