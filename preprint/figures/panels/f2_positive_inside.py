"""Figure 2, Panel b: Positive-inside net charge asymmetry across 732 full-length metazoan orthologs."""
import json
import numpy as np
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    pi = d["positive_inside"]

    groups = [
        ("−Z loops\n(lumenal)", np.array(pi["lumenal_negZ"]), PAL["ctrl"]),
        ("+Z 12-TM\nloops", np.array(pi["cyto_12TM_posZ"]), PAL["tm12"]),
        ("+Z 12-TM\n+ anchor", np.array(pi["cyto_12TM_plus_anchor"]), PAL["clancd"]),
    ]

    rng = np.random.default_rng(7)
    ax.axhline(0, color=PAL["rule"], lw=0.65, ls="--", zorder=0)

    xs = np.arange(len(groups))
    for i, (lbl, vals, col) in enumerate(groups):
        # Jittered strip (subsampled cleanly or all 732 with subtle alpha)
        jit = rng.normal(0, 0.085, len(vals))
        ax.scatter(i + jit, vals, s=3.5, color=col, alpha=0.22, edgecolors="none", zorder=2)
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        ax.plot([i - 0.22, i + 0.22], [med, med], color=PAL["ink"], lw=1.6, zorder=5)
        ax.plot([i, i], [q25, q75], color=PAL["ink"], lw=2.2, alpha=0.6, zorder=4)
        mean_v = vals.mean()
        ax.text(i, vals.max() + 1.3, f"{mean_v:+.1f}", ha="center", va="bottom",
                fontsize=5.6, fontweight="bold", color=PAL["ink"])

    ax.text(0.5, 0.96, "732 / 732 species (100%): +Z > −Z", transform=ax.transAxes,
            ha="center", va="top", fontsize=5.5, fontweight="bold", color=PAL["ink"])

    ax.set_xticks(xs)
    ax.set_xticklabels([g[0] for g in groups], fontsize=5.8)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(-10, 29)
    ax.set_ylabel("Net charge (K+R − D−E)", fontsize=6.2)
    ax.set_title("Positive-inside rule (n = 732)", fontsize=6.6, fontweight="bold", pad=4)
