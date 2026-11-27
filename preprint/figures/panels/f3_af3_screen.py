"""Figure 3, Panel a: All-5-model AlphaFold 3 ipTM & minPAE specificity screen across 30 jobs."""
import json
import numpy as np
from style import FIG_DATA, PAL


def draw(fig):
    ax = fig.add_subplot(111)
    d = json.loads((FIG_DATA / "fig_datasets.json").read_text())
    rows = d["af3_bench"]["batch3_verified"]

    col_map = {
        "fam174a": PAL["fam174a"],
        "patch1": PAL["patch1"],
        "ko": PAL["brugada"],
        "ctrl": PAL["ctrl"],
    }

    y = np.arange(len(rows))[::-1]
    rng = np.random.default_rng(19)
    ax.axvline(0.50, ls=":", lw=0.75, color=PAL["muted"], zorder=0)

    for yi, r in zip(y, rows):
        vals = np.array(r["iptm"])
        mean = vals.mean()
        col = col_map[r["cat"]]
        ax.barh(yi, mean, height=0.60, color=col, alpha=0.84, zorder=2)
        ax.scatter(vals, yi + rng.uniform(-0.13, 0.13, len(vals)),
                   s=8, color=PAL["ink"], alpha=0.72, zorder=4)
        txt = f"{mean:.2f} ({r['min_pae']:.1f} Å)"
        hi = r["cat"] in ("fam174a", "patch1", "ko")
        ax.text(max(mean, vals.max()) + 0.02, yi, txt, va="center", ha="left",
                fontsize=5.0, fontweight="bold" if hi else "normal",
                color=PAL["brugada"] if r["cat"] == "ko" else (PAL["ink"] if hi else PAL["muted"]))

    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in rows], fontsize=5.3)
    ax.set_xlim(0, 1.06)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Interface pTM (5 diffusion models; min PAE in Å)", fontsize=6.0)
    ax.set_title("AF3 interactome specificity & controls", fontsize=6.6, fontweight="bold", pad=4)
