"""Figure 4, Panel b: 5-model AF3 inter-atomic bond distances (WT vs R539Q and WT vs E393K)."""
import numpy as np
from style import DATA_DIR, PAL
from panels.struct3d import parse_cif


def _min_d(ch, r1, a1s, r2, a2s):
    best = 99.0
    for a1 in a1s:
        if a1 in ch[r1]["atoms"]:
            for a2 in a2s:
                if a2 in ch[r2]["atoms"]:
                    d = float(np.linalg.norm(ch[r1]["atoms"][a1] - ch[r2]["atoms"][a2]))
                    if d < best:
                        best = d
    return best


def draw(fig):
    ax = fig.add_subplot(111)
    af3_1 = DATA_DIR / "af3_models/folds_2026_11_27_10_10"
    wt_m = [parse_cif(af3_1 / f"13_tmem168_wt_monomer_af3/fold_13_tmem168_wt_monomer_af3_model_{m}.cif")["A"] for m in range(5)]
    rq_m = [parse_cif(af3_1 / f"14_tmem168_r539q_monomer/fold_14_tmem168_r539q_monomer_model_{m}.cif")["A"] for m in range(5)]
    ek_m = [parse_cif(af3_1 / f"17_tmem168_e393k_monomer/fold_17_tmem168_e393k_monomer_model_{m}.cif")["A"] for m in range(5)]

    pairs = [
        ("539–T688\n(C-clasp)",
         [_min_d(m, 539, ["NE", "NH1", "NH2"], 688, ["O", "OG1"]) for m in wt_m],
         [_min_d(m, 539, ["OE1", "NE2"], 688, ["O", "OG1"]) for m in rq_m],
         "R539Q"),
        ("539–T497\n(β3 strand)",
         [_min_d(m, 539, ["NE", "NH1", "NH2"], 497, ["OG1", "O"]) for m in wt_m],
         [_min_d(m, 539, ["OE1", "NE2"], 497, ["OG1", "O"]) for m in rq_m],
         "R539Q"),
        ("393–H309\n(TM10–12)",
         [_min_d(m, 393, ["OE1", "OE2"], 309, ["ND1", "NE2"]) for m in wt_m],
         [_min_d(m, 393, ["NZ"], 309, ["ND1", "NE2"]) for m in ek_m],
         "E393K"),
    ]

    ax.axhline(3.2, color=PAL["muted"], lw=0.7, ls="--", zorder=0)
    ax.text(2.58, 3.25, "H-bond\nlimit", fontsize=5.0, color=PAL["muted"], ha="right", va="bottom")

    x = np.arange(len(pairs))
    w = 0.31
    rng = np.random.default_rng(11)

    for i, (lbl, v_wt, v_mut, mtag) in enumerate(pairs):
        m_wt, m_mut = np.mean(v_wt), np.mean(v_mut)
        ax.bar(i - w / 2, m_wt, width=w, color=PAL["clancd"], alpha=0.82, zorder=2, label="WT" if i == 0 else None)
        ax.bar(i + w / 2, m_mut, width=w, color=PAL["brugada"], alpha=0.85, zorder=2, label="Mutant (R539Q / E393K)" if i == 0 else None)
        ax.scatter(i - w / 2 + rng.uniform(-0.06, 0.06, 5), v_wt, s=11, color=PAL["ink"], alpha=0.8, zorder=4)
        ax.scatter(i + w / 2 + rng.uniform(-0.06, 0.06, 5), v_mut, s=11, color=PAL["ink"], alpha=0.8, zorder=4)

        delta = m_mut - m_wt
        sign = "+" if delta >= 0 else ""
        top_y = max(max(v_wt), max(v_mut)) + 0.16
        ax.text(i, top_y, f"{sign}{delta:.2f} Å ({mtag})", ha="center", va="bottom",
                fontsize=5.2, fontweight="bold" if abs(delta) >= 0.4 else "normal",
                color=PAL["brugada"] if delta >= 0.4 else PAL["muted"])

    ax.set_xticks(x)
    ax.set_xticklabels([p[0] for p in pairs], fontsize=5.7)
    ax.set_xlim(-0.55, 2.65)
    ax.set_ylim(2.0, 5.25)
    ax.set_ylabel("Heavy-atom distance (Å, 5 AF3 models)", fontsize=6.0)
    ax.legend(loc="upper left", frameon=False, fontsize=5.2, handlelength=1.1)
    ax.set_title("Local H-bond rupture in matched AF3 monomers", fontsize=6.5, fontweight="bold", pad=4)
