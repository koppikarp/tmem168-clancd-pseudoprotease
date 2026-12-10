#!/usr/bin/env python3
"""
Generate 3 simple, high-impact 16:9 Twitter figures for the TMEM168 preprint
from verified JSON datasets under data/.
Follows Okabe-Ito + Deep Red palette, pure white background, crisp black Helvetica + CM math.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
DATA_DIR = REPO / "data"
OUT_DIR = REPO / "twitter"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PAL = {
    "blue": "#0072B2",
    "blue_lt": "#EDF5FA",
    "green": "#009E73",
    "green_lt": "#E7F6F2",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "red": "#A50F15",
    "red_lt": "#F8ECEC",
    "gray": "#AEB8C0",
    "ink": "#000000",
    "white": "#FFFFFF",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial"],
    "font.monospace": ["Menlo", "Courier"],
    "mathtext.fontset": "cm",
    "text.color": "#000000",
    "axes.labelcolor": "#000000",
    "xtick.color": "#000000",
    "ytick.color": "#000000",
    "axes.edgecolor": "#000000",
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
})


def _despine(ax, left=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)


def make_fig1():
    fd = json.loads((DATA_DIR / "fig_datasets.json").read_text())
    pi = fd["positive_inside"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.1, 1.0], "wspace": 0.34})
    fig.suptitle("TMEM168 is a 650-Myr cytosolic Clan CD pseudoprotease (not ER lumenal)",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: Evolutionary conservation across 732 metazoan orthologs
    _despine(ax1)
    sites = [
        ("E547 catalytic\n(Cys retained)", 0.0, "0/732 Cys", PAL["red"]),
        ("H505\npseudo-dyad", 91.9, "673/732", PAL["blue"]),
        ("T497\nβ3 partner", 97.7, "715/732", PAL["blue"]),
        ("T688\nC-clasp", 98.8, "723/732", PAL["orange"]),
        ("D545\ncore", 100.0, "732/732", PAL["blue"]),
        ("R539\nBrugada", 100.0, "732/732", PAL["red"]),
    ]
    y = np.arange(len(sites))
    vals = [s[1] for s in sites]
    cols = [s[3] for s in sites]
    ax1.barh(y, vals, 0.56, color=cols, edgecolor=PAL["ink"], lw=0.75)
    for i, (_, val, cnt, _) in enumerate(sites):
        tx = max(val, 2.0) + 2.5
        ax1.text(tx, i, f"{val:.1f}% ({cnt})" if val > 0 else "0.0% (0/732 Cys!)",
                 va="center", ha="left", fontsize=9.0, fontweight="bold" if i in (0, 5) else "normal",
                 color=PAL["red"] if i in (0, 5) else PAL["ink"])
    ax1.set_yticks(y)
    ax1.set_yticklabels([s[0] for s in sites], fontsize=9.0, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 148)
    ax1.set_xlabel("Conservation across 732 animal species (%)", fontsize=10.2)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title("Catalytic Cys lost pre-Metazoa; R539 invariant", fontsize=10.8, fontweight="bold", pad=10)
    # Place top-right right above the 0% E547 empty space (zero bar overlap)
    ax1.text(0.98, 0.96,
             "Foldseek Clan CD: Prob 0.984–1.000\nESMFold vs. Legumain (4AWB): 0.75 Å",
             transform=ax1.transAxes, ha="right", va="top", fontsize=8.5, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.38", fc=PAL["white"], ec=PAL["ink"], lw=0.85))

    # Panel B: Positive-inside net charge across 732 species (lumen vs cytosol)
    _despine(ax2)
    lumen = float(np.mean(pi["lumenal_negZ"]))
    cyto12 = float(np.mean(pi["cyto_12TM_posZ"]))
    cyto_all = float(np.mean(pi["cyto_12TM_plus_anchor"]))
    lumen_sd = float(np.std(pi["lumenal_negZ"], ddof=1))
    c12_sd = float(np.std(pi["cyto_12TM_posZ"], ddof=1))
    call_sd = float(np.std(pi["cyto_12TM_plus_anchor"], ddof=1))

    bars = [
        ("−Z loops\n(Lumenal)", lumen, lumen_sd, PAL["gray"]),
        ("+Z 12-TM\nloops", cyto12, c12_sd, PAL["blue"]),
        ("+Z 12-TM\n+ anchor", cyto_all, call_sd, PAL["orange"]),
    ]
    x = np.arange(len(bars))
    ax2.axhline(0, color=PAL["ink"], lw=0.9)
    ax2.bar(x, [b[1] for b in bars], 0.54, yerr=[b[2] for b in bars], capsize=4,
            color=[b[3] for b in bars], edgecolor=PAL["ink"], lw=0.8,
            error_kw=dict(lw=1.0, ecolor=PAL["ink"]))
    for i, (_, m, s, _) in enumerate(bars):
        if m >= 0:
            ax2.text(i, m + s + 0.65, f"+{m:.2f}", ha="center", va="bottom", fontsize=10.5, fontweight="bold")
        else:
            ax2.text(i, m - s - 0.65, f"{m:.2f}", ha="center", va="top", fontsize=10.5, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([b[0] for b in bars], fontsize=9.5, fontweight="bold")
    ax2.set_ylim(-6.0, 22.5)
    ax2.set_ylabel(r"Mean net charge ($\mathrm{K+R-D-E}$)", fontsize=10.2)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title("732/732 species place Clan CD in Cytosol", fontsize=10.8, fontweight="bold", pad=10)
    ax2.text(0.03, 0.96,
             r"• Fixes 11-TM $\rightarrow$ 12-TM (+TM4 & TM5)" "\n"
             "• Polybasic loop (+6.55) returns clasp\n"
             "• Zero disulfides; R539 meets CRYAB",
             transform=ax2.transAxes, ha="left", va="top", fontsize=8.5, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.38", fc=PAL["white"], ec=PAL["ink"], lw=0.85))

    fig.subplots_adjust(left=0.14, right=0.97, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig1_fold_and_topology.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


def make_fig2():
    md = json.loads((DATA_DIR / "orthogonal/tmem168_biowulf_md_summary.json").read_text())
    reps = md["replicates"]
    by_var = {}
    for r in reps:
        by_var.setdefault(r["variant"], []).append(r)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.28})
    fig.suptitle(r"3.0 $\mu$s explicit-solvent MD: R539Q unlatches the C-clasp & loosens the core",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: 0-250 ns smoothed distance traces (mean +- SD across 3 reps)
    _despine(ax1)
    ax1.axvline(50, color=PAL["gray"], ls=":", lw=1.1)
    ax1.axhline(3.5, color=PAL["ink"], ls="--", lw=1.0, label=r"H-bond cutoff ($3.5\,\mathrm{\AA}$)")
    specs = [
        ("P582L", f"P582L benign ({md['summary']['P582L']['hb_539_T688_eq_pct_mean']:.0f}%)", PAL["green"]),
        ("WT", f"WT ({md['summary']['WT']['hb_539_T688_eq_pct_mean']:.0f}%)", PAL["blue"]),
        ("T497M", f"T497M β3-arm ({md['summary']['T497M']['hb_539_T688_eq_pct_mean']:.0f}%)", PAL["purple"]),
        ("R539Q", f"R539Q Brugada ({md['summary']['R539Q']['hb_539_T688_eq_pct_mean']:.0f}%)", PAL["red"]),
    ]
    xs = np.arange(1, 501) * 0.5
    win = 7
    kernel = np.ones(win) / win
    for k, lbl, col in specs:
        arr = np.array([r["d_539_T688_trace_0p5ns"] for r in by_var[k]], dtype=float)
        m = arr.mean(axis=0)
        s = arr.std(axis=0, ddof=1)
        ms = np.convolve(m, kernel, mode="same")
        ss = np.convolve(s, kernel, mode="same")
        sl = slice(3, -3)
        ax1.fill_between(xs[sl], ms[sl] - ss[sl], ms[sl] + ss[sl], color=col, alpha=0.14, edgecolor="none")
        ax1.plot(xs[sl], ms[sl], color=col, lw=1.8, label=lbl)

    ax1.text(54, 2.22, "Eq. window (50–250 ns)", fontsize=8.8, color=PAL["ink"], va="bottom")
    ax1.set_xlim(0, 250)
    ax1.set_ylim(2.0, 7.6)
    ax1.set_xlabel("Simulation time (ns)", fontsize=10.2)
    ax1.set_ylabel(r"539–Thr688.O clasp distance ($\mathrm{\AA}$)", fontsize=10.2)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title(r"C-clasp H-bond collapse (Welch $P = 0.020$)", fontsize=11.0, fontweight="bold", pad=10)
    ax1.legend(loc="upper left", frameon=False, fontsize=8.4, handlelength=1.4)

    # Panel B: Core RMSD bars + individual replicate dots
    _despine(ax2)
    order = [
        ("WT", "WT", PAL["blue"]),
        ("P582L", "P582L\nbenign", PAL["gray"]),
        ("T497M", "T497M\nβ3", PAL["purple"]),
        ("R539Q", "R539Q\nBrugada", PAL["red"]),
    ]
    x = np.arange(len(order))
    means = [float(np.mean([r["core_rmsd_eq_mean"] for r in by_var[k]])) for k, _, _ in order]
    sds = [float(np.std([r["core_rmsd_eq_mean"] for r in by_var[k]], ddof=1)) for k, _, _ in order]
    cols = [c for _, _, c in order]
    ax2.bar(x, means, 0.56, yerr=sds, capsize=3.5, color=cols, edgecolor=PAL["ink"], lw=0.8,
            error_kw=dict(lw=1.0, ecolor=PAL["ink"]))
    for i, (k, _, _) in enumerate(order):
        vals = [r["core_rmsd_eq_mean"] for r in by_var[k]]
        ax2.scatter([i - 0.10, i, i + 0.10], vals, s=26, color=PAL["ink"], zorder=5)
        top_v = max(max(vals), means[i] + sds[i]) + 0.10
        ax2.text(i, top_v, f"{means[i]:.2f} Å", ha="center", va="bottom",
                 fontsize=9.4, fontweight="bold" if k == "R539Q" else "normal",
                 color=PAL["red"] if k == "R539Q" else PAL["ink"])

    # Put bracket cleanly below the top-left callout box (ylim 0..5.55)
    ax2.plot([0, 0, 3, 3], [4.02, 4.14, 4.14, 4.02], color=PAL["ink"], lw=1.0)
    ax2.text(1.5, 4.20, r"+1.07 Å drift ($P = 0.0048$)", ha="center", va="bottom", fontsize=9.2, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([l for _, l, _ in order], fontsize=9.2, fontweight="bold")
    ax2.set_ylim(0, 5.55)
    ax2.set_ylabel(r"Clan CD core RMSD ($\mathrm{\AA}$, 50–250 ns)", fontsize=10.2)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title("Global Clan CD fold destabilization", fontsize=11.0, fontweight="bold", pad=10)
    ax2.text(0.03, 0.97, "T497M cuts β3 arm (1.7%) only;\nclasp (73%) & core stay tight",
             transform=ax2.transAxes, ha="left", va="top", fontsize=8.4, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["ink"], lw=0.85))

    fig.subplots_adjust(left=0.07, right=0.97, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig2_md_clasp_and_core.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


def make_fig3():
    fd = json.loads((DATA_DIR / "fig_datasets.json").read_text())
    cv_pts = fd["clinvar_mapped"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.0, 1.15], "wspace": 0.30})
    fig.suptitle("Conserved FAM174A partner assembly & prioritized ClinVar variants",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: AF3 ipTM partner screen
    _despine(ax1)
    partners = [
        ("Frog TMEM168–FAM174A", 0.68, PAL["green"]),
        ("Human TMEM168–FAM174A", 0.62, PAL["green"]),
        ("Patch 1 homodimer (WT)", 0.54, PAL["orange"]),
        ("FAM174C (paralog ctrl)", 0.20, PAL["gray"]),
        ("CRYAB (WT folded ctrl)", 0.18, PAL["gray"]),
        ("FAM174B (paralog ctrl)", 0.17, PAL["gray"]),
        ("Patch 1 D466A/S468A (KO)", 0.09, PAL["red"]),
    ]
    y = np.arange(len(partners))
    vals = [p[1] for p in partners]
    cols = [p[2] for p in partners]
    ax1.barh(y, vals, 0.58, color=cols, edgecolor=PAL["ink"], lw=0.75)
    for i, (_, v, _) in enumerate(partners):
        ax1.text(v + 0.02, i, f"{v:.2f}", va="center", ha="left", fontsize=9.2, fontweight="bold")
    ax1.set_yticks(y)
    ax1.set_yticklabels([p[0] for p in partners], fontsize=8.8, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 0.90)
    ax1.set_xlabel("AlphaFold 3 interface confidence (ipTM)", fontsize=10.2)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title("Specific FAM174A cradle & Patch 1 dimer", fontsize=10.8, fontweight="bold", pad=10)
    ax1.text(0.98, 0.04,
             "• Frog–Human interface: 0.39 Å RMSD\n• Top GTEx co-expr: r = +0.363\n• Most missense-depleted 3D pocket\n  in gnomAD v4 (P = 0.027)",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.2, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["ink"], lw=0.85))

    # Panel B: ClinVar 88 missense landscape (schema: [pos, cv_id, hgvsp, sig, rev, cond, ac, cons, ...])
    _despine(ax2)
    xs_all, ys_all = [], []
    prio_names = {"p.Gly504Arg", "p.Glu393Lys", "p.Ser503Gly", "p.Asp576Val", "p.His628Tyr", "p.His505Asn"}
    v_pts = []
    rx, ry = None, None
    for pt in cv_pts:
        pos, hgvsp, ac, cons = int(pt[0]), pt[2], int(pt[6]), float(pt[7])
        x = np.log10(1.0 + ac)
        if hgvsp == "p.Arg539Gln" or pos == 539:
            rx, ry = x, cons
        elif ac == 0 and hgvsp in prio_names:
            v_pts.append((hgvsp, cons))
        else:
            xs_all.append(x)
            ys_all.append(cons)

    ax2.scatter(xs_all, ys_all, s=28, color=PAL["gray"], alpha=0.68, edgecolor=PAL["ink"], lw=0.35, zorder=2)

    ax2.scatter([rx], [ry], s=140, marker="D", color=PAL["red"], edgecolor=PAL["ink"], lw=1.1, zorder=6)
    ax2.annotate("p.Arg539Gln\n(Familial Brugada)", xy=(rx, ry), xytext=(rx + 0.55, ry - 0.01),
                 fontsize=9.0, fontweight="bold", color=PAL["red"], va="center",
                 arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=1.1),
                 bbox=dict(boxstyle="square,pad=0.2", fc=PAL["white"], ec="none", alpha=0.95), zorder=7)

    for _, cons in v_pts:
        ax2.scatter([0.0], [cons], s=68, color=PAL["red"], edgecolor=PAL["ink"], lw=0.8, zorder=5)

    ax2.annotate("6 zero-gnomAD VUSs\n(G504R, E393K, S503G,\nD576V, H628Y, H505N)",
                 xy=(0.05, 0.96), xytext=(1.65, 0.73),
                 fontsize=8.3, fontweight="bold", color=PAL["ink"],
                 arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=1.0),
                 bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["red"], lw=0.85), zorder=7)

    ax2.set_xticks([0, 1, 2, 3])
    ax2.set_xticklabels(["0", "9", "99", "999"], fontsize=9.2)
    ax2.set_xlim(-0.22, 3.65)
    ax2.set_ylim(0.18, 1.07)
    ax2.set_xlabel("gnomAD v4 allele count (AC)", fontsize=10.2)
    ax2.set_ylabel("650-Myr clade conservation", fontsize=10.2)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title("ClinVar missense landscape (n = 88)", fontsize=10.8, fontweight="bold", pad=10)
    ax2.text(0.98, 0.04, r"REVEL: $0.66$ vs $0.10$ ($P = 1.55 \times 10^{-4}$)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.8, fontweight="bold", color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.28", fc=PAL["white"], ec="none", alpha=0.9))

    fig.subplots_adjust(left=0.22, right=0.97, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig3_fam174a_and_clinvar.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
