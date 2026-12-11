"""Figure 3, Panel a: All-5-model AlphaFold 3 ipTM & minPAE specificity screen across all 24 multi-chain jobs."""
import json
import numpy as np
from style import DATA_DIR, PAL


def _load_job_metrics():
    """Load exact 5-model ipTM arrays and minimum inter-chain PAE across all 24 multi-chain AF3 jobs."""
    specs = [
        ("29_xenopus_tropicalis_tmem168_12tm_fam174a_tm", "Xenopus 12-TM + FAM174A TM", "fam174a"),
        ("28_tmem168_12tm_fam174a_tm_trimmed", "Human 12-TM + FAM174A TM", "fam174a"),
        ("01_tmem168_homodimer", "TMEM168 homodimer (full)", "patch1"),
        ("30_tmem168_2x_fam174a_tm_2x_tetramer", "2:2 Tetramer (global ipTM)", "fam174a"),
        ("02_tmem168_fam174a_mature", "FAM174A mature (WT)", "fam174a"),
        ("20_tmem168_r539q_fam174a_mature", "FAM174A mature (R539Q)", "fam174a"),
        ("25_tmem168_clancd_415_697_homodimer", "Clan CD (415–697) dimer", "patch1"),
        ("08_tmem168_atp2b2", "ATP2B2 (PMCA2)", "ctrl"),
        ("07_tmem168_sars2_orf7a_mature", "SARS-CoV-2 ORF7a", "ctrl"),
        ("09_tmem168_scn5a_full", "SCN5A (Nav1.5)", "ctrl"),
        ("22_tmem168_nedd4l", "NEDD4L", "ctrl"),
        ("05_tmem168_neto2_mature", "NETO2", "ctrl"),
        ("10_tmem168_wt_cryab", "CRYAB (WT)", "ctrl"),
        ("21_tmem168_trim67", "TRIM67", "ctrl"),
        ("23_tmem168_crkl", "CRKL", "ctrl"),
        ("11_tmem168_r539q_cryab", "CRYAB (R539Q)", "ctrl"),
        ("24_tmem168_pigt_mature", "PIGT mature", "ctrl"),
        ("19_tmem168_fam174c_mature", "FAM174C (paralog)", "ctrl"),
        ("03_tmem168_fam174b_mature", "FAM174B (paralog)", "ctrl"),
        ("04_tmem168_pigp", "PIGP", "ctrl"),
        ("12_tmem168_spp1_osteopontin_mature", "SPP1 (Osteopontin)", "ctrl"),
        ("06_tmem168_ttmp", "TTMP", "ctrl"),
        ("26_cnidaria_tmem168_clancd_homodimer", "Cnidaria Clan CD dimer", "ctrl"),
        ("27_tmem168_clancd_d466a_s468a_homodimer", "Clan CD D466A/S468A (KO)", "ko"),
    ]
    af3_root = DATA_DIR / "af3_models"
    dir_map = {p.name: p for p in af3_root.rglob("*") if p.is_dir()}
    rows = []
    for folder, label, cat in specs:
        jdir = dir_map[folder]
        iptms = []
        min_pae = None
        for k in range(5):
            matches = list(jdir.glob(f"*summary_confidences_{k}.json"))
            d = json.loads(matches[0].read_text())
            iptms.append(float(d["iptm"]))
            if k == 0:
                m = d["chain_pair_pae_min"]
                offdiag = [m[i][j] for i in range(len(m)) for j in range(len(m)) if i != j]
                min_pae = float(min(offdiag))
        rows.append({"name": label, "iptm": iptms, "min_pae": min_pae, "cat": cat})
    rows.sort(key=lambda r: (np.mean(r["iptm"]), -r["min_pae"]), reverse=True)
    return rows


def draw(fig):
    ax = fig.add_subplot(111)
    rows = _load_job_metrics()

    col_map = {
        "fam174a": PAL["fam174a"],
        "patch1": PAL["patch1"],
        "ko": PAL["brugada"],
        "ctrl": PAL["ctrl"],
    }

    y = np.arange(len(rows))[::-1]
    rng = np.random.default_rng(19)
    ax.axvline(0.50, ls=":", lw=0.75, color=PAL["rule"], zorder=0)

    for yi, r in zip(y, rows):
        vals = np.array(r["iptm"])
        mean = vals.mean()
        col = col_map[r["cat"]]
        ax.barh(yi, mean, height=0.64, color=col, alpha=0.84, zorder=2)
        ax.scatter(vals, yi + rng.uniform(-0.14, 0.14, len(vals)),
                   s=6.0, color=PAL["ink"], alpha=0.72, zorder=4)
        txt = f"{mean:.2f} ({r['min_pae']:.1f} Å)"
        hi = r["cat"] in ("fam174a", "patch1", "ko")
        ax.text(max(mean, vals.max()) + 0.02, yi, txt, va="center", ha="left",
                fontsize=5.0, fontweight="bold" if hi else "normal",
                color=PAL["brugada"] if r["cat"] == "ko" else PAL["ink"])

    ax.set_yticks(y)
    ax.set_yticklabels([r["name"] for r in rows], fontsize=5.0)
    ax.set_xlim(0, 1.06)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Interface pTM (5 diffusion models; min PAE in Å)", fontsize=6.0)
    ax.set_title("All 24 multi-chain AF3 jobs (5-model mean)", fontsize=6.6, fontweight="bold", pad=4)
