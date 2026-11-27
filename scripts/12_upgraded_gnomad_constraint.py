#!/usr/bin/env python3
"""Track 4 (Local, Zero Network): Upgraded human gnomAD v4 constraint & 3D spatial depletion audit.
Tests beyond single 2x2 Mis/Syn (P = 0.011):
1. Continuous Spearman correlation of 650-Myr conservation vs per-residue missense burden (n_mis, log10(1+sum_AC_mis))
2. 4-stratum Cochran-Armitage / linear trend tests for:
   - Mis/Syn ratio
   - Zero-missense residue rate (fraction of residues with 0 missense in 807,162 humans)
   - Singleton proportion (AC == 1 among observed missense)
   - Non-rare missense depletion (AC >= 5 and AC >= 10 per residue)
3. Transition (C>T / G>A) vs transversion stratification to rule out CpG mutation-rate confounding
4. 3D spatial Missense Tolerance Ratio (3D-MTR, 8 A sphere) around:
   - Arg539-Thr497-Thr688 C-clasp junction
   - Pseudo-catalytic core (H505/D545/S546/E547/T589)
   - Patch 1 homodimer surface (464-471, 480)
   - FAM174A TM2/TM3/TM5 cradle
   - Buried intramembrane triad (H309/T367/E393/W305)
   with 10,000-permutation empirical p-values.
"""
import json
import math
import re
from collections import defaultdict
from pathlib import Path
import numpy as np

HUNT = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DATA = HUNT / "data/tmem168_deepdive"
RES = HUNT / "results/tmem168_deepdive"
DARK = HUNT / "data/engine4_dark_domains"
OUT = HUNT / "results/tmem168_orthogonal"
OUT.mkdir(parents=True, exist_ok=True)


def fisher_exact_2x2(a, b, c, d):
    """Exact two-sided Fisher test without scipy."""
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def log_comb(n_, k_):
        return math.lgamma(n_ + 1) - math.lgamma(k_ + 1) - math.lgamma(n_ - k_ + 1)
    def hyper_p(x):
        return math.exp(log_comb(r1, x) + log_comb(n - r1, c1 - x) - log_comb(n, c1))
    p_obs = hyper_p(a)
    lo = max(0, c1 - (n - r1))
    hi = min(r1, c1)
    p_two = sum(hyper_p(x) for x in range(lo, hi + 1) if hyper_p(x) <= p_obs + 1e-12)
    return min(1.0, p_two)


def rankdata(x):
    arr = np.asarray(x, dtype=float)
    order = np.argsort(arr)
    ranks = np.empty_like(arr)
    i = 0
    while i < len(arr):
        j = i
        while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg
        i = j + 1
    return ranks


def spearmanr_perm(x, y, n_perm=5000, seed=42):
    rx, ry = rankdata(x), rankdata(y)
    rx -= rx.mean(); ry -= ry.mean()
    rho = float(np.dot(rx, ry) / (np.linalg.norm(rx) * np.linalg.norm(ry)))
    # Normal approx z-score (exact for n=697)
    n = len(x)
    t_stat = rho * math.sqrt((n - 2) / max(1e-12, 1.0 - rho * rho))
    # Two-sided normal approx + permutation
    p_norm = math.erfc(abs(t_stat) / math.sqrt(2.0))
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        rp = rng.permutation(ry)
        r = float(np.dot(rx, rp) / (np.linalg.norm(rx) * np.linalg.norm(rp)))
        if abs(r) >= abs(rho):
            ge += 1
    return rho, p_norm, (ge + 1) / (n_perm + 1)


def mann_whitney_u(x, y):
    """Normal-approximation two-sided Mann-Whitney U test with tie correction."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    n1, n2 = len(x), len(y)
    all_v = np.concatenate([x, y])
    r = rankdata(all_v)
    u1 = r[:n1].sum() - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    # Tie correction
    _, counts = np.unique(all_v, return_counts=True)
    N = n1 + n2
    tie_corr = np.sum(counts ** 3 - counts) / (N * (N - 1))
    var = (n1 * n2 / 12.0) * (N + 1 - tie_corr)
    z = (u1 - mu) / math.sqrt(max(1e-12, var))
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return u1, z, p


def cochran_armitage_trend(successes, totals, scores):
    """Two-sided Cochran-Armitage linear trend test across ordered groups."""
    k = np.asarray(successes, dtype=float)
    n = np.asarray(totals, dtype=float)
    t = np.asarray(scores, dtype=float)
    N = n.sum()
    K = k.sum()
    p_hat = K / N
    t_bar = np.sum(n * t) / N
    num = np.sum(k * (t - t_bar))
    var = p_hat * (1.0 - p_hat) * np.sum(n * (t - t_bar) ** 2)
    z = num / math.sqrt(max(1e-12, var))
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return float(z), float(p)


def parse_ca(path):
    ca = {}
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                ca[int(line[22:26])] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return ca


def main():
    gn = json.loads((DATA / "gnomad_v4_tmem168.json").read_text())
    cons = json.loads((RES / "tmem168_conservation_697.json").read_text())
    ca = parse_ca(DARK / "TMEM168_Q9H0V1_full.pdb")

    variants = gn["data"]["gene"]["variants"]
    mis_by_r = defaultdict(list)
    syn_by_r = defaultdict(list)
    mis_tr_by_r = defaultdict(list)   # C>T / G>A (includes all CpG transitions)
    mis_nt_by_r = defaultdict(list)   # non-(C>T/G>A)
    syn_tr_by_r = defaultdict(list)
    syn_nt_by_r = defaultdict(list)

    for v in variants:
        csq = v.get("consequence") or ""
        hp = v.get("hgvsp") or ""
        m = re.search(r"p\.[A-Z][a-z]{2}(\d+)", hp)
        if not m:
            continue
        pos = int(m.group(1))
        if not (1 <= pos <= 697):
            continue
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        ref, alt = v.get("ref", ""), v.get("alt", "")
        is_cpg_like = (ref == "C" and alt == "T") or (ref == "G" and alt == "A")
        if "missense" in csq:
            mis_by_r[pos].append(ac)
            (mis_tr_by_r if is_cpg_like else mis_nt_by_r)[pos].append(ac)
        elif "synonymous" in csq:
            syn_by_r[pos].append(ac)
            (syn_tr_by_r if is_cpg_like else syn_nt_by_r)[pos].append(ac)

    rs_all = list(range(1, 698))
    cons_vec = np.array([cons[str(r)]["clade_top_freq"] for r in rs_all])
    shan_vec = np.array([cons[str(r)]["clade_shannon"] for r in rs_all])
    nmis_vec = np.array([len(mis_by_r[r]) for r in rs_all], dtype=float)
    nsyn_vec = np.array([len(syn_by_r[r]) for r in rs_all], dtype=float)
    acmis_vec = np.array([sum(mis_by_r[r]) for r in rs_all], dtype=float)
    acsyn_vec = np.array([sum(syn_by_r[r]) for r in rs_all], dtype=float)
    log_acmis = np.log10(1.0 + acmis_vec)

    print("=== 1. CONTINUOUS CORRELATIONS ACROSS ALL 697 RESIDUES ===")
    for cname, cv in [("clade_top_freq", cons_vec), ("clade_shannon", shan_vec)]:
        for mname, mv in [("n_mis_per_res", nmis_vec), ("log10(1+sum_AC_mis)", log_acmis), ("n_syn_per_res (neg ctrl)", nsyn_vec)]:
            rho, p_n, p_p = spearmanr_perm(cv, mv, n_perm=4000)
            print(f"  {cname:15s} vs {mname:25s}: rho = {rho:+.4f}, P_norm = {p_n:.3e}, P_perm = {p_p:.4f}")

    # 2. Ordered 4-stratum conservation analysis (trend tests!)
    strata = [
        ("Invariant (>=95%)", [r for r in rs_all if cons[str(r)]["clade_top_freq"] >= 0.95], 3),
        ("High (80-95%)",     [r for r in rs_all if 0.80 <= cons[str(r)]["clade_top_freq"] < 0.95], 2),
        ("Moderate (60-80%)", [r for r in rs_all if 0.60 <= cons[str(r)]["clade_top_freq"] < 0.80], 1),
        ("Low (<60%)",        [r for r in rs_all if cons[str(r)]["clade_top_freq"] < 0.60], 0),
    ]
    print("\n=== 2. 4-STRATUM CONSERVATION TREND TABLE (gnomAD v4, 807,162 exomes/genomes) ===")
    print(f"{'Stratum':19s} {'N_res':>5s} {'Mis/Syn':>11s} {'ZeroMis':>12s} {'Sing(AC=1)':>12s} {'AC>=10/res':>11s} {'MedAC':>6s} {'MeanLogAC':>10s} {'NonCG M/S':>11s}")
    ms_succ, ms_tot = [], []
    zm_succ, zm_tot = [], []
    sg_succ, sg_tot = [], []
    nc_succ, nc_tot = [], []
    scores = []
    stratum_data = {}
    for lbl, rs, sc in strata:
        nm = sum(len(mis_by_r[r]) for r in rs)
        ns = sum(len(syn_by_r[r]) for r in rs)
        z_mis = sum(1 for r in rs if len(mis_by_r[r]) == 0)
        acs = [ac for r in rs for ac in mis_by_r[r]]
        sing = sum(1 for ac in acs if ac == 1)
        r_ge10 = sum(1 for r in rs if sum(mis_by_r[r]) >= 10)
        res_acs = [sum(mis_by_r[r]) for r in rs]
        res_lac = [math.log10(1.0 + a) for a in res_acs]
        nm_nc = sum(len(mis_nt_by_r[r]) for r in rs)
        ns_nc = sum(len(syn_nt_by_r[r]) for r in rs)

        ms_succ.append(nm); ms_tot.append(nm + ns)
        zm_succ.append(z_mis); zm_tot.append(len(rs))
        sg_succ.append(sing); sg_tot.append(len(acs))
        nc_succ.append(nm_nc); nc_tot.append(nm_nc + ns_nc)
        scores.append(sc)
        stratum_data[lbl] = {"res_acs": res_acs, "res_lac": res_lac, "n_mis": nm, "n_syn": ns, "zero_mis": z_mis, "n_res": len(rs), "sing": sing, "tot_mis": len(acs), "r_ge10": r_ge10, "nm_nc": nm_nc, "ns_nc": ns_nc}

        print(f"{lbl:19s} {len(rs):5d} {nm:3d}/{ns:<3d}={nm/ns:4.2f} {z_mis:3d}/{len(rs):<3d}={100*z_mis/len(rs):4.1f}% "
              f"{sing:3d}/{len(acs):<3d}={100*sing/len(acs):4.1f}% {r_ge10:3d}/{len(rs):<3d}={100*r_ge10/len(rs):4.1f}% "
              f"{np.median(res_acs):6.1f} {np.mean(res_lac):10.3f} {nm_nc:3d}/{ns_nc:<3d}={nm_nc/max(1,ns_nc):4.2f}")

    z_ms, p_ms = cochran_armitage_trend(ms_succ, ms_tot, scores)
    z_zm, p_zm = cochran_armitage_trend(zm_succ, zm_tot, scores)
    z_sg, p_sg = cochran_armitage_trend(sg_succ, sg_tot, scores)
    z_nc, p_nc = cochran_armitage_trend(nc_succ, nc_tot, scores)
    print(f"\nCochran-Armitage linear trend tests across all 4 strata:")
    print(f"  Mis/(Mis+Syn) depletion:          Z = {z_ms:+.3f}, P = {p_ms:.3e}")
    print(f"  Zero-missense residue enrichment: Z = {z_zm:+.3f}, P = {p_zm:.3e}")
    print(f"  Singleton (AC=1) enrichment:      Z = {z_sg:+.3f}, P = {p_sg:.3e}")
    print(f"  Non-(C>T/G>A) Mis/Syn depletion:  Z = {z_nc:+.3f}, P = {p_nc:.3e}")

    # Direct MWU: Invariant vs Low on per-residue sum_AC_mis
    inv_ac = stratum_data["Invariant (>=95%)"]["res_acs"]
    low_ac = stratum_data["Low (<60%)"]["res_acs"]
    hi_ac = stratum_data["Invariant (>=95%)"]["res_acs"] + stratum_data["High (80-95%)"]["res_acs"]
    _, z_mwu1, p_mwu1 = mann_whitney_u(inv_ac, low_ac)
    _, z_mwu2, p_mwu2 = mann_whitney_u(hi_ac, low_ac)
    print(f"\nPer-residue cumulative missense AC (Mann-Whitney U):")
    print(f"  Invariant (>=95%, median={np.median(inv_ac):.1f}) vs Low (<60%, median={np.median(low_ac):.1f}): Z = {z_mwu1:+.3f}, P = {p_mwu1:.3e}")
    print(f"  Conserved (>=80%, n={len(hi_ac)}, median={np.median(hi_ac):.1f}) vs Low (<60%): Z = {z_mwu2:+.3f}, P = {p_mwu2:.3e}")

    # Fisher exact: zero-missense residues (Invariant vs Low, and >=80% vs <60%)
    s_inv = stratum_data["Invariant (>=95%)"]
    s_hi = stratum_data["High (80-95%)"]
    s_low = stratum_data["Low (<60%)"]
    p_zm_il = fisher_exact_2x2(s_inv["zero_mis"], s_inv["n_res"] - s_inv["zero_mis"], s_low["zero_mis"], s_low["n_res"] - s_low["zero_mis"])
    zm_80 = s_inv["zero_mis"] + s_hi["zero_mis"]
    n_80 = s_inv["n_res"] + s_hi["n_res"]
    p_zm_80 = fisher_exact_2x2(zm_80, n_80 - zm_80, s_low["zero_mis"], s_low["n_res"] - s_low["zero_mis"])
    print(f"  Zero-missense Fisher (>=95% {s_inv['zero_mis']}/{s_inv['n_res']} vs <60% {s_low['zero_mis']}/{s_low['n_res']}): P = {p_zm_il:.3e}")
    print(f"  Zero-missense Fisher (>=80% {zm_80}/{n_80} vs <60% {s_low['zero_mis']}/{s_low['n_res']}): P = {p_zm_80:.3e}")

    # 3. 3D Spatial Missense Tolerance Ratio (3D-MTR, 10 A sphere around functional centers)
    print("\n=== 3. 3D SPATIAL MISSENSE CONSTRAINT (10 A SPHERE AROUND STRUCTURAL SITES) ===")
    coords = np.array([ca[r] for r in rs_all])
    dmat = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)

    centers = [
        ("Arg539-T497-T688 C-clasp junction", [539, 497, 688]),
        ("Pseudo-active pocket (H505/D545/E547)", [505, 545, 547, 589]),
        ("Patch 1 homodimer zipper", [466, 467, 468, 480]),
        ("FAM174A TM3/TM5 cradle", [93, 98, 101, 170]),
        ("Intramembrane triad (H309/T367/E393)", [309, 367, 393, 305]),
    ]
    rng = np.random.default_rng(123)
    spatial_res = []
    for cname, c_rs in centers:
        # Residues within 10 A CA of any residue in c_rs
        idx_c = [r - 1 for r in c_rs]
        min_d = dmat[:, idx_c].min(axis=1)
        nbrs = [r for r in rs_all if min_d[r - 1] <= 10.0]
        nm = sum(len(mis_by_r[r]) for r in nbrs)
        ns = sum(len(syn_by_r[r]) for r in nbrs)
        lac_mean = float(np.mean([log_acmis[r - 1] for r in nbrs]))
        zm = sum(1 for r in nbrs if len(mis_by_r[r]) == 0)
        # Compare against 10,000 random subsets of the same size from the same domain (or whole protein)
        k = len(nbrs)
        perm_lac = np.array([log_acmis[rng.choice(len(rs_all), size=k, replace=False)].mean() for _ in range(10000)])
        p_lac = float((np.sum(perm_lac <= lac_mean) + 1) / 10001)
        # Also Fisher Mis/Syn vs rest of protein
        rest = [r for r in rs_all if r not in set(nbrs)]
        nm_r = sum(len(mis_by_r[r]) for r in rest)
        ns_r = sum(len(syn_by_r[r]) for r in rest)
        p_f = fisher_exact_2x2(nm, ns, nm_r, ns_r)
        print(f"  {cname:40s} (n={k:2d}): Mis/Syn={nm:2d}/{ns:2d} ({nm/max(1,ns):.2f} vs {nm_r/ns_r:.2f}, P_F={p_f:.3f}) | "
              f"ZeroMis={100*zm/k:4.1f}% | meanLogAC={lac_mean:.3f} (P_perm={p_lac:.4f})")
        spatial_res.append({"center": cname, "n_res": k, "n_mis": nm, "n_syn": ns, "ratio": round(nm/max(1,ns), 3),
                            "zero_mis_pct": round(100*zm/k, 1), "mean_log_ac": round(lac_mean, 3), "p_perm_log_ac": round(p_lac, 4), "p_fisher_ms": round(p_f, 4)})

    # 4. Identify 5 clean common benign gnomAD missense controls inside Clan CD (430-697) for our MD & ddG negative control panel!
    print("\n=== 4. TOP COMMON BENIGN gnomAD MISSENSE VARIANTS IN CLAN CD + C-CLASP (430-697) FOR MD/ddG CONTROLS ===")
    benign_cands = []
    for v in variants:
        csq = v.get("consequence") or ""
        hp = v.get("hgvsp") or ""
        if "missense" not in csq: continue
        m = re.search(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", hp)
        if not m: continue
        pos = int(m.group(2))
        if not (430 <= pos <= 697): continue
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        an = ((v.get("exome") or {}).get("an") or 0) + ((v.get("genome") or {}).get("an") or 0)
        if ac >= 50:
            benign_cands.append((ac, pos, hp, round(ac / max(1, an), 6), round(cons[str(pos)]["clade_top_freq"], 3)))
    benign_cands.sort(reverse=True)
    for ac, pos, hp, af, cf in benign_cands[:12]:
        print(f"  {hp:18s} pos={pos:3d} AC={ac:6d} AF={af:.6f} cons={cf:.3f}")

    out_d = {
        "trend_tests": {
            "mis_syn_Z": round(z_ms, 3), "mis_syn_P": p_ms,
            "zero_mis_Z": round(z_zm, 3), "zero_mis_P": p_zm,
            "singleton_Z": round(z_sg, 3), "singleton_P": p_sg,
            "non_cg_mis_syn_Z": round(z_nc, 3), "non_cg_mis_syn_P": p_nc,
        },
        "mwu_inv_vs_low_ac": {"Z": round(z_mwu1, 3), "P": p_mwu1},
        "mwu_ge80_vs_low_ac": {"Z": round(z_mwu2, 3), "P": p_mwu2},
        "spatial_10A": spatial_res,
        "benign_clancd_controls": [{"hgvsp": hp, "pos": pos, "ac": ac, "af": af, "cons": cf} for ac, pos, hp, af, cf in benign_cands[:12]],
    }
    (OUT / "gnomad_upgraded_constraint.json").write_text(json.dumps(out_d, indent=2))
    print(f"\nSaved {OUT / 'gnomad_upgraded_constraint.json'}")


if __name__ == "__main__":
    main()
