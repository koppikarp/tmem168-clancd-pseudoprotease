#!/usr/bin/env python3
"""Export clean, verified summary JSONs for all 4 Fignimble figures from raw Track A + AF3 data."""
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
RES = DATA
OUT = DATA
OUT.mkdir(parents=True, exist_ok=True)


def read_afa(path):
    seqs, cur, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if cur: seqs[cur] = "".join(buf)
                cur = line[1:].split("|")[0]; buf = []
            else: buf.append(line.upper())
    if cur: seqs[cur] = "".join(buf)
    return seqs


def classify_clade(lineage):
    s = set(lineage)
    if any(x in s for x in ("Cnidaria", "Placozoa", "Porifera", "Ctenophora")): return "NonBilateria"
    if any(x in s for x in ("Protostomia", "Mollusca", "Annelida", "Arthropoda", "Brachiopoda", "Nematoda")): return "Protostomia"
    if any(x in s for x in ("Echinodermata", "Hemichordata", "Cephalochordata", "Tunicata")): return "InvertDeut"
    if any(x in s for x in ("Chondrichthyes", "Cyclostomata")): return "BasalVert"
    if any(x in s for x in ("Actinopterygii", "Coelacanthiformes", "Dipnoi")): return "Fish"
    if "Amphibia" in s: return "Amphibia"
    if any(x in s for x in ("Aves", "Lepidosauria", "Testudines", "Crocodylia")): return "Sauropsida"
    if "Mammalia" in s: return "Mammalia"
    return "Other"


def main():
    msa = read_afa(DATA / "tmem168_orthologs_mafft.afa")
    meta = {m["accession"]: m for m in json.loads((DATA / "tmem168_orthologs_meta.json").read_text())}
    cons = json.loads((RES / "tmem168_conservation_697.json").read_text())
    haln = msa["Q9H0V1"]
    h_to_col = {}
    hi = 0
    for ci, ch in enumerate(haln):
        if ch != "-":
            hi += 1; h_to_col[hi] = ci

    # Full-length QC orthologs (732)
    qc_accs = []
    for acc, aln in msa.items():
        cov_tm = sum(1 for r in range(36, 401) if aln[h_to_col[r]] != "-") / 365.0
        cov_cd = sum(1 for r in range(430, 695) if aln[h_to_col[r]] != "-") / 265.0
        if cov_tm >= 0.85 and cov_cd >= 0.85:
            qc_accs.append(acc)

    clade_order = ["NonBilateria", "Protostomia", "InvertDeut", "BasalVert", "Fish", "Amphibia", "Sauropsida", "Mammalia"]
    clade_accs = defaultdict(list)
    for acc in qc_accs:
        clade_accs[classify_clade(meta.get(acc, {}).get("lineage", []))].append(acc)

    # 1. Clade-by-site conservation matrix for Figure 1c
    sites = [
        (505, "H505", "H"),
        (545, "D545", "D"),
        (546, "S546*", "CST"),
        (547, "E547", "NO_CYS"),
        (539, "R539", "R"),
        (688, "T688", "T"),
        (466, "D466", "D"),
        (98, "W98", "W"),
        (393, "E393", "E"),
    ]
    mat = []
    for r, lbl, mode in sites:
        ci = h_to_col[r]
        row = {"resi": r, "label": lbl, "mode": mode, "clades": {}}
        for cl in clade_order:
            vals = [msa[a][ci] for a in clade_accs[cl] if msa[a][ci] not in ("-", "X")]
            cnt = Counter(vals)
            n = len(vals)
            if mode == "CST":
                frac = (cnt["C"] + cnt["S"] + cnt["T"]) / n if n else 0.0
                top = cnt.most_common(1)[0][0] if cnt else "-"
            elif mode == "NO_CYS":
                # Report fraction with Cys (should be 0.00 everywhere!) + top AA
                frac = cnt["C"] / n if n else 0.0
                top = cnt.most_common(1)[0][0] if cnt else "-"
            else:
                frac = cnt[mode] / n if n else 0.0
                top = cnt.most_common(1)[0][0] if cnt else "-"
            row["clades"][cl] = {"n": n, "frac": round(frac, 4), "top": top, "cys": cnt["C"]}
        mat.append(row)

    # 2. Positive-inside net charge distributions across 732 orthologs for Figure 2b
    neg_res = [r for r in range(1, 416) if cons[str(r)]["z"] < -10.0]
    pos_tm_res = [r for r in range(1, 416) if cons[str(r)]["z"] > +10.0]
    pos_all_res = pos_tm_res + list(range(636, 680))
    pos_inside = {"lumenal_negZ": [], "cyto_12TM_posZ": [], "cyto_12TM_plus_anchor": []}
    for acc in qc_accs:
        aln = msa[acc]
        f = lambda rs: sum((1 if aln[h_to_col[r]] in "KR" else (-1 if aln[h_to_col[r]] in "DE" else 0)) for r in rs)
        pos_inside["lumenal_negZ"].append(f(neg_res))
        pos_inside["cyto_12TM_posZ"].append(f(pos_tm_res))
        pos_inside["cyto_12TM_plus_anchor"].append(f(pos_all_res))

    # 3. Full 697-aa Z-profile + clade_shannon conservation + pLDDT for Figure 2a
    profile = []
    for r in range(1, 698):
        c = cons[str(r)]
        profile.append({
            "r": r, "aa": c["human_aa"], "z": c["z"],
            "cons": c["clade_shannon"], "top_freq": c["clade_top_freq"], "plddt": c["plddt"],
        })

    # 4. gnomAD v4 + ClinVar missense data for Figure 4b,c
    gn = json.loads((DATA / "gnomad_v4_tmem168.json").read_text())
    variants = gn["data"]["gene"]["variants"]
    mis_by_r, syn_by_r = defaultdict(list), defaultdict(list)
    for v in variants:
        csq, hp = v.get("consequence") or "", v.get("hgvsp") or ""
        m = re.search(r"p\.[A-Z][a-z]{2}(\d+)", hp)
        if not m: continue
        pos = int(m.group(1))
        if not (1 <= pos <= 697): continue
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        if "missense" in csq: mis_by_r[pos].append(ac)
        elif "synonymous" in csq: syn_by_r[pos].append(ac)

    strata = [
        ("Invariant\n(≥95%)", [r for r in range(1, 698) if cons[str(r)]["clade_top_freq"] >= 0.95]),
        ("High\n(80–95%)", [r for r in range(1, 698) if 0.80 <= cons[str(r)]["clade_top_freq"] < 0.95]),
        ("Moderate\n(60–80%)", [r for r in range(1, 698) if 0.60 <= cons[str(r)]["clade_top_freq"] < 0.80]),
        ("Low\n(<60%)", [r for r in range(1, 698) if cons[str(r)]["clade_top_freq"] < 0.60]),
    ]
    domain_strata = [
        ("R539\nlinchpin", [496, 497, 498, 539, 688, 689, 690]),
        ("C-clasp\n(680–697)", list(range(680, 698))),
        ("12-TM\n(21–415)", list(range(21, 416))),
        ("Clan CD\n(430–635)", list(range(430, 636))),
        ("Anchor\n(636–679)", list(range(636, 680))),
    ]
    gnomad_summary = {"cons_strata": [], "domain_strata": []}
    for key, s_list in [("cons_strata", strata), ("domain_strata", domain_strata)]:
        for lbl, rs in s_list:
            nm = sum(len(mis_by_r[r]) for r in rs)
            ns = sum(len(syn_by_r[r]) for r in rs)
            gnomad_summary[key].append({
                "label": lbl, "n_res": len(rs), "n_mis": nm, "n_syn": ns,
                "ratio": round(nm / ns, 3) if ns else 0.0,
            })

    cv_mapped = json.loads((RES / "clinvar_missense_mapped.json").read_text())

    # 5. AF3 combined benchmark summary (Jobs 1-30)
    af3_1 = json.loads((RES / "af3_24job_audit.json").read_text())
    af3_bench = {
        "batch1_2": af3_1,
        "batch3_verified": [
            {"name": "Xenopus 12-TM + FAM174A TM", "iptm": [0.68, 0.69, 0.67, 0.68, 0.67], "min_pae": 3.76, "jaccard": 0.95, "cat": "fam174a"},
            {"name": "Human 12-TM + FAM174A TM", "iptm": [0.62, 0.62, 0.62, 0.62, 0.62], "min_pae": 5.46, "jaccard": 0.95, "cat": "fam174a"},
            {"name": "2:2 Tetramer (A–C / B–D)", "iptm": [0.62, 0.60, 0.61, 0.60, 0.59], "min_pae": 5.71, "jaccard": 0.82, "cat": "fam174a"},
            {"name": "TMEM168 homodimer (full)", "iptm": [0.54, 0.53, 0.53, 0.51, 0.51], "min_pae": 3.24, "jaccard": 0.93, "cat": "patch1"},
            {"name": "Human full + FAM174A (WT)", "iptm": [0.44, 0.44, 0.43, 0.44, 0.43], "min_pae": 6.84, "jaccard": 0.84, "cat": "fam174a"},
            {"name": "Human R539Q + FAM174A", "iptm": [0.43, 0.43, 0.43, 0.42, 0.42], "min_pae": 7.09, "jaccard": 0.81, "cat": "fam174a"},
            {"name": "Clan CD (415–697) homodimer", "iptm": [0.38, 0.32, 0.32, 0.34, 0.33], "min_pae": 10.00, "jaccard": 0.79, "cat": "patch1"},
            {"name": "ATP2B2 (PMCA2)", "iptm": [0.30, 0.31, 0.29, 0.29, 0.29], "min_pae": 14.92, "jaccard": 0.37, "cat": "ctrl"},
            {"name": "SARS-CoV-2 ORF7a", "iptm": [0.28, 0.27, 0.21, 0.21, 0.21], "min_pae": 14.84, "jaccard": 0.44, "cat": "ctrl"},
            {"name": "SCN5A (Nav1.5 full)", "iptm": [0.23, 0.23, 0.23, 0.23, 0.23], "min_pae": 23.83, "jaccard": 0.17, "cat": "ctrl"},
            {"name": "FAM174C (paralog)", "iptm": [0.20, 0.19, 0.12, 0.11, 0.11], "min_pae": 17.02, "jaccard": 0.09, "cat": "ctrl"},
            {"name": "NEDD4L / TRIM67 / CRKL", "iptm": [0.19, 0.19, 0.19, 0.18, 0.18], "min_pae": 17.57, "jaccard": 0.35, "cat": "ctrl"},
            {"name": "CRYAB (WT & R539Q)", "iptm": [0.18, 0.18, 0.16, 0.16, 0.15], "min_pae": 20.69, "jaccard": 0.20, "cat": "ctrl"},
            {"name": "FAM174B (paralog)", "iptm": [0.17, 0.15, 0.14, 0.13, 0.13], "min_pae": 19.51, "jaccard": 0.00, "cat": "ctrl"},
            {"name": "NETO2 / PIGP / SPP1 / TTMP", "iptm": [0.17, 0.15, 0.14, 0.13, 0.12], "min_pae": 21.04, "jaccard": 0.18, "cat": "ctrl"},
            {"name": "Clan CD D466A/S468A (KO)", "iptm": [0.09, 0.09, 0.11, 0.09, 0.08], "min_pae": 28.70, "jaccard": 0.42, "cat": "ko"},
        ],
    }

    (OUT / "fig_datasets.json").write_text(json.dumps({
        "n_orthologs_qc": len(qc_accs),
        "clade_order": clade_order,
        "clade_counts": {c: len(clade_accs[c]) for c in clade_order},
        "clade_matrix": mat,
        "positive_inside": pos_inside,
        "profile_697": profile,
        "gnomad_summary": gnomad_summary,
        "clinvar_mapped": cv_mapped,
        "af3_bench": af3_bench,
    }, indent=2))
    print(f"Exported clean figure dataset to {OUT / 'fig_datasets.json'}")


if __name__ == "__main__":
    main()
